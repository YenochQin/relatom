! Read the common principal submatrix of a completed full fixed-orbital RCI calculation.
module rci_matrix_reuse
    use angular_screening, only: hamiltonian_element_cutoff, ci_identity
    use application_config, only: cfg_text, cfg_flag, config_error
    use input_error_handling, only: fail_file_io
    use binary_stream_writer, only: stream_writer, require_stream
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: int8, int32, int64, real64, error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use state_file_services, only: file_sha256, rci_header_sha256, verify_block_rows, verify_block_payload
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use atomic_calculation_state, only: working_tolerance
    use orbital_csf_basis, only: orbital_count
    use hamiltonian_correction_flags, only: estimate_self_energy, include_transverse_interaction, &
        include_vacuum_polarization, include_normal_mass_shift, include_specific_mass_shift
    use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
    use breit_core_occupations, only: breit_core_orbital_occupations
    implicit none (type, external)
    private
    public :: read_matrix_reuse_options, resolve_matrix_reuse_directory, bind_matrix_run, seal_matrix_source, save_matrix_source
    public :: open_reuse_block, load_reuse_row, take_reused_element, finish_reuse_block, reuse_block
    public :: record_reuse_self_energy, copy_proven_prefix
    public :: prepare_ranges, covered_until, merge_span, directed_ranges

    ! The first zero or source index above the source bra ends a proven
    ! target interval. Zero at an internal node means it contains a hole.
    type :: directed_ranges
        integer(int32), allocatable :: maxima(:),gap_end(:)
        integer(int64) :: width=0
        logical :: attempted=.false.
    end type

    type :: matrix_entry
        integer(int32) :: column
        real(real64) :: value
    end type

    type :: reuse_block
        logical :: report = .false.,pairwise=.false.,trace=.false.
        type(directed_ranges) :: matrix_ranges, pair_ranges
        integer(int64) :: visits=0,spans=0,from_pairs=0,mapped_hits=0,flipped=0
        integer(int64) :: direct=0,covered_zeros=0,retries=0,diagonal=0
        integer :: unit = -1, next_entry = 1
        integer(int64) :: data_position = 1, reused = 0, calculated = 0
        integer(int32), allocatable :: source_row(:)
        integer :: row=0, prefix=0
        integer(int64) :: skipped=0, merged=0, reversed=0
        integer(int64), allocatable :: offsets(:)
        type(matrix_entry), allocatable :: entries(:)
    end type

    logical, protected :: save_matrix_source = .false.
    character(:), allocatable :: directory
    character(64) :: header_digest = ""
    logical :: eligible = .false.
    integer(int32) :: correction_flags = 0, principal_cutoff = 0
    integer(int8), allocatable :: full_shells(:,:)
    real(real64), allocatable :: orbital_self_energy(:,:)
    logical, allocatable :: recorded(:), self_energy_ready(:)
contains
    subroutine read_matrix_reuse_options()
        directory = cfg_text("reuse_matrix")
        save_matrix_source = cfg_flag("save_matrix_source")
    end subroutine

    subroutine resolve_matrix_reuse_directory(startup_directory)
        character(*), intent(in) :: startup_directory
        if (len(directory) == 0) return
        if (directory(1:1) /= "/") directory = trim(startup_directory)//"/"//directory
    end subroutine

    ! After the ordinary cold header is written it contains the actual interpolated P/Q,
    ! orbital tails, nuclear model, speed of light, grid and calculation options of this rank.
    subroutine bind_matrix_run(is_restart)
        use rci_restart_records, only: restart_header_path
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use rci_prerun_settings, only: prerun_stage
        logical, intent(in) :: is_restart
        eligible = .false.
        if (.not. save_matrix_source .and. len(directory) == 0) return
        if (is_restart .or. prerun_stage /= 0 .or. use_first_order_csf_perturbation) then
            write(error_unit,'(a)') "RCI matrix reuse requires cold full interaction without prerun"
            return
        end if
        eligible = .true.
        correction_flags = merge(1,0,include_transverse_interaction) + merge(2,0,include_vacuum_polarization) + &
            merge(4,0,include_normal_mass_shift) + merge(8,0,include_specific_mass_shift) + merge(16,0,estimate_self_energy)
        if (correction_flags /= 0) then
            allocate(full_shells(orbital_count,symmetry_block_count),source=0_int8)
            allocate(orbital_self_energy(orbital_count,symmetry_block_count),source=0.0_real64)
            allocate(recorded(symmetry_block_count),source=.false.)
            allocate(self_energy_ready(symmetry_block_count),source=.not. estimate_self_energy)
            if (estimate_self_energy) principal_cutoff = self_energy_max_principal_n
        end if
        if (len(directory) == 0) return
        if (rci_header_sha256(restart_header_path()//c_null_char, header_digest) /= 0) then
            write(error_unit,'(a)') "Cannot verify the target RCI header; computing all elements"
            eligible = .false.
        end if
    end subroutine

    subroutine record_reuse_self_energy(block, values)
        integer, intent(in) :: block
        real(real64), intent(in) :: values(:)
        if (.not. eligible .or. .not. allocated(orbital_self_energy)) return
        orbital_self_energy(:,block) = values(:orbital_count)
        self_energy_ready(block) = all(ieee_is_finite(orbital_self_energy(:,block)))
    end subroutine

    subroutine seal_matrix_source(path, mixing_path, rank, ranks, generation, source_written, settings_written)
        character(*), intent(in) :: path, mixing_path
        integer, intent(in) :: rank, ranks
        integer(int64), intent(in) :: generation
        logical, intent(out) :: source_written, settings_written
        type(stream_writer) :: output
        integer :: block,status
        character(64) :: digest,settings_digest,mixing_digest
        character(96) :: layout,tolerances,rules_hex
        character(:), allocatable :: signature
        character, parameter :: nl = new_line("a")
        source_written = .false.
        settings_written = .false.
        if (.not.save_matrix_source .or. .not.eligible) return
        if (file_sha256(path//c_null_char,digest) /= 0) call fail_file_io("Hash RCI restart",1,path)
        if (rank == 0) then
            if (file_sha256(mixing_path//c_null_char,mixing_digest) /= 0) &
                call fail_file_io("Hash CI mixing stream",1,mixing_path)
        end if
        signature = "GRASP-RCI-DC-3"
        if (correction_flags /= 0) then
            if (.not.all(recorded .and. self_energy_ready)) call fail_file_io("Incomplete RCI correction metadata",1,path)
            signature = "GRASP-RCI-CORR-3"
            call output%open_staged(path//".settings")
            call output%append("GRCIOPS2")
            call output%append(loaded_csf_basis_id)
            call output%append(generation)
            call output%append(ci_identity)
            call output%append([correction_flags,principal_cutoff,size(full_shells,1),size(full_shells,2)])
            do block=1,size(recorded)
                call output%append(full_shells(:,block))
                call output%append(orbital_self_energy(:,block))
            end do
            call output%finish_and_publish()
            call require_stream(output)
            if (file_sha256(path//".settings"//c_null_char,settings_digest) /= 0) &
                call fail_file_io("Hash RCI corrections",1,path)
            settings_written = .true.
        end if
        ! Publish the ASCII receipt last. Its hashes bind the published files,
        ! including the exact rank-local restart and the rank-zero mixing pass.
        write(layout,'(3(i0,1x))',iostat=status) rank,ranks,generation
        if (status == 0) write(tolerances,'(2(es25.17e3,1x))',iostat=status) hamiltonian_element_cutoff,working_tolerance
        if (status == 0) write(rules_hex,'(6z16.16)',iostat=status) ci_identity
        if (status /= 0) call fail_file_io("Format RCI receipt",status,path)
        call output%open_staged(path//".source")
        call output%append(signature//nl//loaded_csf_basis_id//nl//trim(layout)//nl//trim(tolerances)//nl//digest//nl)
        call output%append(rules_hex//nl)
        if (correction_flags /= 0) call output%append(settings_digest//nl)
        if (rank == 0) call output%append(mixing_digest//nl)
        call output%append("complete"//nl)
        call output%finish_and_publish()
        call require_stream(output)
        source_written = .true.
    end subroutine

    subroutine open_reuse_block(index, size, cache, verify_rows)
        integer, intent(in) :: index, size
        type(reuse_block), intent(out) :: cache
        procedure(verify_block_rows), optional :: verify_rows
        logical :: valid
        character(24) :: number
        character(:), allocatable :: path, reason
        character(16) :: traversal
        integer :: status
        call get_environment_variable("RELATOM_CI_TRAVERSAL",traversal,status=status)
        if (status/=1) then
            if (status/=0.or.(traversal/="pairwise".and.traversal/="sparse")) &
                call config_error("RELATOM_CI_TRAVERSAL","expected sparse or pairwise")
            cache%pairwise=traversal=="pairwise"
            cache%trace=.true.
        end if
        if (.not. allocated(directory)) return
        cache%report = len(directory) /= 0
        if (eligible .and. correction_flags /= 0) then
            if (include_transverse_interaction) full_shells(:,index) = int(breit_core_orbital_occupations(:orbital_count),int8)
            recorded(index) = .true.
        end if
        if (.not. cache%report) return
        write(number,'(i0)') index
        path = directory//"/block-"//trim(number)
        reason = "target is ineligible for matrix reuse"
        if (eligible) reason = read_block_header(path,index,size,cache)
        valid = verify_block_payload(path, len(reason) == 0, cache%data_position, cache%offsets, 12, verify_rows)
        if (.not. valid .and. len(reason) == 0) reason = "missing or damaged matrix package"
        if (len(reason) > 0) then
            if (cache%unit /= -1) close(cache%unit)
            cache%unit = -1
            write(error_unit,'(a,i0,2a)') "RCI recompute block ",index,": ",reason
        end if
    end subroutine

    function read_block_header(path, index, order, cache) result(reason)
        character(*), intent(in) :: path
        integer, intent(in) :: index, order
        type(reuse_block), intent(inout) :: cache
        character(:), allocatable :: reason
        character(8) :: magic
        character(64) :: basis_id, expected_header
        integer :: unit, status
        integer(int32) :: dimensions(2), options(2), source_block, source_size
        integer :: i, mapped
        integer(int8), allocatable :: seen(:)
        integer(int8) :: expected_shells(orbital_count)
        real(real64) :: expected_self_energy(orbital_count)
        integer(int64) :: bytes, payload_bytes, rules(size(ci_identity))
        character(64) :: source_id
        real(real64) :: cutoff, accuracy

        reason = "missing or damaged matrix package"
        open(newunit=unit,file=path//".bin",form="unformatted",access="stream",status="old",action="read",iostat=status)
        if (status /= 0) return
        cache%unit = unit
        read(unit,iostat=status) magic, basis_id, expected_header, cutoff, accuracy, dimensions
        if (status /= 0) return
        reason = "target basis, block or matrix format differs"
        if (loaded_csf_basis_id /= basis_id .or. any(dimensions /= [index,order])) return
        if (magic /= "GRCISUB5" .and. magic /= "GRCISUB6") then
            reason = "unsupported matrix package version"
            return
        end if
        if (magic /= merge("GRCISUB6","GRCISUB5",correction_flags /= 0)) then
            reason = "source and target Hamiltonian corrections differ"
            return
        end if
        reason = "invalid source or numerical identity"
        read(unit,iostat=status) rules, source_id
        if (status /= 0) return
        if (any(rules /= ci_identity) .or. verify(source_id,"0123456789abcdef") /= 0) return
        if (correction_flags /= 0) then
            reason = "incomplete source correction settings"
            read(unit,iostat=status) options, expected_shells, expected_self_energy
            if (status /= 0) return
            reason = "source and target correction flags differ"
            if (options(1) /= correction_flags) return
            reason = "source and target self-energy cutoffs differ"
            if (options(2) /= principal_cutoff) return
        end if
        reason = "target radial orbitals, grid, nuclear model or numerical settings differ"
        if (expected_header /= header_digest .or. transfer(cutoff,0_int64) /= transfer(hamiltonian_element_cutoff,0_int64) .or. &
            transfer(accuracy,0_int64) /= transfer(working_tolerance,0_int64)) return
        reason = "invalid matrix row directory"
        read(unit,iostat=status) source_block,source_size
        if (status/=0) return
        if (source_block<0 .or. source_size<0 .or. ((source_block==0).neqv.(source_size==0))) return
        allocate(cache%source_row(order),cache%offsets(0:order),stat=status)
        if (status /= 0) return
        read(unit,iostat=status) cache%source_row, cache%offsets
        if (status /= 0) return
        inquire(unit=unit,pos=cache%data_position,size=bytes)
        payload_bytes = bytes-cache%data_position+1
        if (any(cache%source_row<0 .or. cache%source_row>source_size)) return
        ! Injectivity is checked once per block, never by scanning the pair triangle.
        allocate(seen(0:int(source_size,int64)/8),stat=status)
        if (status/=0) return
        seen=0
        do i=1,order
            mapped=cache%source_row(i)
            if (mapped==0) cycle
            if (btest(seen(mapped/8),mod(mapped,8))) return
            seen(mapped/8)=ibset(seen(mapped/8),mod(mapped,8))
            if (i/=cache%prefix+1) cycle
            if (i>1) then
                if (mapped<=cache%source_row(i-1)) cycle
            end if
            cache%prefix=i
        end do
        if (cache%offsets(0) /= 0 .or. cache%offsets(order) /= payload_bytes/12 .or. mod(payload_bytes,12_int64) /= 0) return
        if (any(cache%offsets(1:) < cache%offsets(:order-1))) return
        if (any((cache%offsets(1:) > cache%offsets(:order-1)) .neqv. (cache%source_row > 0))) return
        if (.not. any(cache%source_row > 0)) then
            reason = "no common CSF rows"
            return
        end if
        if (correction_flags /= 0) then
            reason = "Breit common full-shell classification differs"
            if (any(expected_shells /= full_shells(:,index))) return
            reason = "effective orbital self-energy differs"
            if (.not. self_energy_ready(index)) return
            if (any(transfer(expected_self_energy,[0_int64]) /= transfer(orbital_self_energy(:,index),[0_int64]))) return
        end if
        reason = ""
    end function

    logical function load_reuse_row(cache, row) result(loaded)
        type(reuse_block), intent(inout) :: cache
        integer, intent(in) :: row
        integer(int64) :: count
        integer :: status, i, previous, column
        loaded = .false.
        if (cache%unit == -1) return
        if (cache%source_row(row) == 0) return
        ! Only (1,1), owned by rank 0, generates the target block's separated Breit shift.
        if (row == 1 .and. include_transverse_interaction) return
        count = cache%offsets(row)-cache%offsets(row-1)
        if (allocated(cache%entries)) deallocate(cache%entries)
        if (count <= row) then
            allocate(cache%entries(count),stat=status)
            if (status == 0) read(cache%unit,pos=cache%data_position+12*cache%offsets(row-1),iostat=status) cache%entries
            if (status == 0) then
                previous = 0
                do i = 1, size(cache%entries)
                    column = cache%entries(i)%column
                    if (column <= previous .or. column > row) exit
                    if (cache%source_row(column)==0 .or. cache%source_row(column)>cache%source_row(row)) exit
                    if (.not.ieee_is_finite(cache%entries(i)%value)) exit
                    previous = column
                end do
                loaded = previous == row .and. i > size(cache%entries)
            end if
        end if
        cache%row = row
        cache%next_entry = 1
        if (.not. loaded) write(error_unit,'(a,i0)') "Invalid RCI submatrix row; recomputing row ",row
    end function

    ! One linear directory per validated map, independent of the number of
    ! pairs. A denied allocation just selects the checked scalar path.
    subroutine prepare_ranges(tree,mapping,ranks,slot,shared)
        use memory_settings, only: growth_room
        use ci_cache_io, only: ci_range_space
        type(directed_ranges),intent(inout)::tree
        integer(int32),intent(in)::mapping(:)
        integer,intent(in)::ranks,slot
        logical,intent(in)::shared
        integer(int64)::width,node,bytes,room
        integer::status
        if (tree%attempted) return
        tree%attempted=.true.
        width=1
        do while(width<size(mapping,kind=int64))
            width=width*2
        end do
        bytes=8*width
        if (slot==1.and.shared) bytes=bytes+4*size(mapping,kind=int64)
        if (shared) then
            if (ci_range_space(slot,bytes)==0) return
        else
            room=growth_room(pressure=.true.,shared_ranks=ranks)
            if (bytes>min(room/8,268435456_int64)) return
        end if
        allocate(tree%maxima(2*width-1),stat=status)
        if (status/=0) return
        ! A secondary source can jump only within a continuous hole in
        ! the primary matrix, without swallowing the next primary entry.
        if (slot==1.and.shared) then
            allocate(tree%gap_end(size(mapping)),stat=status)
            if (status==0) then
                do node=size(mapping,kind=int64),1,-1
                    tree%gap_end(node)=int(node)
                    if (mapping(node)/=0.or.node==size(mapping,kind=int64)) cycle
                    if (mapping(node+1)==0) tree%gap_end(node)=tree%gap_end(node+1)
                end do
            end if
        end if
        tree%width=width
        tree%maxima=0
        tree%maxima(width:width+size(mapping)-1)=mapping
        do node=width-1,1,-1
            if (min(tree%maxima(2*node),tree%maxima(2*node+1))>0) &
                tree%maxima(node)=max(tree%maxima(2*node),tree%maxima(2*node+1))
        end do
    end subroutine

    ! Query a maximal run in O(log n), including reordered rows whose
    ! individual directions are all valid. Never transpose a missing value.
    integer function covered_until(tree,mapping,first,bra) result(last)
        type(directed_ranges),intent(in)::tree
        integer(int32),intent(in)::mapping(:)
        integer,intent(in)::first,bra
        integer(int64)::node
        integer::source
        source=mapping(bra)
        last=first-1
        if (mapping(first)==0.or.mapping(first)>source) return
        last=first
        if (.not.allocated(tree%maxima)) return
        last=bra
        node=tree%width+first-1
        do
            do while(mod(node,2_int64)==0)
                node=node/2
            end do
            if (tree%maxima(node)==0.or.tree%maxima(node)>source) then
                do while(node<tree%width)
                    node=2*node
                    if (tree%maxima(node)>0.and.tree%maxima(node)<=source) node=node+1
                end do
                last=int(min(int(bra,int64),node-tree%width))
                return
            end if
            node=node+1
            if (iand(node,node-1)==0) exit
        end do
    end function

    subroutine merge_span(cache,first,last,count,partners,values)
        type(reuse_block),intent(inout)::cache
        integer,intent(in)::first,last
        integer,intent(inout)::count,partners(:)
        real(real64),intent(inout)::values(:)
        integer::i,initial
        initial=count
        do i=cache%next_entry,size(cache%entries)
            if (cache%entries(i)%column>last) exit
            if (cache%entries(i)%column<first) then
                ! Leave the cursor in the rejected state for row rollback.
                cache%next_entry=size(cache%entries)+2
                return
            end if
            count=count+1
            partners(count)=cache%entries(i)%column
            values(count)=cache%entries(i)%value
        end do
        cache%next_entry=i
        cache%reused=cache%reused+(last-first+1)
        cache%skipped=cache%skipped+(last-first+1)
        cache%merged=cache%merged+(count-initial)
        cache%spans=cache%spans+1
    end subroutine

    ! A validated row and a monotone prefix prove coverage including screened zeros.
    subroutine copy_proven_prefix(cache,limit,count,partners,values)
        type(reuse_block), intent(inout) :: cache
        integer, intent(out) :: limit,count
        integer, intent(inout) :: partners(:)
        real(real64), intent(inout) :: values(:)
        limit=min(cache%prefix,cache%row)
        if (limit<cache%row.and.allocated(cache%matrix_ranges%maxima)) &
            limit=covered_until(cache%matrix_ranges,cache%source_row,1,cache%row)
        count=0
        if (limit==0) return
        if (cache%source_row(limit)>cache%source_row(cache%row)) then
            limit=0
            return
        end if
        call merge_span(cache,1,limit,count,partners,values)
    end subroutine

    ! A validated sparse row omits screened common pairs. Merge stored entries in target column order.
    logical function take_reused_element(cache, column, count, partners, values) result(taken)
        type(reuse_block), intent(inout) :: cache
        integer, intent(in) :: column
        integer, intent(inout) :: count, partners(:)
        real(real64), intent(inout) :: values(:)
        taken = cache%source_row(column)>0
        if (cache%source_row(column)>cache%source_row(cache%row)) then
            cache%reversed=cache%reversed+1
            taken=.false.
        end if
        if (.not. taken) return
        if (cache%next_entry>size(cache%entries)) then
            cache%next_entry=size(cache%entries)+2
            taken=.false.
            return
        end if
        if (cache%entries(cache%next_entry)%column<column) then
            taken=.false.
            return
        end if
        cache%reused = cache%reused+1
        if (cache%entries(cache%next_entry)%column == column) then
            count = count+1
            partners(count) = column
            values(count) = cache%entries(cache%next_entry)%value
            cache%next_entry = cache%next_entry+1
        end if
    end function

    subroutine finish_reuse_block(cache, index, rank)
        use terminal_output, only: report_pair_counts
        type(reuse_block), intent(inout) :: cache
        integer, intent(in) :: index, rank
        if (cache%unit /= -1) close(cache%unit)
        if (cache%trace) then
            write(error_unit,'(*(g0))') "CI_A11 block=",index," rank=",rank," pairwise=",cache%pairwise, &
                " visits=",cache%visits," spans=",cache%spans," matrix=",cache%reused," merged=",cache%merged, &
                " pairs=",cache%from_pairs," mapped=",cache%mapped_hits," zeros=",cache%covered_zeros, &
                " flipped=",cache%flipped," matrix_flipped=",cache%reversed," direct=",cache%direct, &
                " diagonal=",cache%diagonal," retries=",cache%retries
        end if
        if (cache%mapped_hits>0) write(error_unit,'(*(g0))') "CI mapped invariant rank=",rank," hits=",cache%mapped_hits
        if (cache%report) write(error_unit,'(a,5(1x,i0))') "CI_PREFIX block/rank/skipped/merged/reversed", &
            index,rank,cache%skipped,cache%merged,cache%reversed
        if (cache%report) call report_pair_counts("RCI", index, rank, cache%reused, "computed_pairs", cache%calculated)
    end subroutine
end module
