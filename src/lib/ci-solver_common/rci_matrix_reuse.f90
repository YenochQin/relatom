! Read the common principal submatrix of a completed full fixed-orbital RCI calculation.
module rci_matrix_reuse
    use input_error_handling, only: fail_file_io, close_output
    use posix_services, only: open_receipt, publish_receipt
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: int8, int32, int64, real64, error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use state_file_services, only: file_sha256, rci_header_sha256, verify_block_rows, verify_block_payload
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use atomic_calculation_state, only: working_tolerance
    use orbital_csf_basis, only: orbital_count
    use hamiltonian_correction_flags, only: estimate_self_energy, use_first_order_csf_perturbation, &
        include_transverse_interaction, include_vacuum_polarization, include_normal_mass_shift, include_specific_mass_shift
    use breit_core_occupations, only: breit_core_orbital_occupations
    implicit none (type, external)
    private
    public :: parse_matrix_reuse_options, resolve_matrix_reuse_directory, bind_matrix_run, seal_matrix_source, save_matrix_source
    public :: open_reuse_block, load_reuse_row, take_reused_element, finish_reuse_block, reuse_block
    public :: record_reuse_self_energy
    character(*), parameter, public :: matrix_reuse_help = "Options: [--save-matrix-source] [--reuse-matrix DIR]"
    real(real64), parameter, public :: rci_element_cutoff = 1.0e-12_real64

    type :: matrix_entry
        integer(int32) :: column
        real(real64) :: value
    end type

    type :: reuse_block
        logical :: report = .false.
        integer :: unit = -1, next_entry = 1
        integer(int64) :: data_position = 1, reused = 0, calculated = 0
        integer(int8), allocatable :: common(:)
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
    subroutine parse_matrix_reuse_options(help_requested)
        logical, intent(out) :: help_requested
        character(:), allocatable :: argument
        integer :: index, length
        help_requested = .false.
        directory = ""
        index = 1
        do while (index <= command_argument_count())
            call get_command_argument(index, length=length)
            allocate(character(length) :: argument)
            call get_command_argument(index, argument)
            select case (argument)
            case ("--save-matrix-source")
                if (save_matrix_source) error stop "Duplicate --save-matrix-source"
                save_matrix_source = .true.
            case ("--reuse-matrix")
                if (len(directory) /= 0) error stop "Duplicate --reuse-matrix"
                index = index+1
                call get_command_argument(index, length=length)
                if (length == 0) error stop "--reuse-matrix requires a directory"
                deallocate(directory)
                allocate(character(length) :: directory)
                call get_command_argument(index, directory)
            case ("--help")
                help_requested = .true.
                return
            case default
                error stop "Unknown RCI option; use --help"
            end select
            deallocate(argument)
            index = index+1
        end do
    end subroutine

    subroutine resolve_matrix_reuse_directory(startup_directory)
        character(*), intent(in) :: startup_directory
        if (len(directory) == 0) return
        if (directory(1:1) /= "/") directory = trim(startup_directory)//"/"//directory
    end subroutine

    ! After the ordinary cold header is written it contains the actual interpolated P/Q,
    ! orbital tails, nuclear model, speed of light, grid and calculation options of this rank.
    subroutine bind_matrix_run(path, is_restart)
        use ci_restart_units, only: restart_matrix_unit
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use rci_prerun_settings, only: prerun_stage
        character(*), intent(in) :: path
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
        flush(restart_matrix_unit)
        if (rci_header_sha256(path//c_null_char, header_digest) /= 0) then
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

    subroutine seal_matrix_source(path, mixing_path, rank, ranks, generation)
        use input_error_handling, only: open_required_file
        character(*), intent(in) :: path, mixing_path
        integer, intent(in) :: rank, ranks
        integer(int64), intent(in) :: generation
        integer :: unit, block
        character(:), allocatable :: staging_path
        integer :: record_status
        character(512) :: record_message
        character(64) :: digest, settings_digest, mixing_digest
        character(:), allocatable :: signature
        if (.not. save_matrix_source .or. .not. eligible) return
        if (file_sha256(path//c_null_char, digest) /= 0) error stop "Cannot hash completed RCI restart"
        ! Rank zero owns the finalized mixing stream. The shared generation binds its receipt to every shard.
        if (rank == 0) then
            if (file_sha256(mixing_path//c_null_char, mixing_digest) /= 0) error stop "Cannot hash completed CI mixing stream"
        end if
        signature = "GRASP-RCI-DC-2"
        if (correction_flags /= 0) then
            if (.not. all(recorded .and. self_energy_ready)) error stop "Incomplete RCI correction metadata"
            signature = "GRASP-RCI-CORR-2"
            call open_required_file(unit, path//".settings", &
                action="write", status="replace", form="unformatted", access="stream")
            write(unit, iostat=record_status, &
                iomsg=record_message) "GRCIOPS1", loaded_csf_basis_id, generation, correction_flags, principal_cutoff, &
                int(size(full_shells,1),int32), int(size(full_shells,2),int32)
            if (record_status /= 0) &
                call fail_file_io("Writing "//path//".settings", record_status, record_message)
            do block=1,size(recorded)
                write(unit, iostat=record_status, iomsg=record_message) full_shells(:,block), orbital_self_energy(:,block)
                if (record_status /= 0) &
                    call fail_file_io("Writing "//path//".settings", record_status, record_message)
            end do
            call close_output(unit, path//".settings")
            if (file_sha256(path//".settings"//c_null_char, settings_digest) /= 0) error stop "Cannot hash RCI corrections"
        end if
        call open_receipt(unit, path//".source", staging_path)
        write(unit, '(a)', iostat=record_status, iomsg=record_message) signature, loaded_csf_basis_id
        if (record_status /= 0) &
            call fail_file_io("Writing "//path//".source", record_status, record_message)
        write(unit, '(3(i0,1x))', iostat=record_status, iomsg=record_message) rank, ranks, generation
        if (record_status /= 0) &
            call fail_file_io("Writing "//path//".source", record_status, record_message)
        write(unit, '(2(es25.17e3,1x))', iostat=record_status, iomsg=record_message) rci_element_cutoff, working_tolerance
        if (record_status /= 0) &
            call fail_file_io("Writing "//path//".source", record_status, record_message)
        write(unit, '(a)', iostat=record_status, iomsg=record_message) digest
        if (record_status /= 0) &
            call fail_file_io("Writing "//path//".source", record_status, record_message)
        if (correction_flags /= 0) then
            write(unit, '(a)', iostat=record_status, iomsg=record_message) settings_digest
            if (record_status /= 0) &
                call fail_file_io("Writing "//path//".source", record_status, record_message)
        end if
        if (rank == 0) then
            write(unit, '(a)', iostat=record_status, iomsg=record_message) mixing_digest
            if (record_status /= 0) &
                call fail_file_io("Writing "//path//".source", record_status, record_message)
        end if
        write(unit, '(a)', iostat=record_status, iomsg=record_message) "complete"
        if (record_status /= 0) &
            call fail_file_io("Writing "//path//".source", record_status, record_message)
        call publish_receipt(unit, staging_path, path//".source")
    end subroutine

    subroutine open_reuse_block(index, size, cache, verify_rows)
        integer, intent(in) :: index, size
        type(reuse_block), intent(out) :: cache
        procedure(verify_block_rows), optional :: verify_rows
        logical :: valid
        character(24) :: number
        character(:), allocatable :: path, reason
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

    function read_block_header(path, index, size, cache) result(reason)
        character(*), intent(in) :: path
        integer, intent(in) :: index, size
        type(reuse_block), intent(inout) :: cache
        character(:), allocatable :: reason
        character(8) :: magic
        character(64) :: basis_id, expected_header
        integer :: unit, status
        integer(int32) :: dimensions(2), options(2)
        integer(int8) :: expected_shells(orbital_count)
        real(real64) :: expected_self_energy(orbital_count)
        integer(int64) :: bytes, payload_bytes
        real(real64) :: cutoff, accuracy

        reason = "missing or damaged matrix package"
        open(newunit=unit,file=path//".bin",form="unformatted",access="stream",status="old",action="read",iostat=status)
        if (status /= 0) return
        cache%unit = unit
        read(unit,iostat=status) magic, basis_id, expected_header, cutoff, accuracy, dimensions
        if (status /= 0) return
        reason = "target basis, block or matrix format differs"
        if (loaded_csf_basis_id /= basis_id .or. any(dimensions /= [index,size])) return
        if (magic /= merge("GRCISUB2","GRCISUB1",correction_flags /= 0)) then
            reason = "source and target Hamiltonian corrections differ"
            return
        end if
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
        if (expected_header /= header_digest .or. transfer(cutoff,0_int64) /= transfer(rci_element_cutoff,0_int64) .or. &
            transfer(accuracy,0_int64) /= transfer(working_tolerance,0_int64)) return
        reason = "invalid matrix row directory"
        allocate(cache%common(size),cache%offsets(0:size),stat=status)
        if (status /= 0) return
        read(unit,iostat=status) cache%common, cache%offsets
        if (status /= 0) return
        inquire(unit=unit,pos=cache%data_position,size=bytes)
        payload_bytes = bytes-cache%data_position+1
        if (any(cache%common /= 0 .and. cache%common /= 1)) return
        if (cache%offsets(0) /= 0 .or. cache%offsets(size) /= payload_bytes/12 .or. mod(payload_bytes,12_int64) /= 0) return
        if (any(cache%offsets(1:) < cache%offsets(:size-1))) return
        if (any((cache%offsets(1:) > cache%offsets(:size-1)) .neqv. (cache%common == 1))) return
        if (.not. any(cache%common == 1)) then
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
        if (cache%common(row) == 0) return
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
                    if (cache%common(column) == 0 .or. .not. ieee_is_finite(cache%entries(i)%value)) exit
                    previous = column
                end do
                loaded = previous == row .and. i > size(cache%entries)
            end if
        end if
        cache%next_entry = 1
        if (.not. loaded) write(error_unit,'(a,i0)') "Invalid RCI submatrix row; recomputing row ",row
    end function

    ! A validated sparse row omits screened common pairs. Merge stored entries in target column order.
    logical function take_reused_element(cache, column, count, partners, values) result(taken)
        type(reuse_block), intent(inout) :: cache
        integer, intent(in) :: column
        integer, intent(inout) :: count, partners(:)
        real(real64), intent(inout) :: values(:)
        taken = cache%common(column) == 1
        if (.not. taken) return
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
        if (cache%report) call report_pair_counts("RCI", index, rank, cache%reused, "computed_pairs", cache%calculated)
    end subroutine
end module
