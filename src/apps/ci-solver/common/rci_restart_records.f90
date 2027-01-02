! Handle records shared by the serial and distributed RCI restart files.
module rci_restart_records
    use, intrinsic :: iso_fortran_env, only: iostat_end, real64, int32, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use binary_stream_writer, only: stream_writer, stream_error, require_stream
    use binary_stream_codec, only: check_native_input
    use input_error_handling, only: abort_input, fail_input_io
    use rci_matrix_file_position, only: reset_rci_position, mark_rci_block, rci_block_start
    use angular_screening, only: ci_identity
    use csf_descriptor_reader, only: loaded_csf_basis_id
    implicit none (type, external)

    private
    public :: open_rci_restart_file, write_rci_restart_header, read_rci_restart_header, scan_rci_matrix_block

    public :: seal_restart, publish_restart, restart_header_path
    public :: write_matrix_header, write_matrix_row, read_matrix_header, read_matrix_row

    character(8), parameter :: serial_signature = "RCI-SER3", mpi_signature = "RCI-MPI3"
    character(*), parameter :: digest_digits = "0123456789abcdef"

    ! A cold matrix is private until every local row and the final read pass
    ! have completed. A warm restart may append only at a validated clean EOF.
    type(stream_writer), save :: matrix
    character(:), allocatable, save :: cold_path
    logical, save :: distributed = .false.
    integer, save :: warm_unit = -1
    logical, public, protected :: restart_written = .false.

    abstract interface
        subroutine verify_restart_set(run_id, cutoff)
            import int64
            implicit none (type, external)
            integer(int64), intent(in) :: run_id(2)
            integer, intent(in) :: cutoff
        end subroutine
    end interface
contains

    subroutine open_rci_restart_file(unit, path, is_restart, mpi, abort_handler)
        integer, intent(out) :: unit
        character(*), intent(in) :: path
        logical, intent(in) :: is_restart, mpi
        procedure(abort_input), optional :: abort_handler

        integer :: status
        type(stream_error) :: error

        call reset_rci_position()
        restart_written = .false.
        distributed = mpi
        if (is_restart) then
            open(newunit=unit,file=path,status="old",form="unformatted",access="stream", &
                position="rewind",iostat=status,action="readwrite")
            if (status /= 0) call fail_input_io(status,-1,"RCI cannot open restart file "//path,abort_handler)
            call check_native_input(unit,error)
            if (error%code /= 0) call fail_input_io(error%code,unit,error%message,abort_handler)
            call read_restart_signature(unit,merge(mpi_signature,serial_signature,mpi),abort_handler)
            warm_unit = unit
        else
            ! Delay creation until the orbital and level inputs have passed preflight.
            unit = -1
            cold_path = path
        end if
    end subroutine open_rci_restart_file

    ! Check the execution layout before reading dimensions, even for a one-rank MPI job.
    subroutine read_restart_signature(unit, expected, abort_handler)
        character(*), intent(in) :: expected
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status
        character(len(expected)) :: signature

        read(unit,iostat=status) signature
        if (status /= 0) call fail_input_io(status,unit,"RCI restart signature",abort_handler)
        if (signature /= expected) call fail_input_io(0,unit,"RCI restart signature must be "//expected,abort_handler)
    end subroutine

    subroutine write_rci_restart_header(unit, abort_handler, run_id)
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: electron_count, nuclear_charge, nuclear_mass_in_electron_masses
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_energy_parameters, orbital_origin_exponents
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use grasp_parameters, only: radial_workspace_capacity, max_radial_points
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use hamiltonian_correction_flags, only: include_normal_mass_shift, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        integer, intent(inout) :: unit
        procedure(abort_input), optional :: abort_handler
        integer(int64), optional, intent(in) :: run_id(2)
        integer(int64) :: file_run_id(2)
        integer :: status, orbital, tail, padded_points
        type(stream_error) :: error

        file_run_id = 0_int64
        if (present(run_id)) then
            if (all(run_id == 0_int64)) call fail_input_io(0,unit,"RCI restart requires a nonzero MPI run ID",abort_handler)
            file_run_id = run_id
        end if
        if (verify(loaded_csf_basis_id, digest_digits) /= 0) &
            call fail_input_io(0, unit, "RCI cannot write restart without a valid CSF basis digest", abort_handler)

        if (.not.allocated(cold_path) .or. (distributed .neqv. present(run_id))) &
            call fail_input_io(0,unit,"RCI invalid cold layout",abort_handler)
        call matrix%open_staged(cold_path,fixed_suffix=".part")
        call require_stream(matrix)
        unit = matrix%handle()
        call matrix%append(merge(mpi_signature,serial_signature,distributed))
        call matrix%append(loaded_csf_basis_id)
        call matrix%append([electron_count,csf_count,orbital_count,symmetry_block_count,self_energy_max_principal_n])
        call matrix%append(file_run_id)
        call matrix%append(ci_identity)
        call matrix%append([nuclear_charge,nuclear_mass_in_electron_masses])
        call matrix%append(nuclear_model_parameter_count)
        call matrix%append(nuclear_model_parameters(:nuclear_model_parameter_count))
        call matrix%append(radial_point_count)
        call matrix%append(negative_radius_times_potential(:radial_point_count))
        call matrix%append(first_grid_index_beyond_fermi_c)
        call matrix%append(relativity%speed_of_light_au)
        call matrix%append(use_first_order_csf_perturbation)
        call matrix%append(csf_cutoff_by_block(:symmetry_block_count))
        call matrix%append(include_transverse_interaction)
        call matrix%append(transverse_photon_frequency_scale)
        call matrix%append(include_vacuum_polarization)
        call matrix%append(include_normal_mass_shift)
        call matrix%append(include_specific_mass_shift)
        padded_points = radial_point_count + radial_workspace_capacity - max_radial_points
        call matrix%append([radial_grid_scale,transformed_grid_step,asymptotic_grid_step])
        call matrix%append(radial_grid(:padded_points))
        call matrix%append(radial_grid_derivative(:padded_points))
        call matrix%append(radial_derivative_over_radius(:padded_points))
        do orbital = 1,orbital_count
            tail = orbitals%last_grid_index(orbital)
            call matrix%append([orbital_energy_parameters(orbital),orbital_origin_exponents(orbital), &
                orbitals%origin_parameters(orbital)])
            call matrix%append(tail)
            call matrix%append(orbitals%large_components(:tail,orbital))
            call matrix%append(orbitals%small_components(:tail,orbital))
        end do
        call matrix%check_size()
        call require_stream(matrix,"Write RCI restart header")
        call check_native_input(unit,error)
        if (error%code /= 0) call matrix%fail(error%operation,error%message)
        call require_stream(matrix)
        read(unit,pos=matrix%tell()+1,iostat=status)
        if (status /= 0) call matrix%fail("Position RCI matrix","Cannot locate first block",status)
        call require_stream(matrix)
    end subroutine

    function restart_header_path() result(path)
        character(:), allocatable :: path
        path = matrix%staging_path()
    end function

    subroutine flush_matrix(unit)
        integer, intent(in) :: unit
        if (unit /= matrix%handle()) return
        if (allocated(cold_path)) then
            call matrix%flush_buffer()
        else
            call matrix%release_unit()
        end if
        call require_stream(matrix)
    end subroutine

    subroutine seal_restart(unit,abort_handler)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status
        if (allocated(cold_path)) then
            if (unit /= matrix%handle()) call matrix%fail("Seal RCI","Invalid staged unit")
            call matrix%seal()
            call require_stream(matrix)
        else
            call flush_matrix(unit)
            close(unit,iostat=status)
            if (status /= 0) call fail_input_io(status,-1,"RCI closing restart file",abort_handler)
            warm_unit = -1
        end if
    end subroutine

    subroutine publish_restart()
        if (.not.allocated(cold_path)) return
        call matrix%publish()
        call require_stream(matrix)
        deallocate(cold_path)
    end subroutine

    ! Validate the descriptor identity, then restore nuclear and orbital data.
    subroutine read_rci_restart_header(unit, abort_handler, run_id, verify_set)
        use grasp_parameters, only: max_radial_points, radial_workspace_capacity
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use hamiltonian_correction_flags, only: estimate_self_energy, include_normal_mass_shift, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use relativistic_parameters, only: initialize_relativity, valid_light_speed
        use atomic_calculation_state, only: left_electron_count, electron_count, nuclear_charge, nuclear_mass_in_electron_masses, &
            working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_energy_parameters, orbital_origin_exponents
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use radial_grid_factors, only: invalidate_radial_grid, publish_radial_grid, publish_nuclear_potential
        use breit_integral_tables, only: reset_breit_workspace
        use radial_stencil_weights, only: initialize_radial_stencil_weights

        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler

        procedure(verify_restart_set), optional :: verify_set
        integer(int64), optional, intent(out) :: run_id(2)
        integer(int64) :: rules(size(ci_identity))
        real(real64) :: saved_light_speed
        integer :: saved_cutoff, saved_electrons
        integer(int64) :: file_run_id(2)
        integer(int32) :: flags(5)
        integer :: status, file_csfs, file_orbitals, file_blocks, padded_points, orbital, last_point
        character(len(loaded_csf_basis_id)) :: file_basis_id
        character(16) :: orbital_label

        read(unit,iostat=status) file_basis_id,saved_electrons,file_csfs,file_orbitals,file_blocks, &
            saved_cutoff,file_run_id
        if (status /= 0) call fail_input_io(status,unit,"RCI restart basis identity",abort_handler)
        if (saved_electrons /= electron_count .or. file_csfs /= csf_count .or. file_orbitals /= orbital_count .or. &
            file_blocks /= symmetry_block_count) &
            call fail_input_io(0, unit, "RCI restart basis counts differ from the current basis", abort_handler)
        if (verify(file_basis_id, digest_digits) /= 0) &
            call fail_input_io(0, unit, "RCI restart has an invalid CSF basis digest", abort_handler)
        if (file_basis_id /= loaded_csf_basis_id) &
            call fail_input_io(0, unit, "RCI restart basis digest differs from the current CSF basis", abort_handler)
        if (saved_cutoff < -1 .or. saved_cutoff > 8) &
            call fail_input_io(0, unit, "RCI restart invalid self-energy cutoff", abort_handler)
        if (present(run_id) .neqv. any(file_run_id /= 0_int64)) &
            call fail_input_io(0, unit, "RCI restart serial/MPI run identity mismatch", abort_handler)
        read(unit,iostat=status) rules
        if (status /= 0) call fail_input_io(status,unit,"RCI restart numerical identity",abort_handler)
        if (any(rules /= ci_identity)) &
            call fail_input_io(0,unit,"RCI restart numerical identity mismatch; cold run required",abort_handler)
        ! MPI must agree before any rank restores physical state or scans rows.
        if (present(verify_set)) call verify_set(file_run_id,saved_cutoff)
        if (present(run_id)) run_id = file_run_id
        ! This path restores arrays directly, bypassing grid and potential construction.
        call invalidate_radial_grid()
        call reset_breit_workspace()
        left_electron_count = saved_electrons
        self_energy_max_principal_n = saved_cutoff
        estimate_self_energy = saved_cutoff >= 0

        read(unit,iostat=status) nuclear_charge,nuclear_mass_in_electron_masses
        if (status /= 0) call fail_input_io(status,unit,"RCI restart nuclear charge and mass",abort_handler)
        read(unit,iostat=status) nuclear_model_parameter_count
        if (status /= 0) call fail_input_io(status,unit,"RCI restart nuclear model parameter count",abort_handler)
        if (nuclear_model_parameter_count /= 0 .and. nuclear_model_parameter_count /= size(nuclear_model_parameters)) &
            call fail_input_io(0,unit,"RCI restart invalid nuclear model parameter count",abort_handler)
        read(unit,iostat=status) nuclear_model_parameters(:nuclear_model_parameter_count)
        if (status /= 0) call fail_input_io(status,unit,"RCI restart nuclear parameters",abort_handler)
        read(unit,iostat=status) radial_point_count
        if (status /= 0) call fail_input_io(status,unit,"RCI restart radial point count",abort_handler)
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) &
            call fail_input_io(0,unit,"RCI restart invalid radial point count",abort_handler)
        read(unit,iostat=status) negative_radius_times_potential(:radial_point_count),first_grid_index_beyond_fermi_c
        if (status /= 0) call fail_input_io(status,unit,"RCI restart nuclear potential",abort_handler)

        read(unit,iostat=status) saved_light_speed,flags(1),csf_cutoff_by_block(:symmetry_block_count),flags(2), &
            transverse_photon_frequency_scale,flags(3:5)
        if (status /= 0) call fail_input_io(status,unit,"RCI restart Hamiltonian options",abort_handler)
        if (.not. valid_light_speed(saved_light_speed)) &
            call fail_input_io(0,unit,"RCI restart invalid speed of light",abort_handler)
        if (any(flags < 0 .or. flags > 1)) call fail_input_io(0,unit,"RCI restart invalid Hamiltonian flags",abort_handler)
        use_first_order_csf_perturbation = flags(1) == 1
        include_transverse_interaction = flags(2) == 1
        include_vacuum_polarization = flags(3) == 1
        include_normal_mass_shift = flags(4) == 1
        include_specific_mass_shift = flags(5) == 1
        if (any(csf_cutoff_by_block(:symmetry_block_count) < 0) .or. &
            any(csf_cutoff_by_block(:symmetry_block_count) > csf_counts_by_block(1:symmetry_block_count))) &
            call fail_input_io(0, unit, "RCI restart CSF cutoff is outside its symmetry block", abort_handler)

        padded_points = radial_point_count + radial_workspace_capacity - max_radial_points
        read(unit,iostat=status) radial_grid_scale,transformed_grid_step,asymptotic_grid_step, &
            radial_grid(:padded_points),radial_grid_derivative(:padded_points),radial_derivative_over_radius(:padded_points)
        if (status /= 0) call fail_input_io(status,unit,"RCI restart radial grid",abort_handler)
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights

        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating radial orbitals", abort_handler)
        do orbital = 1, orbital_count
            write(orbital_label, "(i0)") orbital
            read(unit, iostat=status) orbital_energy_parameters(orbital), orbital_origin_exponents(orbital), &
                current_radial_orbitals%origin_parameters(orbital), last_point
            if (status /= 0) call fail_input_io(status,unit, &
                "RCI restart metadata for orbital "//trim(orbital_label),abort_handler)
            if (last_point < 1 .or. last_point > radial_point_count) &
                call fail_input_io(0, unit, "RCI restart invalid radial point count for orbital "//trim(orbital_label), &
                    abort_handler)
            current_radial_orbitals%last_grid_index(orbital) = last_point
            read(unit, iostat=status) current_radial_orbitals%large_components(:last_point, orbital), &
                current_radial_orbitals%small_components(:last_point, orbital)
            if (status /= 0) call fail_input_io(status,unit, &
                "RCI restart radial components for orbital "//trim(orbital_label),abort_handler)
            ! Radial differentiation uses the full active grid, including the unsaved tail.
            current_radial_orbitals%large_components(last_point+1:radial_point_count, orbital) = 0.0_real64
            current_radial_orbitals%small_components(last_point+1:radial_point_count, orbital) = 0.0_real64
        end do
        call initialize_relativity(saved_light_speed)
        call publish_radial_grid()
        call publish_nuclear_potential()
    end subroutine read_rci_restart_header

    ! Four integers per block header. Each sparse row starts with its own entry count.
    subroutine write_matrix_header(unit, order, cutoff, rank, ranks, abort_handler)
        integer, intent(in) :: unit, order, cutoff, rank, ranks
        procedure(abort_input), optional :: abort_handler

        call flush_matrix(unit)
        call mark_rci_block(unit,abort_handler)
        if (matrix%handle() /= unit) call matrix%attach(unit)
        call matrix%append([order,cutoff,rank,ranks])
        restart_written = .true.
        if (.not.allocated(cold_path) .and. unit /= warm_unit) call matrix%release_unit()
        call require_stream(matrix,"Write RCI matrix block")
    end subroutine

    subroutine write_matrix_row(unit, block, row, entries, shift, values, columns, abort_handler)
        integer, intent(in) :: unit, block, row, entries, columns(:)
        real(real64), intent(in) :: shift, values(:)
        procedure(abort_input), optional :: abort_handler
        character(80) :: context

        if (entries < 1 .or. int(entries,int64) > min(int(row,int64),size(values,kind=int64),size(columns,kind=int64))) then
            call matrix%abort()
            call fail_input_io(0,unit,"RCI invalid output row length",abort_handler)
        end if
        if (matrix%handle() /= unit) call matrix%attach(unit)
        call matrix%append(entries)
        call matrix%append(shift)
        call matrix%append(values(:entries))
        call matrix%append(columns(:entries))
        restart_written = .true.
        ! Standalone row clients own their unit and may rewind or close it immediately.
        if (.not.allocated(cold_path) .and. unit /= warm_unit) call matrix%release_unit()
        if (matrix%error%code /= 0) then
            write(context,"(a,i0,a,i0)") "RCI writing block ",block," row ",row
            call require_stream(matrix,trim(context))
        end if
    end subroutine

    pure integer(int64) function row_bytes(entries)
        integer, intent(in) :: entries
        row_bytes = 12_int64*(1_int64+int(entries,int64))
    end function

    ! Scan and assembly bookmark the header before the first visit. All passes
    ! read the header directly at that position, independent of the old cursor.
    subroutine read_matrix_header(unit, order, rank, ranks, abort_handler, cutoff, block)
        integer, intent(in) :: unit, order, rank, ranks
        procedure(abort_input), optional :: abort_handler
        integer, optional, intent(in) :: cutoff, block
        integer :: status, file_order, file_rank, file_ranks, file_cutoff
        integer(int64) :: position
        character(72) :: context

        call flush_matrix(unit)
        position = rci_block_start(unit,abort_handler)
        read(unit,pos=position,iostat=status) file_order,file_cutoff,file_rank,file_ranks
        context = "RCI restart matrix block header"
        if (present(block)) write(context,"(a,i0)") "RCI restart matrix block header for block ",block
        if (status /= 0) call fail_input_io(status,unit,trim(context),abort_handler)
        if (file_order /= order .or. file_rank /= rank .or. file_ranks /= ranks) &
            call fail_input_io(0,unit,trim(context)//" does not match CSF count or rank layout",abort_handler)
        if (present(cutoff)) then
            if (file_cutoff /= cutoff) call fail_input_io(0,unit,trim(context)//" has wrong CSF cutoff",abort_handler)
        end if
    end subroutine

    subroutine read_matrix_row(unit, row, entries, values, columns, abort_handler, row_shift, block)
        integer, intent(in) :: unit, row
        integer, intent(out) :: entries, columns(:)
        real(real64), intent(out) :: values(:)
        procedure(abort_input), optional :: abort_handler
        real(real64), optional, intent(out) :: row_shift
        integer, optional, intent(in) :: block
        integer :: status, capacity
        real(real64) :: shift
        character(96) :: context

        ! Bound both transfers before the file-supplied count can index either array.
        capacity = int(min(int(row,int64),size(values,kind=int64),size(columns,kind=int64)))
        read(unit, iostat=status) entries, shift, values(:min(capacity,max(0,entries))), &
            columns(:min(capacity,max(0,entries)))
        if (status /= 0) then
            write(context,"(a,i0)") "RCI restart matrix row, index ",row
            if (present(block)) write(context,"(a,i0,a,i0)") "RCI restart matrix row, block ",block,", row ",row
            call fail_input_io(status,unit,trim(context),abort_handler)
        end if
        if (entries < 1 .or. entries > capacity) then
            write(context,"(a,i0,a,i0)") "RCI restart matrix row entry count ",entries,", row ",row
            call fail_input_io(0,unit,trim(context),abort_handler)
        end if
        if (columns(1) < 1 .or. columns(entries) /= row .or. any(columns(2:entries) <= columns(:entries-1)) &
            .or. .not. ieee_is_finite(shift) .or. .not. all(ieee_is_finite(values(:entries)))) then
            write(context,"(a,i0)") "Invalid CI restart row ",row
            if (present(block)) write(context,"(a,i0,a,i0)") "Invalid CI restart row ",row,", block ",block
            call fail_input_io(0,unit,trim(context),abort_handler)
        end if
        if (present(row_shift)) row_shift = shift
    end subroutine

    ! Only a boundary exactly at EOF can be resumed. A partial record,
    ! including an incomplete count, must fail rather than be overwritten.
    subroutine scan_rci_matrix_block(unit, block, csfs, cutoff, rank, ranks, header_status, rows, last_shift, abort_handler)
        use sparse_hamiltonian_storage, only: stored_matrix_element_count
        use ci_assembly_counts, only: count_sum
        use eigenstate_expansions, only: hamiltonian_energy_shift
        integer, intent(in) :: unit, block, csfs, cutoff, rank, ranks
        integer, intent(out) :: header_status, rows
        real(real64), intent(inout) :: last_shift
        procedure(abort_input), optional :: abort_handler

        integer :: status, row, entries
        integer(int64) :: file_bytes, consumed
        integer, allocatable :: columns(:)
        real(real64), allocatable :: values(:)
        real(real64) :: shift

        if (csfs < 1 .or. rank < 0 .or. rank >= ranks) &
            call fail_input_io(0,unit,"Invalid RCI block dimensions",abort_handler)
        rows = 0
        call flush_matrix(unit)
        call mark_rci_block(unit,abort_handler)
        consumed = rci_block_start(unit,abort_handler)-1
        inquire(unit=unit,size=file_bytes,iostat=status)
        if (status /= 0) call fail_input_io(status,unit,"RCI restart size",abort_handler)
        if (consumed > file_bytes) call fail_input_io(0,unit,"Invalid RCI restart position",abort_handler)
        header_status = iostat_end
        if (consumed == file_bytes) return
        call read_matrix_header(unit,csfs,rank,ranks,abort_handler,cutoff,block)
        header_status = 0
        consumed = consumed + 16_int64
        if (consumed == file_bytes .or. rank >= csfs) return
        allocate(columns(csfs), values(csfs), stat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating matrix column indices", abort_handler)
        do row = rank + 1, csfs, ranks
            if (consumed == file_bytes) exit
            call read_matrix_row(unit,row,entries,values,columns,abort_handler,shift,block)
            consumed = consumed + row_bytes(entries)
            rows = rows + 1
            last_shift = shift
            stored_matrix_element_count = count_sum(stored_matrix_element_count,int(entries,int64))
            hamiltonian_energy_shift = hamiltonian_energy_shift + values(entries)
        end do
    end subroutine scan_rci_matrix_block
end module rci_restart_records
