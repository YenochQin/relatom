! Handle records shared by the serial and distributed RCI restart files.
module rci_restart_records
    use, intrinsic :: iso_fortran_env, only: iostat_end, real64, int32, int64, file_storage_size
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: abort_input, fail_input_io
    use rci_matrix_file_position, only: reset_rci_position, mark_rci_block, rci_block_start
    use csf_descriptor_reader, only: loaded_csf_basis_id
    implicit none (type, external)

    private
    public :: open_rci_restart_file, write_rci_restart_header, read_rci_restart_header, scan_rci_matrix_block

    public :: write_matrix_header, write_matrix_row, read_matrix_header, read_matrix_row

    character(*), parameter :: restart_signature = "ci-restart"
    integer, parameter :: basis_identity_bytes = 5*4 + 16 + len(loaded_csf_basis_id)
    character(*), parameter :: digest_digits = "0123456789abcdef"

contains

    subroutine open_rci_restart_file(unit, path, is_restart, abort_handler)
        integer, intent(out) :: unit
        character(*), intent(in) :: path
        logical, intent(in) :: is_restart
        procedure(abort_input), optional :: abort_handler

        integer :: status

        call reset_rci_position()
        if (file_storage_size /= 8 .or. storage_size(0) /= 32 .or. storage_size(.true.) /= 32) &
            call fail_input_io(0,-1,"CI restart requires octets and 32-bit default integers and logicals",abort_handler)
        if (is_restart) then
            open(newunit=unit, file=path, status="old", form="unformatted", access="stream", &
                position="rewind", iostat=status, action="readwrite")
            if (status /= 0) call fail_input_io(status, -1, "RCI cannot open restart file "//path, abort_handler)
            call read_restart_signature(unit, abort_handler)
        else
            open(newunit=unit, file=path, status="unknown", form="unformatted", access="stream", &
                position="rewind", iostat=status, action="readwrite")
            if (status /= 0) call fail_input_io(status, -1, "RCI cannot open matrix file "//path, abort_handler)
        end if
    end subroutine open_rci_restart_file

    ! Explicit four-byte length markers retain the existing ci-restart wire
    ! layout for sequential files, the Rust header digest and Python readers.
    subroutine check_record(unit,status,first,last,expected,context,abort_handler)
        integer, intent(in) :: unit,status,expected
        integer(int32), intent(in) :: first,last
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler

        if (status /= 0) call fail_input_io(status,unit,context,abort_handler)
        if (first /= expected .or. last /= first) &
            call fail_input_io(0,unit,context//" record length mismatch",abort_handler)
    end subroutine

    subroutine read_restart_signature(unit, abort_handler)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status
        integer(int32) :: first,last
        character(len(restart_signature)) :: signature

        read(unit,iostat=status) first,signature,last
        call check_record(unit,status,first,last,len(signature),"RCI restart signature",abort_handler)
        if (signature /= restart_signature) call fail_input_io(0,unit,"RCI restart signature must be "// &
            restart_signature,abort_handler)
    end subroutine

    subroutine write_rci_restart_header(unit, abort_handler, run_id)
        use atomic_calculation_state, only: electron_count, nuclear_charge, nuclear_mass_in_electron_masses, speed_of_light_au
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_energy_parameters, orbital_origin_exponents
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use grasp_parameters, only: radial_workspace_capacity, max_radial_points
        use csf_block_cutoffs, only: csf_cutoff_by_block
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation, include_normal_mass_shift, &
            include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer(int64), optional, intent(in) :: run_id(2)
        integer(int64) :: file_run_id(2)
        integer :: status, orbital, tail, padded_points
        integer(int32) :: bytes

        file_run_id = 0_int64
        if (present(run_id)) file_run_id = run_id
        if (verify(loaded_csf_basis_id, digest_digits) /= 0) &
            call fail_input_io(0, unit, "RCI cannot write restart without a valid CSF basis digest", abort_handler)

        ! Cold OPEN must not destroy a previous file before input validation.
        ! Stream writes alone would leave stale rows after the new header.
        endfile(unit,iostat=status)
        if (status /= 0) call fail_input_io(status,unit,"RCI truncating cold restart",abort_handler)
        bytes = len(restart_signature)
        write(unit,iostat=status) bytes,restart_signature,bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing restart signature",abort_handler)
        bytes = basis_identity_bytes
        write(unit,iostat=status) bytes,electron_count,csf_count,orbital_count,symmetry_block_count, &
            self_energy_max_principal_n,file_run_id,loaded_csf_basis_id,bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing restart basis identity",abort_handler)
        bytes = 16
        write(unit,iostat=status) bytes,nuclear_charge,nuclear_mass_in_electron_masses,bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing nuclear charge and mass",abort_handler)
        bytes = 4+8*nuclear_model_parameter_count
        write(unit,iostat=status) bytes,nuclear_model_parameter_count,nuclear_model_parameters(:nuclear_model_parameter_count),bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing nuclear parameters",abort_handler)
        bytes = 8+8*radial_point_count
        write(unit,iostat=status) bytes,radial_point_count,negative_radius_times_potential(:radial_point_count), &
            first_grid_index_beyond_fermi_c,bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing nuclear potential",abort_handler)
        bytes = 36+4*symmetry_block_count
        write(unit,iostat=status) bytes,speed_of_light_au,use_first_order_csf_perturbation, &
            csf_cutoff_by_block(:symmetry_block_count),include_transverse_interaction,transverse_photon_frequency_scale, &
            include_vacuum_polarization,include_normal_mass_shift,include_specific_mass_shift,bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing Hamiltonian options",abort_handler)
        padded_points = radial_point_count + radial_workspace_capacity - max_radial_points
        bytes = 24*(padded_points+1)
        write(unit,iostat=status) bytes,radial_grid_scale,transformed_grid_step,asymptotic_grid_step, &
            radial_grid(:padded_points),radial_grid_derivative(:padded_points),radial_derivative_over_radius(:padded_points),bytes
        if (status /= 0) call fail_input_io(status,unit,"RCI writing radial grid",abort_handler)
        do orbital = 1,orbital_count
            tail = orbitals%last_grid_index(orbital)
            bytes = 28
            write(unit,iostat=status) bytes,orbital_energy_parameters(orbital),orbital_origin_exponents(orbital), &
                orbitals%origin_parameters(orbital),tail,bytes
            if (status /= 0) call fail_input_io(status,unit,"RCI writing orbital metadata",abort_handler)
            bytes = 16*tail
            write(unit,iostat=status) bytes,orbitals%large_components(:tail,orbital),orbitals%small_components(:tail,orbital),bytes
            if (status /= 0) call fail_input_io(status,unit,"RCI writing orbital components",abort_handler)
        end do
    end subroutine

    ! Validate the descriptor identity, then restore the nuclear model, grid, Hamiltonian options and orbital samples.
    subroutine read_rci_restart_header(unit, abort_handler, run_id)
        use grasp_parameters, only: max_radial_points, radial_workspace_capacity
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use hamiltonian_correction_flags, only: estimate_self_energy, use_first_order_csf_perturbation, include_normal_mass_shift, &
            include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
        use atomic_calculation_state, only: left_electron_count, electron_count, nuclear_charge, &
            nuclear_mass_in_electron_masses, speed_of_light_au, working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_energy_parameters, orbital_origin_exponents
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
        use csf_block_cutoffs, only: csf_cutoff_by_block
        use radial_stencil_weights, only: initialize_radial_stencil_weights

        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler

        integer(int64), optional, intent(out) :: run_id(2)
        integer(int64) :: file_run_id(2)
        integer :: status, file_csfs, file_orbitals, file_blocks, padded_points, orbital, last_point
        integer(int32) :: first, last
        character(len(loaded_csf_basis_id)) :: file_basis_id
        character(16) :: orbital_label

        read(unit,iostat=status) first,left_electron_count,file_csfs,file_orbitals,file_blocks, &
            self_energy_max_principal_n,file_run_id,file_basis_id,last
        call check_record(unit,status,first,last,basis_identity_bytes,"RCI restart basis identity",abort_handler)
        if (left_electron_count /= electron_count .or. file_csfs /= csf_count .or. file_orbitals /= orbital_count .or. &
            file_blocks /= symmetry_block_count) &
            call fail_input_io(0, unit, "RCI restart basis counts differ from the current basis", abort_handler)
        if (verify(file_basis_id, digest_digits) /= 0) &
            call fail_input_io(0, unit, "RCI restart has an invalid CSF basis digest", abort_handler)
        if (file_basis_id /= loaded_csf_basis_id) &
            call fail_input_io(0, unit, "RCI restart basis digest differs from the current CSF basis", abort_handler)
        if (self_energy_max_principal_n < -1 .or. self_energy_max_principal_n > 8) &
            call fail_input_io(0, unit, "RCI restart invalid self-energy cutoff", abort_handler)
        estimate_self_energy = self_energy_max_principal_n >= 0
        if (present(run_id) .neqv. any(file_run_id /= 0_int64)) &
            call fail_input_io(0, unit, "RCI restart serial/MPI run identity mismatch", abort_handler)
        if (present(run_id)) run_id = file_run_id

        read(unit,iostat=status) first,nuclear_charge,nuclear_mass_in_electron_masses,last
        call check_record(unit,status,first,last,16,"RCI restart nuclear charge and mass",abort_handler)
        read(unit,iostat=status) first,nuclear_model_parameter_count
        if (status /= 0) call fail_input_io(status,unit,"RCI restart nuclear model parameter count",abort_handler)
        if (nuclear_model_parameter_count /= 0 .and. nuclear_model_parameter_count /= size(nuclear_model_parameters)) &
            call fail_input_io(0,unit,"RCI restart invalid nuclear model parameter count",abort_handler)
        read(unit,iostat=status) nuclear_model_parameters(:nuclear_model_parameter_count),last
        call check_record(unit,status,first,last,4+8*nuclear_model_parameter_count,"RCI restart nuclear parameters",abort_handler)
        read(unit,iostat=status) first,radial_point_count
        if (status /= 0) call fail_input_io(status,unit,"RCI restart radial point count",abort_handler)
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) &
            call fail_input_io(0,unit,"RCI restart invalid radial point count",abort_handler)
        read(unit,iostat=status) negative_radius_times_potential(:radial_point_count),first_grid_index_beyond_fermi_c,last
        call check_record(unit,status,first,last,8+8*radial_point_count,"RCI restart nuclear potential",abort_handler)

        read(unit,iostat=status) first,speed_of_light_au,use_first_order_csf_perturbation, &
            csf_cutoff_by_block(:symmetry_block_count),include_transverse_interaction,transverse_photon_frequency_scale, &
            include_vacuum_polarization,include_normal_mass_shift,include_specific_mass_shift,last
        call check_record(unit,status,first,last,36+4*symmetry_block_count,"RCI restart Hamiltonian options",abort_handler)
        if (any(csf_cutoff_by_block(:symmetry_block_count) < 0) .or. &
            any(csf_cutoff_by_block(:symmetry_block_count) > csf_counts_by_block(1:symmetry_block_count))) &
            call fail_input_io(0, unit, "RCI restart CSF cutoff is outside its symmetry block", abort_handler)

        padded_points = radial_point_count + radial_workspace_capacity - max_radial_points
        read(unit,iostat=status) first,radial_grid_scale,transformed_grid_step,asymptotic_grid_step, &
            radial_grid(:padded_points),radial_grid_derivative(:padded_points),radial_derivative_over_radius(:padded_points),last
        call check_record(unit,status,first,last,24*(padded_points+1),"RCI restart radial grid",abort_handler)
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights

        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating radial orbitals", abort_handler)
        do orbital = 1, orbital_count
            write(orbital_label, "(i0)") orbital
            read(unit, iostat=status) first,orbital_energy_parameters(orbital), orbital_origin_exponents(orbital), &
                current_radial_orbitals%origin_parameters(orbital), last_point,last
            call check_record(unit,status,first,last,28,"RCI restart metadata for orbital "//trim(orbital_label), &
                abort_handler)
            if (last_point < 1 .or. last_point > radial_point_count) &
                call fail_input_io(0, unit, "RCI restart invalid radial point count for orbital "//trim(orbital_label), &
                    abort_handler)
            current_radial_orbitals%last_grid_index(orbital) = last_point
            read(unit, iostat=status) first,current_radial_orbitals%large_components(:last_point, orbital), &
                current_radial_orbitals%small_components(:last_point, orbital),last
            call check_record(unit,status,first,last,16*last_point, &
                "RCI restart radial components for orbital "//trim(orbital_label),abort_handler)
            ! Radial differentiation uses the full active grid, including the unsaved tail.
            current_radial_orbitals%large_components(last_point+1:radial_point_count, orbital) = 0.0_real64
            current_radial_orbitals%small_components(last_point+1:radial_point_count, orbital) = 0.0_real64
        end do
    end subroutine read_rci_restart_header

    ! Keep each block header and each complete row in one explicitly framed stream record.
    subroutine write_matrix_header(unit, order, cutoff, rank, ranks, abort_handler)
        integer, intent(in) :: unit, order, cutoff, rank, ranks
        procedure(abort_input), optional :: abort_handler
        integer :: status

        call mark_rci_block(unit,abort_handler)
        write(unit,iostat=status) 16_int32,order,cutoff,rank,ranks,16_int32
        if (status /= 0) call fail_input_io(status, unit, "RCI writing block header", abort_handler)
    end subroutine

    subroutine write_matrix_row(unit, block, row, entries, shift, values, columns, abort_handler)
        integer, intent(in) :: unit, block, row, entries, columns(:)
        real(real64), intent(in) :: shift, values(:)
        procedure(abort_input), optional :: abort_handler
        integer :: status
        integer(int32) :: bytes
        character(80) :: context

        if (entries < 1 .or. int(entries,int64) > min(int(row,int64),size(values,kind=int64),size(columns,kind=int64))) &
            call fail_input_io(0,unit,"RCI invalid output row length",abort_handler)
        if (row_bytes(entries) > huge(bytes)) call fail_input_io(0,unit,"RCI row exceeds record marker",abort_handler)
        bytes = int(row_bytes(entries),int32)
        write(unit,iostat=status) bytes,entries,shift,values(:entries),columns(:entries),bytes
        if (status /= 0) then
            write(context, "(a,i0,a,i0)") "RCI writing block ", block, " row ", row
            call fail_input_io(status,unit,trim(context),abort_handler)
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
        integer(int32) :: first,last
        integer(int64) :: position
        character(72) :: context

        position = rci_block_start(unit,abort_handler)
        read(unit,pos=position,iostat=status) first,file_order,file_cutoff,file_rank,file_ranks,last
        context = "RCI restart matrix block header"
        if (present(block)) write(context,"(a,i0)") "RCI restart matrix block header for block ",block
        call check_record(unit,status,first,last,16,trim(context),abort_handler)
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
        integer(int32) :: first,last
        real(real64), optional, intent(out) :: row_shift
        integer, optional, intent(in) :: block
        integer :: status, capacity
        real(real64) :: shift
        character(96) :: context

        ! Bound both transfers before the file-supplied count can index either array.
        capacity = int(min(int(row,int64),size(values,kind=int64),size(columns,kind=int64)))
        read(unit, iostat=status) first,entries, shift, values(:min(capacity,max(0,entries))), &
            columns(:min(capacity,max(0,entries))),last
        if (status /= 0) then
            write(context,"(a,i0)") "RCI restart matrix row, index ",row
            if (present(block)) write(context,"(a,i0,a,i0)") "RCI restart matrix row, block ",block,", row ",row
            call fail_input_io(status,unit,trim(context),abort_handler)
        end if
        if (entries < 1 .or. entries > capacity) then
            write(context,"(a,i0,a,i0)") "RCI restart matrix row entry count ",entries,", row ",row
            call fail_input_io(0,unit,trim(context),abort_handler)
        end if
        if (int(first,int64) /= row_bytes(entries) .or. last /= first) &
            call fail_input_io(0,unit,"Invalid CI restart row record length",abort_handler)
        if (columns(1) < 1 .or. columns(entries) /= row .or. any(columns(2:entries) <= columns(:entries-1)) &
            .or. .not. ieee_is_finite(shift) .or. .not. all(ieee_is_finite(values(:entries)))) then
            write(context,"(a,i0)") "Invalid CI restart row ",row
            if (present(block)) write(context,"(a,i0,a,i0)") "Invalid CI restart row ",row,", block ",block
            call fail_input_io(0,unit,trim(context),abort_handler)
        end if
        if (present(row_shift)) row_shift = shift
    end subroutine

    ! Only a boundary exactly at EOF can be resumed. A partial record,
    ! including a short leading marker, must fail rather than be overwritten.
    subroutine scan_rci_matrix_block(unit, block, csfs, cutoff, rank, ranks, header_status, rows, last_shift, abort_handler)
        use sparse_hamiltonian_storage, only: stored_matrix_element_count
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
        call mark_rci_block(unit,abort_handler)
        consumed = rci_block_start(unit,abort_handler)-1
        inquire(unit=unit,size=file_bytes,iostat=status)
        if (status /= 0) call fail_input_io(status,unit,"RCI restart size",abort_handler)
        if (consumed > file_bytes) call fail_input_io(0,unit,"Invalid RCI restart position",abort_handler)
        header_status = iostat_end
        if (consumed == file_bytes) return
        call read_matrix_header(unit,csfs,rank,ranks,abort_handler,cutoff,block)
        header_status = 0
        consumed = consumed + 24_int64
        if (consumed == file_bytes .or. rank >= csfs) return
        allocate(columns(csfs), values(csfs), stat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating matrix column indices", abort_handler)
        do row = rank + 1, csfs, ranks
            if (consumed == file_bytes) exit
            call read_matrix_row(unit,row,entries,values,columns,abort_handler,shift,block)
            consumed = consumed + row_bytes(entries) + 8_int64
            rows = rows + 1
            last_shift = shift
            stored_matrix_element_count = stored_matrix_element_count + int(entries,int64)
            hamiltonian_energy_shift = hamiltonian_energy_shift + values(entries)
        end do
    end subroutine scan_rci_matrix_block
end module rci_restart_records
