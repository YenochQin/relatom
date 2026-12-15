! Handle records shared by the serial and distributed RCI restart files.
module rci_restart_records
    use, intrinsic :: iso_fortran_env, only: iostat_end, real64, int64
    use input_error_handling, only: abort_input, fail_input_io
    use csf_descriptor_reader, only: loaded_csf_basis_id
    implicit none (type, external)

    private
    public :: open_rci_restart_file, write_rci_restart_identity, read_rci_restart_header, scan_rci_matrix_block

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

        if (is_restart) then
            open(newunit=unit, file=path, status="old", form="unformatted", position="rewind", iostat=status, &
                action="readwrite")
            if (status /= 0) call fail_input_io(status, -1, "RCI cannot open restart file "//path, abort_handler)
            call read_restart_signature(unit, abort_handler)
        else
            open(newunit=unit, file=path, status="unknown", form="unformatted", position="rewind", iostat=status, &
                action="readwrite")
            if (status /= 0) call fail_input_io(status, -1, "RCI cannot open matrix file "//path, abort_handler)
        end if
    end subroutine open_rci_restart_file

    ! A fixed-width sequential read skips trailing bytes. Check the exact signature record length.
    subroutine read_restart_signature(unit, abort_handler)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status
        character(len(restart_signature)+1) :: probe
        character(len(restart_signature)) :: signature

        read(unit, iostat=status) probe
        if (status == 0) call fail_input_io(0, unit, "Overlong RCI restart signature", abort_handler)
        rewind(unit, iostat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart signature rewind", abort_handler)
        read(unit, iostat=status) signature
        if (status /= 0) call fail_input_io(status, unit, "RCI restart signature must be "//restart_signature, abort_handler)
        if (signature /= restart_signature) call fail_input_io(0, unit, "RCI restart signature must be "//restart_signature, &
            abort_handler)
    end subroutine read_restart_signature

    subroutine write_rci_restart_identity(unit, abort_handler, run_id)
        use atomic_calculation_state, only: electron_count
        use orbital_csf_basis, only: csf_count, orbital_count
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use qed_orbital_cutoffs, only: self_energy_max_principal_n

        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer(int64), optional, intent(in) :: run_id(2)
        integer(int64) :: file_run_id(2)
        integer :: status

        file_run_id = 0_int64
        if (present(run_id)) file_run_id = run_id
        if (verify(loaded_csf_basis_id, digest_digits) /= 0) &
            call fail_input_io(0, unit, "RCI cannot write restart without a valid CSF basis digest", abort_handler)
        write(unit, iostat=status) restart_signature
        if (status /= 0) call fail_input_io(status, unit, "RCI writing restart signature", abort_handler)
        write(unit, iostat=status) electron_count, csf_count, orbital_count, symmetry_block_count, &
            self_energy_max_principal_n, file_run_id, loaded_csf_basis_id
        if (status /= 0) call fail_input_io(status, unit, "RCI writing restart basis identity", abort_handler)
    end subroutine write_rci_restart_identity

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
        integer :: status, file_csfs, file_orbitals, file_blocks, record_count, padded_points, orbital, last_point
        character(len(loaded_csf_basis_id)) :: file_basis_id
        character(16) :: orbital_label

        ! Enforce the same fixed-width identity as the byte-oriented readers.
        block
            character(basis_identity_bytes+1) :: probe
            read(unit, iostat=status) probe
            if (status == 0) call fail_input_io(0, unit, "Overlong RCI restart basis identity", abort_handler)
            rewind(unit, iostat=status)
            if (status == 0) read(unit, iostat=status)
            if (status /= 0) call fail_input_io(status, unit, "RCI restart positioning basis identity", abort_handler)
        end block
        read(unit, iostat=status) left_electron_count, file_csfs, file_orbitals, file_blocks, &
            self_energy_max_principal_n, file_run_id, file_basis_id
        if (status /= 0) call fail_input_io(status, unit, "RCI restart basis identity", abort_handler)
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

        read(unit, iostat=status) nuclear_charge, nuclear_mass_in_electron_masses
        if (status /= 0) call fail_input_io(status, unit, "RCI restart nuclear charge and mass", abort_handler)
        read(unit, iostat=status) nuclear_model_parameter_count
        if (status /= 0) call fail_input_io(status, unit, "RCI restart nuclear model parameter count", abort_handler)
        if (nuclear_model_parameter_count /= 0 .and. nuclear_model_parameter_count /= size(nuclear_model_parameters)) &
            call fail_input_io(0, unit, "RCI restart invalid nuclear model parameter count", abort_handler)
        backspace(unit, iostat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart positioning nuclear model record", abort_handler)
        read(unit, iostat=status) record_count, nuclear_model_parameters(:nuclear_model_parameter_count)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart nuclear model parameters", abort_handler)
        if (record_count /= nuclear_model_parameter_count) &
            call fail_input_io(0, unit, "RCI restart nuclear model parameter count changed on reread", abort_handler)

        read(unit, iostat=status) radial_point_count
        if (status /= 0) call fail_input_io(status, unit, "RCI restart radial point count", abort_handler)
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) &
            call fail_input_io(0, unit, "RCI restart invalid radial point count", abort_handler)
        backspace(unit, iostat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart positioning nuclear potential record", abort_handler)
        read(unit, iostat=status) record_count, negative_radius_times_potential(:radial_point_count), &
            first_grid_index_beyond_fermi_c
        if (status /= 0) call fail_input_io(status, unit, "RCI restart nuclear potential", abort_handler)
        if (record_count /= radial_point_count) &
            call fail_input_io(0, unit, "RCI restart radial point count changed on reread", abort_handler)

        read(unit, iostat=status) speed_of_light_au, use_first_order_csf_perturbation, csf_cutoff_by_block(:symmetry_block_count), &
            include_transverse_interaction, transverse_photon_frequency_scale, include_vacuum_polarization, &
            include_normal_mass_shift, include_specific_mass_shift
        if (status /= 0) call fail_input_io(status, unit, "RCI restart Hamiltonian options", abort_handler)
        if (any(csf_cutoff_by_block(:symmetry_block_count) < 0) .or. &
            any(csf_cutoff_by_block(:symmetry_block_count) > csf_counts_by_block(1:symmetry_block_count))) &
            call fail_input_io(0, unit, "RCI restart CSF cutoff is outside its symmetry block", abort_handler)

        padded_points = radial_point_count + radial_workspace_capacity - max_radial_points
        read(unit, iostat=status) radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_grid(:padded_points), &
            radial_grid_derivative(:padded_points), radial_derivative_over_radius(:padded_points)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart radial grid", abort_handler)
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights

        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating radial orbitals", abort_handler)
        do orbital = 1, orbital_count
            write(orbital_label, "(i0)") orbital
            read(unit, iostat=status) orbital_energy_parameters(orbital), orbital_origin_exponents(orbital), &
                current_radial_orbitals%origin_parameters(orbital), last_point
            if (status /= 0) call fail_input_io(status, unit, "RCI restart metadata for orbital "//trim(orbital_label), &
                abort_handler)
            if (last_point < 1 .or. last_point > radial_point_count) &
                call fail_input_io(0, unit, "RCI restart invalid radial point count for orbital "//trim(orbital_label), &
                    abort_handler)
            current_radial_orbitals%last_grid_index(orbital) = last_point
            read(unit, iostat=status) current_radial_orbitals%large_components(:last_point, orbital), &
                current_radial_orbitals%small_components(:last_point, orbital)
            if (status /= 0) call fail_input_io(status, unit, "RCI restart radial components for orbital "//trim(orbital_label), &
                abort_handler)
            ! Radial differentiation uses the full active grid, including the unsaved tail.
            current_radial_orbitals%large_components(last_point+1:radial_point_count, orbital) = 0.0_real64
            current_radial_orbitals%small_components(last_point+1:radial_point_count, orbital) = 0.0_real64
        end do
    end subroutine read_rci_restart_header

    ! If a header or row is absent at EOF, back over the endfile record once.
    ! The caller can immediately append the missing data without a global rescan.
    ! A complete block leaves the unit immediately after its last local row.
    ! Each record stores the entry count, separated Breit shift, values and ascending partner indices.
    ! The final entry is the diagonal for this row.
    subroutine scan_rci_matrix_block(unit, block, csfs, cutoff, rank, ranks, header_status, rows, last_shift, abort_handler)
        use sparse_hamiltonian_storage, only: stored_matrix_element_count
        use eigenstate_expansions, only: hamiltonian_energy_shift
        integer, intent(in) :: unit, block, csfs, cutoff, rank, ranks
        integer, intent(out) :: header_status, rows
        real(real64), intent(inout) :: last_shift
        procedure(abort_input), optional :: abort_handler

        integer :: status, file_csfs, file_cutoff, file_rank, file_ranks, row, entries
        integer, allocatable :: columns(:)
        real(real64), allocatable :: values(:)
        real(real64) :: shift
        character(72) :: context

        rows = 0
        read(unit, iostat=header_status) file_csfs, file_cutoff, file_rank, file_ranks
        if (header_status == iostat_end) then
            call position_before_endfile()
            return
        end if
        write(context, "(a,i0)") "RCI restart matrix block header for block ", block
        if (header_status /= 0) call fail_input_io(header_status, unit, context, abort_handler)
        if (file_csfs /= csfs .or. file_cutoff /= cutoff .or. file_rank /= rank .or. file_ranks /= ranks) &
            call fail_input_io(0, unit, trim(context)//" does not match CSF cutoff or rank layout", abort_handler)

        allocate(columns(csfs), values(csfs), stat=status)
        if (status /= 0) call fail_input_io(status, unit, "RCI restart allocating matrix column indices", abort_handler)
        do row = rank + 1, csfs, ranks
            ! Consume the complete row in one transfer, bounding the input length
            ! before using an untrusted entry count as an array subscript.
            read(unit, iostat=status) entries, shift, values(:min(row,max(0,entries))), columns(:min(row,max(0,entries)))
            if (status == iostat_end) then
                call position_before_endfile()
                exit
            end if
            write(context, "(a,i0,a,i0)") "RCI restart matrix row, block ", block, ", row ", row
            if (status /= 0) call fail_input_io(status, unit, context, abort_handler)
            if (entries < 1 .or. entries > row) then
                write(context, "(a,i0,a,i0)") "RCI restart matrix row entry count, block ", block, ", row ", row
                call fail_input_io(0, unit, context, abort_handler)
            end if
            if (columns(1) < 1 .or. columns(entries) /= row .or. any(columns(2:entries) <= columns(:entries-1))) &
                call fail_input_io(0, unit, trim(context)//" has invalid column indices", abort_handler)
            rows = rows + 1
            last_shift = shift
            stored_matrix_element_count = stored_matrix_element_count + entries
            hamiltonian_energy_shift = hamiltonian_energy_shift + values(entries)
        end do
    contains
        subroutine position_before_endfile()
            integer :: position_status
            backspace(unit, iostat=position_status)
            if (position_status /= 0) call fail_input_io(position_status, unit, "RCI backspace after EOF", abort_handler)
        end subroutine position_before_endfile
    end subroutine scan_rci_matrix_block
end module rci_restart_records
