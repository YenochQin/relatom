! Dispatch the selected methods for constructing the initial orbitals.
module generate_initial_radial_wavefunctions_interface
    use terminal_output, only: write_line
    use input_error_handling, only: flush_answer_prompt, read_path_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: generate_initial_radial_wavefunctions
contains

    subroutine generate_initial_radial_wavefunctions(default_orbital_path)
        ! Module dependencies
        use calculation_file_units, only: calculation_log_unit
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, input_unit, output_unit
        use radial_node_count_settings, only: relative_extremum_cutoff
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
        use calculation_input_defaults, only: nondefault_options_flag
        use initial_orbital_selection, only: orbital_initialized
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: max_orbitals, orbital_count, orbital_kappa, orbital_origin_exponents, &
            orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description, orbital_from_file
        use yes_no_input, only: read_yes_no

        ! Procedure interfaces
        use build_thomas_fermi_potential_interface, only: build_thomas_fermi_potential
        use print_uninitialized_orbitals_interface, only: print_uninitialized_orbitals

        ! Module dependencies
        use subshell_label_selection, only: select_subshell_labels

        ! Procedure interfaces
        use estimate_from_saved_orbitals_interface, only: estimate_from_saved_orbitals
        use estimate_thomas_fermi_orbitals_interface, only: estimate_thomas_fermi_orbitals
        use estimate_hydrogenic_orbitals_interface, only: estimate_hydrogenic_orbitals
        use write_initial_wavefunction_summary_interface, only: write_initial_wavefunction_summary
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: default_orbital_path

        ! Local declarations
        integer :: storage_status
        integer  :: selected_orbital_indices(max_orbitals)
        integer :: orbital_index, absolute_kappa, estimation_method, selected_subshell_count, selected_subshell_index
        real(real64) :: nuclear_charge_ratio_squared, kappa_squared
        logical :: all_initialized, input_file_exists
        logical, save :: revise_estimates = .false.
        character(:), allocatable :: input_orbital_path

        ! The node counter ignores extrema below 5% of the sampled peak amplitude.
        relative_extremum_cutoff = 0.05_real64
        call build_thomas_fermi_potential
        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, storage_status)
        if (storage_status /= 0) error stop "generate_initial_radial_wavefunctions: cannot allocate radial orbital set"

        ! The point-nucleus origin exponent is sqrt(kappa**2 - (Z/c)**2).
        nuclear_charge_ratio_squared = nuclear_charge/speed_of_light_au
        nuclear_charge_ratio_squared = nuclear_charge_ratio_squared*nuclear_charge_ratio_squared

        do orbital_index = 1, orbital_count
            orbital_initialized(orbital_index) = .false.
            orbital_from_file(orbital_index) = .false.
            orbital_source_description(orbital_index) = " "

            absolute_kappa = abs(orbital_kappa(orbital_index))
            if (nuclear_model_parameter_count > 0) then
                orbital_origin_exponents(orbital_index) = real(absolute_kappa, kind=real64)
            else if (nuclear_model_parameter_count == 0) then
                kappa_squared = real(absolute_kappa*absolute_kappa, kind=real64)
                if (kappa_squared >= nuclear_charge_ratio_squared) then
                    orbital_origin_exponents(orbital_index) = sqrt(kappa_squared - nuclear_charge_ratio_squared)
                else
                    write (error_unit, *) "generate_initial_radial_wavefunctions: Imaginary gamma parameter ", "for ", &
                        orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), " orbital;"
                    write (error_unit, '(1x,2a,1x,es0.16e3,a)') "the point model for the nucleus ", &
                        "is inappropriate for Z >", speed_of_light_au, "."
                    stop
                end if
            end if
        end do
        call print_uninitialized_orbitals (all_initialized)
        do
            do while (.not.all_initialized)
                do
                    write (output_unit, "(/,A)") "Choose an orbital source:"
                    write (output_unit, "(A)") "  1  Saved radial wavefunction file", &
                        "  2  Thomas-Fermi", &
                        "  3  Screened hydrogenic", &
                        "  4  Screened hydrogenic with a custom Z shift"

                    call flush_answer_prompt()
                    read (input_unit, *) estimation_method
                    write (output_unit, "(a)") ""
                    if (estimation_method<1 .or. estimation_method>4) then
                        write (error_unit, "(A)") "Enter a method from 1 to 4."
                    else
                        exit
                    end if
                end do

                if (estimation_method == 1) then
                    do
                        call write_line(output_unit, "Saved wavefunction file ["//default_orbital_path//"]:")
                        call read_path_answer(input_orbital_path, "Saved wavefunction")
                        if (len_trim(input_orbital_path) == 0) input_orbital_path = default_orbital_path

                        if (len_trim(input_orbital_path) >= 2) then
                            select case (input_orbital_path(len_trim(input_orbital_path)-1:len_trim(input_orbital_path)))
                            case (".w", ".W")
                                error stop "Use a .wfn radial wavefunction file: "//trim(input_orbital_path)
                            end select
                        end if
                        inquire(file=input_orbital_path, exist=input_file_exists)
                        if (.not.input_file_exists) then
                            write (error_unit, "(2A)") "File not found: ", trim(input_orbital_path)
                        else
                            exit
                        end if
                    end do
                end if

                write (output_unit, "(A)") "Select subshells (* for all):"
                block
                    use input_error_handling, only: fail_file_io
                    integer :: file_status
                    character(512) :: file_message
                    open(newunit=calculation_log_unit, status="SCRATCH", &
                        action="readwrite", iostat=file_status, iomsg=file_message)
                    if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
                end block
                call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
                close(calculation_log_unit, status="DELETE")
                calculation_log_unit = -1

                if (estimation_method == 1) then
                    call estimate_from_saved_orbitals (selected_orbital_indices, selected_subshell_count, input_orbital_path)
                else if (estimation_method == 2) then
                    call estimate_thomas_fermi_orbitals (selected_orbital_indices, selected_subshell_count)
                else if (estimation_method == 3) then
                    call estimate_hydrogenic_orbitals (selected_orbital_indices, selected_subshell_count, &
                        revise_estimates, estimation_method)
                else if (estimation_method == 4) then
                    call estimate_hydrogenic_orbitals (selected_orbital_indices, selected_subshell_count, &
                        revise_estimates, estimation_method)
                end if

                call print_uninitialized_orbitals (all_initialized)
            end do
            if (nondefault_options_flag == 0) then
                revise_estimates = .false.
            else
                write (output_unit, "(/,A)") "Orbital estimates before orthogonalization"
                call write_initial_wavefunction_summary(output_unit, final_report=.false.)
                revise_estimates = read_yes_no("Revise any of these estimates? (y/n)")
            end if

            if (.not.revise_estimates) exit
            do
                write (output_unit, *) "Enter the list of subshells whose radial ", &
                    "wavefunctions are to be revised:"
                block
                    use input_error_handling, only: fail_file_io
                    integer :: file_status
                    character(512) :: file_message
                    open(newunit=calculation_log_unit, status="SCRATCH", &
                        action="readwrite", iostat=file_status, iomsg=file_message)
                    if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
                end block
                call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
                close(calculation_log_unit, status="DELETE")
                calculation_log_unit = -1
                if (selected_subshell_count /= 0) exit
            end do
            do selected_subshell_index = 1, selected_subshell_count
                orbital_index = selected_orbital_indices(selected_subshell_index)
                orbital_initialized(orbital_index) = .false.
                orbital_from_file(orbital_index) = .false.
                orbital_source_description(orbital_index) = " "
            end do
            all_initialized = .false.
        end do

    end subroutine generate_initial_radial_wavefunctions
end module generate_initial_radial_wavefunctions_interface
