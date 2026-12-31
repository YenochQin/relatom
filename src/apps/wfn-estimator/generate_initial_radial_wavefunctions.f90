! Dispatch the selected methods for constructing the initial orbitals.
module generate_initial_radial_wavefunctions_interface
    use application_config, only: cfg_text, cfg_flag, cfg_int, cfg_real, cfg_item, cfg_reals, cfg_has, config_error
    implicit none (type, external)

    ! Module interface
    private
    public :: generate_initial_radial_wavefunctions
contains

    subroutine generate_initial_radial_wavefunctions()
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use radial_node_count_settings, only: relative_extremum_cutoff
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
        use initial_orbital_selection, only: orbital_initialized
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: max_orbitals, orbital_count, orbital_kappa, orbital_origin_exponents, &
            orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description, orbital_from_file

        ! Procedure interfaces
        use build_thomas_fermi_potential_interface, only: build_thomas_fermi_potential

        ! Module dependencies

        ! Procedure interfaces
        use estimate_from_saved_orbitals_interface, only: estimate_from_saved_orbitals
        use estimate_thomas_fermi_orbitals_interface, only: estimate_thomas_fermi_orbitals
        use estimate_hydrogenic_orbitals_interface, only: estimate_hydrogenic_orbitals
        implicit none (type, external)

        integer :: storage_status, orbital_index, absolute_kappa
        real(real64) :: nuclear_charge_ratio_squared, kappa_squared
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
                    write (error_unit, '(1x,2a,es24.16e3,a)') "the point model for the nucleus ", &
                        "is inappropriate for Z >", speed_of_light_au, "."
                    stop
                end if
            end if
        end do
        call estimate_round("",.false.)
        do orbital_index=1,cfg_int("revisions")
            call estimate_round(cfg_item("revisions",orbital_index)//".",.true.)
        end do
        return
    contains
        subroutine estimate_round(prefix,revision)
            use subshell_label_selection, only: config_subshells
            use print_uninitialized_orbitals_interface, only: print_uninitialized_orbitals
            use hydrogenic_screening, only: orbital_screening_constants
            character(*), intent(in) :: prefix
            logical, intent(in) :: revision
            character(:), allocatable :: method, path, key
            integer :: indices(max_orbitals), n, missing, mode
            logical :: exists, complete

            if (revision) then
                key = prefix//"orbitals"
                call config_subshells(key,cfg_text(key),indices,n)
                orbital_initialized(indices(:n)) = .false.
                orbital_from_file(indices(:n)) = .false.
                orbital_source_description(indices(:n)) = ""
            end if
            if (cfg_has(prefix//"previous_wfn")) then
                path = cfg_text(prefix//"previous_wfn")
                inquire(file=path,exist=exists)
                if (.not.exists) call config_error(prefix//"previous_wfn","file not found: "//path)
                key = prefix//"previous_orb"
                call config_subshells(key,cfg_text(key,"*"),indices,n)
                call estimate_from_saved_orbitals(indices,n,path)
            end if
            if (all(orbital_initialized(:orbital_count))) return
            method = cfg_text(prefix//"new_add_method")
            if (method=="") then
                call print_uninitialized_orbitals(complete)
                call config_error(prefix//"previous_wfn","projection left missing orbitals")
            end if
            key = prefix//"new_add_orb"
            call config_subshells(key,cfg_text(key,"*"),indices,n)
            if (method=="file") then
                path = cfg_text(prefix//"new_add_wfn")
                inquire(file=path,exist=exists)
                if (.not.exists) call config_error(prefix//"new_add_wfn","file not found: "//path)
                call estimate_from_saved_orbitals(indices,n,path)
            end if
            if (method=="file" .or. method=="thomas-fermi") then
                if (any(.not.orbital_initialized(indices(:n)))) call estimate_thomas_fermi_orbitals(indices,n)
                if (.not.cfg_flag(prefix//"allow_hydrogenic_fallback")) method = ""
            end if
            if (method/="" .and. any(.not.orbital_initialized(indices(:n)))) then
                mode = merge(4,3,method=="shifted-hydrogenic")
                if (revision) then
                    missing = count(.not.orbital_initialized(indices(:n)))
                    indices(:missing) = pack(indices(:n),.not.orbital_initialized(indices(:n)))
                    n = missing
                    orbital_screening_constants(indices(:n)) = cfg_reals(prefix//"screening_constants",n)
                end if
                call estimate_hydrogenic_orbitals(indices,n,mode,cfg_real(prefix//"z_shift"))
            end if
            call print_uninitialized_orbitals(complete)
            if (.not.complete) call config_error(key,"uninitialized orbitals remain")
        end subroutine

    end subroutine generate_initial_radial_wavefunctions
end module generate_initial_radial_wavefunctions_interface
