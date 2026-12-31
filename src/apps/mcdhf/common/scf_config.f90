! EOL input shared by the serial and MPI drivers. The orbital basis and
! classification must be available before applying the radial overrides.
module scf_config
    use application_config, only: cfg_has, cfg_int, cfg_text, cfg_real, cfg_reals, cfg_item, cfg_join, cfg_flag
    use subshell_label_selection, only: config_subshells
    implicit none (type, external)
    private
    public :: scf_overrides, scf_selection, scf_weight_mode
contains
    subroutine scf_selection(key,indices,n)
        character(*), intent(in) :: key
        integer, intent(out) :: indices(*),n
        character(:), allocatable :: selection

        if (key=="spectroscopic_orbitals") then
            selection = cfg_join(key)
        else
            selection = cfg_text(key)
        end if
        call config_subshells(key,selection,indices,n)
    end subroutine

    integer function scf_weight_mode() result(mode)
        select case (cfg_text("level_weighting","standard"))
        case ("equal")
            mode = 1
        case ("user")
            mode = 9
        case default
            mode = 5
        end select
    end function

    subroutine scf_overrides()
        use grasp_parameters, only: max_orbitals
        use atomic_calculation_state, only: selected_level_count
        use fixed_orbital_flags, only: is_orbital_fixed
        use scf_iteration_state, only: maximum_scf_iterations, orbital_updates_per_scf_iteration, &
            minimum_radial_solver_iterations, radial_solution_methods
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use radial_node_count_settings, only: relative_extremum_cutoff
        use scf_damping_factors, only: orbital_damping_factors, mixing_damping_factors
        use orbital_inversion_flags, only: suppress_radial_inversion
        integer :: i, method, n, indices(max_orbitals)
        character(:), allocatable :: key

        maximum_scf_iterations = cfg_int("max_iterations",100)
        relative_extremum_cutoff = cfg_real("relative_extremum_cutoff",relative_extremum_cutoff)
        do method=1,cfg_int("radial_methods")
            key = cfg_item("radial_methods",method)
            call scf_selection(key,indices,n)
            do i=1,n
                if (.not.is_orbital_fixed(indices(i))) radial_solution_methods(indices(i)) = method
            end do
        end do
        if (cfg_has("suppress_radial_inversion")) then
            call scf_selection("suppress_radial_inversion",indices,n)
            do i=1,n
                if (.not.is_orbital_fixed(indices(i))) suppress_radial_inversion(indices(i)) = .true.
            end do
        end if
        if (cfg_has("orbital_damping_factor")) then
            call config_subshells("damping_orbitals",cfg_text("damping_orbitals","*"),indices,n)
            do i=1,n
                if (.not.is_orbital_fixed(indices(i))) orbital_damping_factors(indices(i)) = cfg_real("orbital_damping_factor")
            end do
        end if
        if (cfg_flag("scalar_mixing")) then
            mixing_damping_factors(:selected_level_count) = cfg_real("mixing_damping_factors")
        else if (cfg_has("mixing_damping_factors")) then
            mixing_damping_factors(:selected_level_count) = cfg_reals("mixing_damping_factors",selected_level_count)
        end if
        orbital_updates_per_scf_iteration = cfg_int("orbital_updates_per_scf_iteration",orbital_updates_per_scf_iteration)
        minimum_radial_solver_iterations = cfg_int("minimum_radial_solver_iterations",3)
        enforce_orbital_orthogonality = cfg_flag("enforce_orbital_orthogonality",.true.)
    end subroutine
end module scf_config
