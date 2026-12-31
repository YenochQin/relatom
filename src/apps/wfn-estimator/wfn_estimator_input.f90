! Load orbital metadata from the RelAtom CSF TOML header.
module wfn_estimator_input
    ! Module dependencies
    use iso_fortran_env, only: error_unit
    use radial_header_table, only: radial_header, read_radial_header
    use grasp_parameters, only: csf_orbital_letters
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa, orbital_l, orbital_two_j, &
        orbital_symmetry_labels
    use atomic_calculation_state, only: electron_count
    implicit none (type, external)

    ! Module interface
    private
    public :: load_radial_header

contains

    subroutine require_input(condition, message)
        ! Arguments
        logical, intent(in) :: condition
        character(len=*), intent(in) :: message
        if (.not. condition) then
            write(error_unit, "(A)") "Error [Input] wfn-estimator input: "//message
            error stop 1
        end if
    end subroutine require_input

    subroutine load_radial_header(header_path, core_subshell_count)
        ! Arguments
        character(*), intent(in) :: header_path
        integer, intent(out) :: core_subshell_count

        ! Local declarations
        type(radial_header) :: header
        character(:), allocatable :: problem
        integer :: orbital_index, angular_momentum

        call read_radial_header(header_path, header, problem)
        if (allocated(problem)) call require_input(.false.,problem)
        orbital_count = header%count
        core_subshell_count = header%core_count
        electron_count = header%electrons
        orbital_principal_n(:orbital_count) = header%n
        orbital_kappa(:orbital_count) = header%kappa
        orbital_l(:orbital_count) = header%l
        orbital_two_j(:orbital_count) = 2*abs(header%kappa)-1
        do orbital_index = 1, orbital_count
            angular_momentum = header%l(orbital_index)
            orbital_symmetry_labels(orbital_index) = csf_orbital_letters(angular_momentum+1:angular_momentum+1)// &
                merge("-", " ", header%kappa(orbital_index) > 0)
        end do
    end subroutine load_radial_header
end module wfn_estimator_input
