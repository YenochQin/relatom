module csf_occupation_storage
    use iso_fortran_env, only: int8
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_subshell_occupations
    implicit none (type, external)
    private
    public :: pending_basis, allocate_occupations, install_occupations

    type :: pending_basis
        integer(int8), allocatable :: occupations(:,:)
    end type
contains
    subroutine allocate_occupations(incoming,n,status)
        type(pending_basis), intent(out) :: incoming
        integer, intent(in) :: n
        integer, intent(out) :: status
        allocate(incoming%occupations(max_orbitals,n),stat=status)
    end subroutine

    subroutine install_occupations(incoming)
        type(pending_basis), intent(inout) :: incoming
        call move_alloc(incoming%occupations,csf_subshell_occupations)
    end subroutine
end module csf_occupation_storage
