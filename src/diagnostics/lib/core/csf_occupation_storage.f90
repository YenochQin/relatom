module csf_occupation_storage
    use iso_fortran_env, only: int8, int64
    use memory_ledger, only: memory_object
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_subshell_occupations
    implicit none (type, external)
    private
    public :: pending_basis, allocate_occupations, install_occupations

    type(memory_object), public :: occupation_storage
    type :: pending_basis
        type(memory_object) :: storage
        integer(int8), allocatable :: occupations(:,:)
    end type
contains
    subroutine allocate_occupations(incoming,n,status)
        type(pending_basis), intent(out) :: incoming
        integer, intent(in) :: n
        integer, intent(out) :: status
        call incoming%storage%request('csf',0,0,int(max_orbitals,int64)*n)
        allocate(incoming%occupations(max_orbitals,n),stat=status)
        call incoming%storage%acquire(status,promised=int(max_orbitals,int64)*n)
    end subroutine

    subroutine install_occupations(incoming)
        type(pending_basis), intent(inout) :: incoming
        call incoming%storage%touch()
        call move_alloc(incoming%occupations,csf_subshell_occupations)
        call incoming%storage%move_to(occupation_storage)
    end subroutine
end module csf_occupation_storage
