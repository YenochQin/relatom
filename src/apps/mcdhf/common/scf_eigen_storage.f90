module scf_eigen_storage
    use scf_subspace, only: subspace
    use input_error_handling, only: abort_input, fail_input_io
    implicit none (type,external)
    private
    type, public, extends(subspace) :: eigen_space
    contains
        procedure :: allocate_basis
        procedure :: build_diagonal
        procedure :: allocate_scratch
    end type
contains
    subroutine allocate_basis(self,abort_handler)
        class(eigen_space), intent(inout) :: self
        procedure(abort_input), optional :: abort_handler
        integer :: status
        allocate(self%work(self%length),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF eigenspace allocation",abort_handler)
    end subroutine

    subroutine build_diagonal(self,rank,ranks,abort_handler)
        class(eigen_space), intent(inout) :: self
        integer, intent(in) :: rank,ranks
        procedure(abort_input), optional :: abort_handler
        integer :: status
        allocate(self%diagonal(self%n),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF diagonal allocation",abort_handler)
        call self%diagonal_values(rank,ranks)
    end subroutine

    subroutine allocate_scratch(self)
        class(eigen_space), intent(inout) :: self
        integer :: status,n
        n=6*self%limit+self%roots
        allocate(self%scratch(n),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF integer workspace")
        allocate(self%selected(self%limit),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF root selection")
    end subroutine
end module scf_eigen_storage
