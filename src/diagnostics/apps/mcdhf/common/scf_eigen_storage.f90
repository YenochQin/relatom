module scf_eigen_storage
    use scf_subspace, only: subspace
    use input_error_handling, only: abort_input, fail_input_io
    use iso_fortran_env, only: int64
    use memory_ledger, only: memory_object
    use debug_output_settings, only: trace_rank
    implicit none (type,external)
    private
    type, public, extends(subspace) :: eigen_space
        type(memory_object) :: basis, diagonal_object, integer_object, selection_object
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
        call self%basis%request("solver_basis",trace_rank,self%block,8_int64*self%length)
        allocate(self%work(self%length),stat=status)
        call self%basis%acquire(status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF eigenspace allocation",abort_handler)
    end subroutine

    subroutine build_diagonal(self,rank,ranks,abort_handler)
        class(eigen_space), intent(inout) :: self
        integer, intent(in) :: rank,ranks
        procedure(abort_input), optional :: abort_handler
        integer :: status
        call self%diagonal_object%request("solver_diagonal",rank,self%block,8_int64*self%n)
        allocate(self%diagonal(self%n),stat=status)
        call self%diagonal_object%acquire(status,promised=8_int64*self%n)
        if (status/=0) call fail_input_io(status,-1,"MCDHF diagonal allocation",abort_handler)
        call self%diagonal_values(rank,ranks)
        call self%diagonal_object%touch()
    end subroutine

    subroutine allocate_scratch(self)
        class(eigen_space), intent(inout) :: self
        integer :: status,n
        n=6*self%limit+self%roots
        call self%integer_object%request("solver_integers",0,self%block,4_int64*n)
        allocate(self%scratch(n),stat=status)
        call self%integer_object%acquire(status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF integer workspace")
        call self%selection_object%request("solver_selection",0,self%block,4_int64*self%limit)
        allocate(self%selected(self%limit),stat=status)
        call self%selection_object%acquire(status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF root selection")
    end subroutine
end module scf_eigen_storage
