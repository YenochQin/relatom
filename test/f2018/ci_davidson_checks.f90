! Replicated-basis negative control. Production uses mpi_davidson for all requests.
module ci_davidson_checks
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use blas_lapack_interfaces, only: daxpy
    use mpi_davidson_checks, only: spectral_norm, basis_errors
    use davidson_callbacks, only: davidson_matrix_vector_operator, davidson_context
    use mpi_state, only: mpi_rank, mpi_bcast, mpi_allreduce, mpi_comm_world, mpi_logical, mpi_double_precision, mpi_max
    use mpi_io_errors, only: fail_input_io_mpi
    implicit none (type, external)
    private
    type, public, extends(davidson_context) :: replicated_session
    contains
        procedure :: apply
        procedure :: inspect
    end type
contains
    subroutine apply(self,multiply,purpose,n,width,vectors,images)
        class(replicated_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: purpose,n,width
        real(real64), intent(in) :: vectors(n,width)
        real(real64), intent(inout) :: images(n,width)
        if (purpose/=2.and.purpose/=3) self%product_status = -1
        call multiply(n,width,vectors,images)
    end subroutine

    subroutine inspect(self,multiply,stage,iteration,n,columns,first,high_end,basis,products)
        class(replicated_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        character(*), intent(in) :: stage
        integer, intent(in) :: iteration,n,columns,first
        logical, intent(in) :: high_end
        real(real64), intent(in) :: basis(n,columns), products(n,columns)
        if (.not.self%checks) error stop "unexpected basis inspection"
        call check_davidson_basis(multiply,stage,iteration,n,columns,first,high_end,basis,products)
    end subroutine

    subroutine check_davidson_basis(multiply, stage, iteration, matrix_order, column_count, first_column, &
        high_end, basis, products)
        procedure(davidson_matrix_vector_operator) :: multiply
        character(*), intent(in) :: stage
        integer, intent(in) :: iteration, matrix_order, column_count, first_column
        logical, intent(in) :: high_end
        real(real64), intent(in) :: basis(matrix_order,column_count), products(matrix_order,column_count)

        ! Recheck every column on restart. Between restarts only the appended columns
        ! change, so test their overlaps with the entire current basis.
        real(real64), allocatable :: reference(:,:), fresh(:,:), difference(:,:)
        real(real64) :: local_max(3), global_max(3), cache_error
        integer :: column, status, checked_columns

        checked_columns = column_count - first_column + 1
        allocate(reference(matrix_order,1), fresh(matrix_order,1))
        if (mpi_rank == 0) allocate(difference(matrix_order,checked_columns))
        local_max = 0.0_real64
        do column = first_column, column_count
            ! Broadcast a copy. Feeding each rank its own basis again could reproduce
            ! a bad cached product even when the local input vectors disagree.
            if (mpi_rank == 0) reference(:,1) = basis(:,column)
            call mpi_bcast(reference, matrix_order, mpi_double_precision, 0, mpi_comm_world, status)
            call multiply(matrix_order, 1, reference, fresh)
            if (mpi_rank == 0) then
                if (high_end) fresh = -fresh
                difference(:,column-first_column+1) = products(:,column) - fresh(:,1)
            end if
            call daxpy(matrix_order, -1.0_real64, basis(:,column), 1, reference(:,1), 1)
            call accumulate_max(local_max(1), norm2(reference(:,1)))
        end do
        call basis_errors(matrix_order, column_count, first_column, basis, products, local_max(2), local_max(3))
        call mpi_allreduce(local_max, global_max, size(local_max), mpi_double_precision, mpi_max, mpi_comm_world, status)
        if (mpi_rank == 0) then
            cache_error = spectral_norm(difference)
            write(output_unit,'(a,a,3(a,i0),4(a,es16.7e3))') "Davidson check ", stage, " iter=", iteration, &
                " subspace=", column_count, " first_col=", first_column, " rank_diff=", global_max(1), &
                " orth_error=", global_max(2), " projection_skew=", global_max(3), " cache_error=", cache_error
            flush(output_unit)
        end if
    end subroutine check_davidson_basis

    subroutine accumulate_max(maximum, value)
        real(real64), intent(inout) :: maximum
        real(real64), intent(in) :: value
        if (.not. ieee_is_finite(value)) call fail_input_io_mpi(0, -1, "Davidson check: nonfinite basis diagnostic")
        maximum = max(maximum, value)
    end subroutine accumulate_max

end module ci_davidson_checks
