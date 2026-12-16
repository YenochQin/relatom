! Isolate the CI iteration budget and MCDHF subspace capacity on the same
! sine-chain operator. The direct leading block supplies the coordinate seeds.
program davidson_policies
    use iso_fortran_env, only: real64, int64
    use ieee_arithmetic, only: ieee_is_finite
    use solver_dimensions, only: davidson_options, davidson_workspace_size
    use davidson_eigensolver, only: solve_davidson_eigenpairs
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
    use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use mpi_davidson, only: mpi_davidson_session
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_rank, mpi_comm_size, mpi_rank, mpi_process_count
    implicit none (type, external)
    type(mpi_davidson_session) :: session
    type(davidson_options) :: options, compact
    integer :: status
    real(real64), parameter :: tolerance = 1.e-9_real64

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    ! Pin the old CI counterexample independently of the new production threshold.
    call compare(2279,3,2000,66,300,2048)
    call compare(2279,3,2000,66,600,0)
    compact = davidson_options(extra_subspace_columns=40)
    ! Preserve the prior 4000-row reference without changing the chain length.
    call compare(4279,3,4000,86,600,0)
    call compare(4169,1,4000,42,200,2048)
    call compare(4169,1,4000,82,200,0)
    ! Recreate the same 280- and 170-site chains after the current leading block.
    call compare(2279,3,options%initial_order(2279),options%subspace_limit(2279,3),options%ci_iteration_limit(2279,3),0)
    call compare(2169,1,compact%initial_order(2169),compact%subspace_limit(2169,1),compact%mcdhf_iteration_limit(2169,1),2048)
    call compare(2169,1,options%initial_order(2169),options%subspace_limit(2169,1),options%mcdhf_iteration_limit(2169,1),0)
    call mpi_finalize(status)
contains
    subroutine compare(n,roots,leading,limit,budget,expected)
        integer, intent(in) :: n, roots, leading, limit, budget, expected
        integer :: pass, column, pos, first, stride, low, high, initial, width, iterations, products, code, packed
        integer :: selection(limit), scratch(6*limit+roots), serial_counts(2)
        real(real64) :: diagonal(n), energy_tol, coefficient_tol, residual_tol, residual
        real(real64), allocatable :: work(:), reference(:)
        logical :: upper, same_bits

        diagonal = 6
        if (roots == 3) diagonal(1:2) = [-4,-3]
        diagonal(roots) = 2
        diagonal(leading+1:) = 2
        packed = (n+1)*roots
        allocate(work(davidson_workspace_size(n,roots,limit)),reference(packed))
        allocate(hamiltonian_values(2*n),matrix_partner_indices(2*n),stored_segment_end_offsets(0:n))
        do pass = 1,2
            first = merge(1,mpi_rank+1,pass==1)
            stride = merge(1,mpi_process_count,pass==1)
            stored_segment_end_offsets = 0
            pos = 0
            do column = first,n,stride
                if (column > leading) then
                    pos = pos+1
                    matrix_partner_indices(pos) = merge(roots,column-1,column==leading+1)
                    hamiltonian_values(pos) = -1
                end if
                pos = pos+1
                matrix_partner_indices(pos) = column
                hamiltonian_values(pos) = diagonal(column)
                stored_segment_end_offsets(column) = pos
            end do
            work = 0
            do column = 1,roots
                work((column-1)*n+column) = 1
            end do
            if (pass == 1) then
                low = 1
                high = roots
                initial = roots
                width = 1
                energy_tol = 1.e-17_real64
                coefficient_tol = tolerance
                residual_tol = tolerance
                call solve_davidson_eigenpairs(multiply_sparse_symmetric_matrix,n,limit,diagonal,low,high,selection, &
                    initial,width,energy_tol,coefficient_tol,residual_tol,budget,work,size(work),scratch,size(scratch), &
                    upper,iterations,products,code)
                reference = work(:packed)
                serial_counts = [iterations,products]
            else
                call session%solve(multiply_mpi_sparse_matrix,1,2,diagonal,roots,limit,1,budget,work, &
                    iterations,products,code,.false.)
                if (any([iterations,products] /= serial_counts)) error stop "different matched-policy counts"
            end if
            if (code /= expected) error stop "unexpected policy outcome"
            if (code == 2048 .and. iterations /= budget) error stop "wrong exhausted budget"
            ! Failed approximations are diagnostic only and never broadcast.
            if (pass == 2 .and. mpi_rank /= 0 .and. code /= 0) cycle
            if (.not. all(ieee_is_finite(work(:packed)))) error stop "nonfinite policy result"
            call check_chain(n,roots,leading,work(:packed),code,residual)
            if (pass == 2 .and. mpi_rank == 0) then
                same_bits = all(transfer(reference,[0_int64]) == transfer(work(:packed),[0_int64]))
                write(*,'(6(a,i0),a,es14.6,a,l1)') "n=",n," L=",limit," budget=",budget," status=",code, &
                    " iterations=",iterations," products=",products," residual=",residual," bitwise=",same_bits
                if (maxval(abs(reference(n*roots+1:)-work(n*roots+1:packed))) > tolerance) error stop "energy disagreement"
                do column = 1,roots
                    first = (column-1)*n+1
                    associate (x => work(first:first+n-1), y => reference(first:first+n-1))
                        if (min(norm2(x-y),norm2(x+y)) > tolerance) error stop "vector disagreement"
                    end associate
                end do
            end if
        end do
        deallocate(hamiltonian_values,matrix_partner_indices,stored_segment_end_offsets)
    end subroutine

    subroutine check_chain(n,roots,leading,packed,code,residual)
        integer, intent(in) :: n, roots, leading, code
        real(real64), intent(in) :: packed((n+1)*roots)
        real(real64), intent(out) :: residual
        real(real64) :: vector(n), image(n), energy, angle, expected(n)
        integer :: root, j, length
        length = n-leading+1
        angle = acos(-1.0_real64)/(length+1)
        do root = 1,roots
            vector = packed((root-1)*n+1:root*n)
            energy = packed(n*roots+root)
            expected = 0
            if (root < roots) then
                expected(root) = 1
                if (abs(energy-(root-5)) > tolerance) error stop "wrong isolated root"
                if (min(norm2(vector-expected),norm2(vector+expected)) > tolerance) error stop "isolated vector"
                cycle
            end if
            image = 6*vector
            if (roots == 3) image(1:2) = [-4,-3]*vector(1:2)
            image(roots) = 2*vector(roots)-vector(leading+1)
            image(leading+1:n) = 2*vector(leading+1:n)-[vector(roots),vector(leading+1:n-1)]
            image(leading+1:n-1) = image(leading+1:n-1)-vector(leading+2:n)
            residual = norm2(image-energy*vector)
            if ((residual < tolerance) .neqv. (code == 0)) error stop "independent chain residual"
            if (code /= 0) cycle
            expected(roots) = sin(angle)
            expected(leading+1:) = [(sin(j*angle),j=2,length)]
            expected = expected*sqrt(2.0_real64/(length+1))
            if (abs(energy-(2-2*cos(angle))) > tolerance) error stop "wrong chain root"
            if (min(norm2(vector-expected),norm2(vector+expected)) > 1.e-8_real64) error stop "wrong sine eigenvector"
        end do
    end subroutine
end program davidson_policies
