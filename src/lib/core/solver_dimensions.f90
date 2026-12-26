! Element counts for the default-integer solver and mixing-array interfaces.
module solver_dimensions
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    implicit none (type, external)

    ! Module interface
    private
    public :: davidson_options, read_davidson_options, davidson_workspace_size, block_offsets

    ! One value per calculation. A compact profile changes only the column allowance.
    type :: davidson_options
        integer :: direct_diagonalization_limit = 2000
        integer :: initial_submatrix_order = 2000
        integer :: extra_subspace_columns = 80
        integer :: iterations_per_root = 200
        integer :: memory_expansion_width = 1
        real(real64) :: eigenvalue_tolerance = 1.0e-17_real64
        real(real64) :: coefficient_tolerance = 1.0e-9_real64
        real(real64) :: residual_tolerance = 1.0e-9_real64
    contains
        procedure :: initial_order
        procedure :: subspace_limit
        procedure :: ci_iteration_limit
        procedure :: mcdhf_iteration_limit
        procedure :: expansion_width
        procedure :: report_block
    end type davidson_options
contains
    subroutine read_davidson_options(options, abort_handler, report)
        use input_error_handling, only: abort_input, fail_input_io
        type(davidson_options), intent(out) :: options
        procedure(abort_input), optional :: abort_handler
        logical, optional, intent(in) :: report
        character(16) :: profile
        integer :: status

        options = davidson_options()
        call get_environment_variable("RELATOM_DAVIDSON_PROFILE",profile,status=status)
        if (status == 1) profile = "default"
        if (status /= 0 .and. status /= 1) profile = "invalid"
        select case (profile)
        case ("", "default")
            profile = "default"
        case ("compact")
            options%extra_subspace_columns = 40
        case default
            call fail_input_io(0,-1,"RELATOM_DAVIDSON_PROFILE must be default or compact",abort_handler)
        end select
        if (present(report)) then
            if (.not.report) return
        end if
        write(output_unit,'(2a,2(a,i0),/,1x,2(a,i0))') "Davidson profile=",trim(profile), &
            " direct_limit=",options%direct_diagonalization_limit," initial_order=",options%initial_submatrix_order, &
            " extra_columns=",options%extra_subspace_columns," iterations_per_root=",options%iterations_per_root
    end subroutine

    ! A direct solve always needs the entire block. Only the cold start is truncated.
    pure integer function initial_order(self,n) result(order)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: n

        order = n
        if (n > self%direct_diagonalization_limit) order = min(n,self%initial_submatrix_order)
    end function

    ! Zero requests only the packed solution. No Davidson basis is used on the direct path.
    pure integer function subspace_limit(self,n,roots) result(limit)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: n, roots

        limit = 0
        if (n > self%direct_diagonalization_limit) limit = int(min(int(n,int64),2_int64*roots+self%extra_subspace_columns))
    end function

    ! Keep the distinct block-size terms for a single CI solve and repeated SCF solves.
    pure integer function ci_iteration_limit(self,n,roots) result(budget)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: n, roots

        budget = max(self%iterations_per_root*roots,n/10)
    end function

    pure integer function mcdhf_iteration_limit(self,n,roots) result(budget)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: n, roots

        budget = min(self%iterations_per_root*roots,n)
    end function

    pure integer function expansion_width(self,roots,disk) result(width)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: roots
        logical, intent(in) :: disk

        width = merge(roots,min(self%memory_expansion_width,roots),disk)
    end function

    subroutine report_block(self,n,roots,limit,width,budget)
        class(davidson_options), intent(in) :: self
        integer, intent(in) :: n, roots, limit, width, budget
        write(output_unit,'(6(a,i0),3(a,es10.3))') "Davidson order=",n," roots=",roots, &
            " initial_limit=",self%initial_order(n)," subspace_limit=",limit," width=",width," budget=",budget, &
            " eigenvalue_tol=",self%eigenvalue_tolerance," coefficient_tol=",self%coefficient_tolerance, &
            " residual_tol=",self%residual_tolerance
    end subroutine

    ! Zero signals invalid dimensions or an unrepresentable offset. A zero limit
    ! requests just the packed vectors and eigenvalues (direct solves and workers).
    pure integer function davidson_workspace_size(n, roots, limit) result(length)
        integer, intent(in) :: n, roots, limit
        integer(int64) :: count

        length = 0
        if (roots < 1 .or. roots > n .or. limit < 0 .or. limit > n) return
        if (limit == 0) then
            count = (int(n,int64)+1)*roots
        else
            ! Bound the products before the sum, which can exceed even int64.
            if (roots > limit .or. int(n,int64)*limit > huge(length)) return
            count = (2_int64*n + 2_int64*limit + 11)*limit + roots
        end if
        if (count <= huge(length)) length = int(count)
    end function davidson_workspace_size

    ! Prefixes are zero-based. Only retained columns occupy the joint mixing array.
    ! A caller can omit all three offsets to validate before opening the output stream.
    pure subroutine block_offsets(rows, retained, total, invalid_block, csf_offsets, level_offsets, mixing_offsets)
        integer, intent(in) :: rows(:), retained(:)
        integer, intent(out) :: total, invalid_block
        integer, optional, intent(out) :: csf_offsets(size(rows)), level_offsets(size(rows)), mixing_offsets(size(rows))
        integer :: block, csfs, levels
        integer(int64) :: count

        invalid_block = -1
        total = 0
        if (size(rows) < 1 .or. size(rows) /= size(retained)) return
        csfs = 0
        levels = 0
        count = 0
        do block = 1, size(rows)
            invalid_block = block
            if (retained(block) < 1 .or. retained(block) > rows(block)) return
            if (present(csf_offsets)) csf_offsets(block) = csfs
            if (present(level_offsets)) level_offsets(block) = levels
            if (present(mixing_offsets)) mixing_offsets(block) = int(count)
            count = count + int(rows(block),int64)*retained(block)
            ! For positive counts the sum of products bounds both other prefixes.
            if (count > huge(total)) return
            csfs = csfs + rows(block)
            levels = levels + retained(block)
        end do
        total = int(count)
        invalid_block = 0
    end subroutine block_offsets
end module solver_dimensions
