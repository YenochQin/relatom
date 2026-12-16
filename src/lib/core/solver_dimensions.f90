! Element counts for the default-integer solver and mixing-array interfaces.
module solver_dimensions
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none (type, external)

    ! Module interface
    private
    public :: solver_policy, ci_policy, mcdhf_policy, mcdhf_mpi_policy
    public :: davidson_workspace_size, block_offsets

    type :: solver_policy
        integer :: leading_order, extra_columns
    contains
        procedure :: subspace_limit
    end type solver_policy
    type(solver_policy), parameter :: ci_policy = solver_policy(2000,60)
    type(solver_policy), parameter :: mcdhf_policy = solver_policy(4000,40)
    type(solver_policy), parameter :: mcdhf_mpi_policy = solver_policy(4000,80)
contains
    pure integer function subspace_limit(self, n, roots) result(limit)
        class(solver_policy), intent(in) :: self
        integer, intent(in) :: n, roots

        limit = int(min(int(n,int64), 2_int64*roots+self%extra_columns))
    end function subspace_limit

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
