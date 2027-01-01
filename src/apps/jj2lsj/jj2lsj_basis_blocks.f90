! Map the validated mixing directory to contiguous, root-major blocks in memory.
module jj2lsj_basis_blocks
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mixing_file_format, only: mixing_file
    implicit none (type, external)

    ! Module interface
    private
    public :: mixing_block, build_mixing_layout, max_symmetry_blocks

    ! Module constants
    integer, parameter :: max_symmetry_blocks = 20

    ! Derived types
    type :: mixing_block
        ! Components
        integer :: first_csf, last_csf, first_level, last_level
        ! Zero-based element offsets, independent of the stream's byte positions.
        integer(int64) :: offset, end_offset
        ! Both subscripts retain their one-based global input numbering.
        real(real64), contiguous, pointer :: values(:,:) => null()
    end type

contains
    subroutine build_mixing_layout(file, blocks)
        ! Arguments
        type(mixing_file), intent(in) :: file
        type(mixing_block), intent(out) :: blocks(:)

        ! Local declarations
        integer :: b
        integer(int64) :: csfs, levels, offset, n, k

        if (file%block_count < 1 .or. file%block_count > size(blocks)) error stop "JJ2LSJ invalid mixing block count"
        if (file%coefficient_count < 1 .or. file%coefficient_count > shiftr(huge(0_int64),3)) &
            error stop "JJ2LSJ mixing coefficient byte count out of range"
        csfs = 0
        levels = 0
        offset = 0
        do b = 1, file%block_count
            n = file%block_directory(3,b)
            k = file%block_directory(4,b)
            ! Header totals fit default integers. Bound each addition before narrowing.
            if (n < 1 .or. n > file%csf_count-csfs .or. k < 1 .or. k > min(n,file%level_count-levels) .or. &
                file%block_directory(5,b) /= levels) error stop "JJ2LSJ invalid mixing block extent"
            if (k > (file%coefficient_count-offset)/n) error stop "JJ2LSJ mixing block exceeds coefficient count"
            blocks(b)%first_csf = int(csfs+1)
            blocks(b)%first_level = int(levels+1)
            blocks(b)%offset = offset
            csfs = csfs+n
            levels = levels+k
            offset = offset+n*k
            blocks(b)%last_csf = int(csfs)
            blocks(b)%last_level = int(levels)
            blocks(b)%end_offset = offset
        end do
        if (csfs /= file%csf_count .or. levels /= file%level_count .or. offset /= file%coefficient_count) &
            error stop "JJ2LSJ mixing layout totals disagree"
    end subroutine build_mixing_layout
end module jj2lsj_basis_blocks
