! Inspect a stored CSF--MIX stream without modifying it. The production reader validates the
! header, block directory and level table. Coefficient checks read one block at a time, so the
! largest block bounds the coefficient memory.
module mixing_snapshot_inspection
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    private
    public :: inspected_mixing_block, inspected_mixing_root, inspected_mixing_snapshot, inspect_mixing_snapshot

    ! Normalized vectors stay far below this. It keeps every Gram product finite.
    real(real64), parameter :: magnitude_limit = 1.0e50_real64

    ! status is ok, invalid_input or unavailable for each block, root and file.
    type :: inspected_mixing_block
        integer :: block_index = 0, two_j = 0, parity = 0, csf_count = 0, level_count = 0, first_level = 0, &
            gram_row = 0, gram_column = 0
        integer(int64) :: coefficient_offset = 0
        logical :: levels_available = .false., gram_available = .false., energies_nondecreasing = .false.
        character(:), allocatable :: status, reason
        real(real64) :: gram_max_error = 0.0_real64
    end type

    type :: inspected_mixing_root
        integer :: block_index = 0, level_in_block = 0, global_level = 0, root = 0, dominant_csf = 0
        logical :: level_available = .false., coefficients_available = .false.
        character(:), allocatable :: status, reason
        real(real64) :: energy = 0.0_real64, norm = 0.0_real64, dominant_coefficient = 0.0_real64
    end type

    type :: inspected_mixing_snapshot
        character(:), allocatable :: status, reason
        integer :: electron_count = 0, orbital_count = 0, block_count = 0, csf_count = 0, level_count = 0
        integer(int64) :: coefficient_count = 0
        character(64) :: basis_id = ""
        type(inspected_mixing_block), allocatable :: blocks(:)
        type(inspected_mixing_root), allocatable :: roots(:)
    end type
contains
    subroutine inspect_mixing_snapshot(path, snapshot)
        use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block
        character(*), intent(in) :: path
        type(inspected_mixing_snapshot), intent(out) :: snapshot
        type(mixing_file) :: file
        character(:), allocatable :: message
        integer :: io_status, close_status, block_index, csf_count, level_count, j_code, parity, level_index

        snapshot%status = "ok"
        snapshot%reason = ""
        call open_mixing_input(file, path, status=io_status, message=message)
        if (io_status /= 0) then
            snapshot%status = "invalid_input"
            snapshot%reason = message
            allocate(snapshot%blocks(0), snapshot%roots(0))
            return
        end if
        snapshot%electron_count = file%electron_count
        snapshot%orbital_count = file%orbital_count
        snapshot%block_count = file%block_count
        snapshot%csf_count = file%csf_count
        snapshot%level_count = file%level_count
        snapshot%coefficient_count = file%coefficient_count
        snapshot%basis_id = file%basis_id
        allocate(snapshot%blocks(file%block_count), snapshot%roots(file%level_count))
        do
            call next_mixing_block(file, block_index, csf_count, level_count, j_code, parity, io_status)
            if (io_status /= 0) exit
            associate(block => snapshot%blocks(block_index))
                block%block_index = block_index
                block%two_j = j_code - 1
                block%parity = parity
                block%csf_count = csf_count
                block%level_count = level_count
                block%first_level = int(file%block_directory(5,block_index)) + 1
                block%coefficient_offset = file%block_directory(6,block_index)
                block%status = "ok"
                block%reason = ""
                do level_index = 1, level_count
                    associate(root => snapshot%roots(block%first_level+level_index-1))
                        root%block_index = block_index
                        root%level_in_block = level_index
                        root%global_level = block%first_level + level_index - 1
                        root%status = "ok"
                        root%reason = ""
                    end associate
                end do
                call inspect_mixing_block(file, block, snapshot%roots(block%first_level:block%first_level+level_count-1))
            end associate
        end do
        close(file%unit, iostat=close_status)
        ! Input errors take precedence over checks that could not be completed.
        do block_index = 1, snapshot%block_count
            if (snapshot%blocks(block_index)%status == "invalid_input") then
                snapshot%status = "invalid_input"
                snapshot%reason = "mixing blocks failed file checks"
            else if (snapshot%blocks(block_index)%status == "unavailable" .and. snapshot%status == "ok") then
                snapshot%status = "unavailable"
                snapshot%reason = "mixing block checks could not be completed"
            end if
        end do
    end subroutine inspect_mixing_snapshot

    subroutine inspect_mixing_block(file, block, roots)
        use mixing_file_format, only: mixing_file, read_mixing_levels, read_mixing_vectors
        type(mixing_file), intent(in) :: file
        type(inspected_mixing_block), intent(inout) :: block
        type(inspected_mixing_root), intent(inout) :: roots(:)
        integer, allocatable :: root_numbers(:)
        real(real64), allocatable :: energies(:), coefficients(:)
        real(real64) :: shift
        character(:), allocatable :: message
        integer :: io_status, level_index, other_index, unusable_csf
        logical :: oversized
        integer(int64) :: first_coefficient, csf_count

        csf_count = block%csf_count
        allocate(root_numbers(block%level_count), energies(block%level_count))
        call read_mixing_levels(file, root_numbers, shift, energies, io_status, message)
        if (io_status /= 0) then
            call reject_block(block, roots, "invalid_input", message)
            return
        end if
        block%levels_available = .true.
        do level_index = 1, block%level_count
            roots(level_index)%root = root_numbers(level_index)
            roots(level_index)%energy = energies(level_index)
            roots(level_index)%level_available = .true.
        end do
        do level_index = 1, block%level_count
            do other_index = level_index+1, block%level_count
                if (root_numbers(other_index) == root_numbers(level_index)) then
                    call reject_block(block, roots, "invalid_input", "duplicate ASF root index")
                    return
                end if
            end do
        end do
        block%energies_nondecreasing = all(energies(2:) >= energies(:block%level_count-1))
        allocate(coefficients(csf_count*block%level_count), stat=io_status)
        if (io_status /= 0) then
            call reject_block(block, roots, "unavailable", "Cannot allocate the block coefficients")
            return
        end if
        call read_mixing_vectors(file, coefficients, block%csf_count, io_status, message)
        if (io_status /= 0) then
            call reject_block(block, roots, "invalid_input", message)
            return
        end if
        do level_index = 1, block%level_count
            first_coefficient = (level_index-1)*csf_count
            unusable_csf = first_unusable(coefficients(first_coefficient+1:first_coefficient+csf_count), oversized)
            if (unusable_csf > 0) then
                roots(level_index)%status = "invalid_input"
                if (oversized) then
                    roots(level_index)%reason = "coefficient beyond 1e50 at CSF "//integer_string(unusable_csf)
                else
                    roots(level_index)%reason = "nonfinite coefficient at CSF "//integer_string(unusable_csf)
                end if
                block%status = "invalid_input"
                block%reason = "unusable coefficients"
                cycle
            end if
            associate(vector => coefficients(first_coefficient+1:first_coefficient+csf_count))
                roots(level_index)%norm = norm2(vector)
                roots(level_index)%dominant_csf = maxloc(abs(vector), dim=1)
                roots(level_index)%dominant_coefficient = vector(roots(level_index)%dominant_csf)
                roots(level_index)%coefficients_available = .true.
            end associate
        end do
        if (block%status == "ok") call measure_gram_error(coefficients, csf_count, block)
    end subroutine inspect_mixing_block

    subroutine reject_block(block, roots, status, reason)
        type(inspected_mixing_block), intent(inout) :: block
        type(inspected_mixing_root), intent(inout) :: roots(:)
        character(*), intent(in) :: status, reason
        integer :: level_index

        block%status = status
        block%reason = reason
        do level_index = 1, size(roots)
            roots(level_index)%status = status
            roots(level_index)%reason = reason
        end do
    end subroutine reject_block

    ! Record max |C^T C - I| and its position for one block of finite vectors.
    subroutine measure_gram_error(coefficients, csf_count, block)
        real(real64), intent(in) :: coefficients(:)
        integer(int64), intent(in) :: csf_count
        type(inspected_mixing_block), intent(inout) :: block
        integer :: row_level, column_level
        integer(int64) :: row_offset, column_offset
        real(real64) :: error

        block%gram_max_error = 0.0_real64
        block%gram_row = 1
        block%gram_column = 1
        do column_level = 1, block%level_count
            column_offset = (column_level-1)*csf_count
            do row_level = 1, column_level
                row_offset = (row_level-1)*csf_count
                error = dot_product(coefficients(row_offset+1:row_offset+csf_count), &
                    coefficients(column_offset+1:column_offset+csf_count))
                if (row_level == column_level) error = error - 1.0_real64
                error = abs(error)
                if (error > block%gram_max_error) then
                    block%gram_max_error = error
                    block%gram_row = row_level
                    block%gram_column = column_level
                end if
            end do
        end do
        block%gram_available = .true.
    end subroutine measure_gram_error

    ! Return the first nonfinite or oversized value. Finiteness is tested before any comparison.
    integer function first_unusable(values, oversized) result(position)
        real(real64), intent(in) :: values(:)
        logical, intent(out) :: oversized
        integer :: value_index

        position = 0
        oversized = .false.
        do value_index = 1, size(values)
            if (.not. ieee_is_finite(values(value_index))) then
                position = value_index
                return
            end if
            if (abs(values(value_index)) > magnitude_limit) then
                position = value_index
                oversized = .true.
                return
            end if
        end do
    end function first_unusable

    function integer_string(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(16) :: buffer

        write(buffer, "(i0)") value
        text = trim(buffer)
    end function integer_string
end module mixing_snapshot_inspection
