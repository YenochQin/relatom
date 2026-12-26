module mcdhf_initial_basis
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use eigenstate_expansions, only: csf_mixing_coefficients
    implicit none (type, external)
    private
    public :: reuse_complete_basis, valid_previous_basis
contains
    ! A gapped selection has no previous vector for at least one interior root.
    ! Fall back to the full cold estimate instead of mixing two unrelated bases.
    logical function valid_previous_basis(indices, roots, n, offset) result(valid)
        integer, intent(in) :: indices(:), roots, n, offset
        integer :: level, source, other
        real(real64) :: tolerance
        valid = .false.
        if (.not. allocated(csf_mixing_coefficients) .or. offset < 0 .or. n < 1 .or. roots < 1) return
        if (offset+int(n,int64)*roots > size(csf_mixing_coefficients,kind=int64)) return
        if (size(indices) /= roots) return
        if (any(indices < 1) .or. any(indices > roots)) return
        tolerance = n*epsilon(1.0_real64)
        do level = 1,roots
            if (any(indices(:level-1) == indices(level))) return
            source = offset+(level-1)*n
            associate(vector => csf_mixing_coefficients(source+1:source+n))
                if (.not. all(ieee_is_finite(vector))) return
                if (abs(norm2(vector)-1) > tolerance) return
                do other = offset,source-n,n
                    if (abs(dot_product(vector,csf_mixing_coefficients(other+1:other+n))) > tolerance) return
                end do
            end associate
        end do
        valid = .true.
    end function

    logical function reuse_complete_basis(indices,roots,n,offset,workspace,validated) result(valid)
        integer, intent(in) :: indices(:),roots,n,offset
        real(real64), intent(inout) :: workspace(:)
        logical, optional, intent(in) :: validated
        integer :: level,source,destination
        if (present(validated)) then
            valid = validated
        else
            valid = valid_previous_basis(indices,roots,n,offset)
        end if
        if (.not. valid) return
        do level = 1,roots
            source = offset+(level-1)*n
            destination = (indices(level)-1)*n
            workspace(destination+1:destination+n) = csf_mixing_coefficients(source+1:source+n)
        end do
    end function
end module mcdhf_initial_basis
