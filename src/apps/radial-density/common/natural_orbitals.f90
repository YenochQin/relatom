! Diagonalize one-body density blocks and rotate the radial orbitals to their natural basis.
module natural_orbitals
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use blas_lapack_interfaces, only: dsyev
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_density, transform_radial_block

contains
    recursive subroutine diagonalize_density(density_block, orbital_ordering, natural_occupations, natural_orbital_rotation, &
        diagonalization_error)
        ! Arguments
        real(real64), intent(in) :: density_block(:,:)
        integer, intent(in) :: orbital_ordering
        real(real64), intent(out) :: natural_occupations(:), natural_orbital_rotation(:,:)
        character(*), intent(out) :: diagonalization_error

        ! Local declarations
        real(real64), allocatable :: ascending_occupations(:), density_eigenvectors(:,:), diagonalization_workspace(:)
        real(real64) :: workspace_size_query(1)
        integer, allocatable :: ordered_eigenvector_indices(:)
        logical, allocatable :: eigenvector_assigned(:)
        integer :: block_orbital_count, lapack_status, eigenvector_index, next_unused_eigenvector, orbital_slot
        integer :: diagonalization_workspace_size

        diagonalization_error = ""
        block_orbital_count = size(density_block,1)
        if (block_orbital_count < 1 .or. size(density_block,2) /= block_orbital_count .or. &
            size(natural_occupations) /= block_orbital_count .or. &
            any(shape(natural_orbital_rotation) /= [block_orbital_count, block_orbital_count])) then
            diagonalization_error = "Invalid density block dimensions"
            return
        end if
        if (.not.all(ieee_is_finite(density_block))) then
            diagonalization_error = "Non-finite density matrix"
            return
        end if
        if (maxval(abs(density_block-transpose(density_block))) > 32*epsilon(1.0_real64)*max(1.0_real64, &
            maxval(abs(density_block)))) then
            diagonalization_error = "Density matrix is not symmetric"
            return
        end if
        allocate(ascending_occupations(block_orbital_count), density_eigenvectors(block_orbital_count, block_orbital_count), &
            ordered_eigenvector_indices(block_orbital_count), eigenvector_assigned(block_orbital_count))
        density_eigenvectors = density_block
        call dsyev("V", "U", block_orbital_count, density_eigenvectors, block_orbital_count, &
            ascending_occupations, workspace_size_query, -1, lapack_status)
        if (lapack_status /= 0) then
            diagonalization_error = "DSYEV workspace query failed"
            return
        end if
        if (.not.ieee_is_finite(workspace_size_query(1))) then
            diagonalization_error = "DSYEV returned a non-finite workspace size"
            return
        end if
        if (workspace_size_query(1) < 1.0_real64 .or. workspace_size_query(1) > real(huge(0),real64)) then
            diagonalization_error = "DSYEV workspace size exceeds the supported range"
            return
        end if
        diagonalization_workspace_size = ceiling(workspace_size_query(1))
        allocate(diagonalization_workspace(diagonalization_workspace_size))
        call dsyev("V", "U", block_orbital_count, density_eigenvectors, block_orbital_count, &
            ascending_occupations, diagonalization_workspace, diagonalization_workspace_size, lapack_status)
        if (lapack_status /= 0) then
            diagonalization_error = "DSYEV failed to diagonalize density matrix"
            return
        end if
        ordered_eigenvector_indices = 0
        eigenvector_assigned = .false.
        select case(orbital_ordering)
        case(1)
            do eigenvector_index = 1,block_orbital_count
                orbital_slot = maxloc(abs(density_eigenvectors(:,eigenvector_index)), dim=1)
                if (ordered_eigenvector_indices(orbital_slot) /= 0) then
                    diagonalization_error = "Two eigenvectors have the same dominant component. Set order=2 in [radial-density]"
                    return
                end if
                ordered_eigenvector_indices(orbital_slot) = eigenvector_index
            end do
        case(2)
            ! Keep pure eigenvectors in their dominant orbital slots.
            ! Fill the remaining slots in descending order of occupation.
            do eigenvector_index = 1,block_orbital_count
                orbital_slot = maxloc(abs(density_eigenvectors(:,eigenvector_index)), dim=1)
                if (abs(density_eigenvectors(orbital_slot,eigenvector_index)) < 1.0_real64-1.0e-12_real64) cycle
                ordered_eigenvector_indices(orbital_slot) = eigenvector_index
                eigenvector_assigned(eigenvector_index) = .true.
            end do
            next_unused_eigenvector = block_orbital_count
            do orbital_slot = 1,block_orbital_count
                if (ordered_eigenvector_indices(orbital_slot) /= 0) cycle
                do while (eigenvector_assigned(next_unused_eigenvector))
                    next_unused_eigenvector = next_unused_eigenvector-1
                end do
                ordered_eigenvector_indices(orbital_slot) = next_unused_eigenvector
                eigenvector_assigned(next_unused_eigenvector) = .true.
            end do
        case default
            diagonalization_error = "Orbital ordering must be 1 or 2"
            return
        end select
        do orbital_slot = 1,block_orbital_count
            natural_occupations(orbital_slot) = ascending_occupations(ordered_eigenvector_indices(orbital_slot))
            natural_orbital_rotation(:,orbital_slot) = density_eigenvectors(:,ordered_eigenvector_indices(orbital_slot))
        end do
    end subroutine diagonalize_density

    recursive subroutine transform_radial_block(natural_orbital_rotation, large_components, small_components, &
            large_component_origin_coefficients)
        ! Arguments
        real(real64), intent(inout) :: natural_orbital_rotation(:,:), large_components(:,:), small_components(:,:)
        real(real64), intent(inout) :: large_component_origin_coefficients(:)

        ! Local declarations
        integer :: orbital_index

        large_components = matmul(large_components, natural_orbital_rotation)
        small_components = matmul(small_components, natural_orbital_rotation)
        large_component_origin_coefficients = matmul(large_component_origin_coefficients, natural_orbital_rotation)
        ! Use the transformed origin coefficients to fix the signs of the natural orbitals.
        do orbital_index = 1,size(large_component_origin_coefficients)
            if (large_component_origin_coefficients(orbital_index) >= 0.0_real64) cycle
            large_components(:,orbital_index) = -large_components(:,orbital_index)
            small_components(:,orbital_index) = -small_components(:,orbital_index)
            large_component_origin_coefficients(orbital_index) = -large_component_origin_coefficients(orbital_index)
            natural_orbital_rotation(:,orbital_index) = -natural_orbital_rotation(:,orbital_index)
        end do
    end subroutine transform_radial_block
end module natural_orbitals
