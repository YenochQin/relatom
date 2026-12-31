! Resolve the three selected EOL weights from header metadata alone.
module descriptor_weights
    use iso_fortran_env, only: real64
    implicit none (type, external)
contains
    subroutine resolve_weights(weights)
        use atomic_calculation_state, only: selected_level_count
        use level_symmetry_metadata, only: packed_block_symmetries
        use csf_coupling_data, only: csf_angular_codes
        use scf_iteration_state, only: requested_level_weights
        use eol_level_blocks, only: level_block_indices
        use eol_weights, only: normalized_eol_weights
        use read_eol_level_weights_interface, only: read_eol_level_weights
        real(real64), intent(out) :: weights(:)

        selected_level_count = size(weights)
        allocate(requested_level_weights(selected_level_count),level_block_indices(selected_level_count))
        packed_block_symmetries(:2) = [1,-3]
        level_block_indices = [1,1,2]
        call read_eol_level_weights(selected_level_count,requested_level_weights)
        call normalized_eol_weights(weights)
        if (allocated(csf_angular_codes)) error stop "Unexpected coupling allocation"
        deallocate(requested_level_weights,level_block_indices)
    end subroutine
end module
