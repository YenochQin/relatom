program check_rci_breit_cutoff
    use, intrinsic :: iso_fortran_env, only: real64
    use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
    use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
    use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
    use angular_screening, only: emission_cutoff
    implicit none (type, external)

    real(real64) :: below, above

    if (emission_cutoff /= 1.0e-12_real64) error stop "Unexpected Final Breit threshold"
    call allocate_angular_buffer()
    angular_coefficient_count = 0
    below = nearest(emission_cutoff, -1.0_real64)
    above = nearest(emission_cutoff, 1.0_real64)

    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, below)
    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, -emission_cutoff)
    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, emission_cutoff)
    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, -below)
    if (angular_coefficient_count /= 0) error stop "RCI retained a coefficient at or below the cutoff"

    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, above)
    call collect_breit_angular_coefficient(angular_coefficient_count, 3, 4, 5, 6, 7, 8, -above)
    if (angular_coefficient_count /= 2) error stop "RCI discarded a coefficient above the cutoff"
    if (any(angular_coefficients(:2) /= [above, -above])) error stop "RCI changed a retained coefficient"
    if (any(angular_coefficient_labels(:,1) /= [4, 5, 6, 7, 3, 8])) error stop "RCI changed the integral label"
    call release_angular_buffer()
end program check_rci_breit_cutoff
