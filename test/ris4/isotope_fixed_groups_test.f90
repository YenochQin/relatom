program isotope_fixed_groups_test
    use iso_fortran_env, only: real64
    use isotope_fixed_groups, only: allocate_groups, group_count, group_elements, groups_on_rank, &
        next_column, select_cached_column, merge_groups, release_groups, level_density_profiles
    use isotope_shift_options, only: leading_sms_by_level, total_sms_by_level, density => contact_density_by_level
    use field_shift_contraction, only: contract_field_pair
    use selected_level_indices, only: active_level_count
    use orbital_csf_basis, only: csf_count
    use eigenstate_expansions, only: csf_mixing_coefficients
    use debug_output_settings, only: matrix_element_screening_cutoff
    implicit none (type,external)

    integer, parameter :: layouts(*) = [1,2,3,5,7,48,96,383,384,385,511]
    integer :: i, status, column
    real(real64), parameter :: large = 2.0_real64**54
    real(real64), parameter :: terms(*) = [large,1.0_real64,-large,1.0_real64]

    if (group_count /= 384) error stop "unexpected isotope sum baseline"
    if (group_elements(huge(0),1) /= 0) error stop "unrepresentable gather count"
    do i=1,size(layouts)
        call verify_layout(layouts(i))
    end do

    ! Adjacent pairing cancels the first four terms. Include both ends of
    ! the odd tail of three groups at the penultimate tree level.
    call allocate_groups(1,3,0,1,status)
    if (status /= 0) error stop "allocation"
    do column=1,group_count
        if (.not. select_cached_column(column)) error stop "serial ownership"
        if (column <= size(terms)) leading_sms_by_level(1) = terms(column)
        if (column == 257 .or. column == 384) total_sms_by_level(1) = 1.0_real64
    end do
    csf_count = 1
    active_level_count = 1
    allocate(csf_mixing_coefficients(1))
    csf_mixing_coefficients = 1.0_real64
    matrix_element_screening_cutoff = 1.0e-10_real64
    call contract_field_pair(1,1,1.0e-10_real64,0d0,0d0,0d0,0d0,0d0,0d0)
    if (density(1) /= 0) error stop "pair cutoff equality"
    call contract_field_pair(1,1,1.0e-10_real64,0d0,0d0,0d0,0d0,0d0,0d0,[0d0,1d0,2d0])
    call merge_groups()
    if (leading_sms_by_level(1) /= 0 .or. total_sms_by_level(1) /= 2) error stop "group tree"
    if (density(1) /= 1.0e-10_real64 .or. any(level_density_profiles(1,:) /= [0d0,1d0,2d0])) error stop "profile"
    call release_groups()
contains
    subroutine verify_layout(ranks)
        integer, intent(in) :: ranks
        integer, parameter :: n = 2*group_count+17
        integer :: rank, current, expected, visits(n), allocation_status
        logical :: owned

        visits = 0
        do rank = 0,ranks-1
            call allocate_groups(1,0,rank,ranks,allocation_status)
            if (allocation_status /= 0) error stop "allocation"
            current = 0
            do expected = 1,n
                owned = mod(mod(expected-1,384),ranks) == rank
                if (select_cached_column(expected) .neqv. owned) error stop "cache owner"
                if (.not. owned) cycle
                if (.not. next_column(current,n)) error stop "missing column"
                if (current /= expected) error stop "incorrect cycle boundary"
                visits(current) = visits(current)+1
                leading_sms_by_level(1) = leading_sms_by_level(1)+1
                if (leading_sms_by_level(1) /= 1+(current-1)/384) error stop "wrong group slot"
            end do
            if (next_column(current,n)) error stop "extra column"
            if (groups_on_rank(rank,ranks) /= count([(mod(current,ranks)==rank,current=0,383)])) error stop "slot count"
            call release_groups()
        end do
        if (any(visits /= 1)) error stop "column coverage"
    end subroutine
end program isotope_fixed_groups_test
