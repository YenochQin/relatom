! Synthetic labels and radial vectors only. No atomic calculation.
program test_multiplier_pairs
    use iso_fortran_env, only: real64
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_two_j
    use closed_core_subshells, only: closed_core_subshell_count
    use fixed_orbital_flags, only: is_orbital_fixed
    use scf_iteration_state, only: orbital_occupation_weights, first_multiplier_call
    use scf_orbital_order, only: orbital_update_order
    use atomic_calculation_state, only: speed_of_light_au, working_tolerance
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_multiplier_values, lagrange_orbital_pair_labels
    use scf_multiplier_pairs, only: initialize_multiplier_pairs
    use apply_lagrange_constraints_interface, only: apply_lagrange_constraints
    use radial_grid_state, only: radial_grid
    use radial_wavefunctions, only: current_radial_orbitals, allocate_radial_orbital_set
    use scf_radial_potentials, only: large_exchange_source, small_exchange_source
    implicit none (type, external)
    integer :: i, j, k, flags, occupations, a, b, n, status, rank_count
    integer, parameter :: ranks(*) = [1, 2, 3, 4, 48]
    real(real64) :: threshold
    character(32) :: request

    orbital_count = 4
    closed_core_subshell_count = 3
    orbital_kappa(:4) = [-1,-1,1,-1]
    orbital_two_j(:4) = 1
    working_tolerance = 1.0e-6_real64
    threshold = 0.01_real64*working_tolerance
    call get_command_argument(1,request)
    if (request == "duplicate") then
        orbital_update_order(:4) = [1,2,2,4]
        is_orbital_fixed = .true.
        orbital_occupation_weights = 2
        call initialize_multiplier_pairs(1)
        stop
    end if

    ! All permutations and independent occupation / variation flags.
    do i=1,4
        do j=1,4
            if (j == i) cycle
            do k=1,4
                if (k == i .or. k == j) cycle
                orbital_update_order(:4) = [i,j,k,10-i-j-k]
                do flags=0,15
                    do occupations=0,15
                        do a=1,4
                            is_orbital_fixed(a) = btest(flags,a-1)
                            orbital_occupation_weights(a) = merge(2.0_real64,1.0_real64,btest(occupations,a-1))
                        end do
                        call check_pairs()
                    end do
                end do
            end do
        end do
    end do

    ! Fully occupied frozen/varied core pair remains constrained.
    orbital_update_order(:4) = [2,3,1,4]
    is_orbital_fixed(:4) = [.true.,.false.,.true.,.false.]
    orbital_occupation_weights(:4) = 2.0_real64
    orbital_occupation_weights(4) = 2.0_real64 - 0.5_real64*threshold
    call initialize_multiplier_pairs(1)
    if (lagrange_multiplier_count /= 2) error stop "Incorrect full-pair exclusion"
    if (any(lagrange_orbital_pair_labels /= [2+orbital_index_radix,1+4*orbital_index_radix])) error stop "Pair order"
    orbital_occupation_weights(4) = 2.0_real64 - 2.0_real64*threshold
    call initialize_multiplier_pairs(1)
    if (lagrange_multiplier_count /= 2) error stop "Pair selection changed after initialization"
    call clear()
    call initialize_multiplier_pairs(1)
    if (lagrange_multiplier_count /= 3) error stop "Missing partial occupation pair"
    call clear()

    ! At the threshold, both signs and both directions must survive partitioning.
    orbital_count = 2
    closed_core_subshell_count = 2
    orbital_update_order(:2) = [2,1]
    orbital_occupation_weights(:2) = [1.0_real64,2.0_real64]
    is_orbital_fixed(:2) = .false.
    speed_of_light_au = 2
    radial_grid(:4) = [0.0_real64,1.0_real64,2.0_real64,3.0_real64]
    call allocate_radial_orbital_set(current_radial_orbitals,2,status)
    if (status /= 0) error stop "Orbital allocation"
    current_radial_orbitals%last_grid_index(:) = 3
    current_radial_orbitals%large_components(2:3,:) = 3
    current_radial_orbitals%small_components(2:3,:) = -2
    call initialize_multiplier_pairs(1)
    if (lagrange_multiplier_count /= 1) error stop "Expected one constraint"
    do n=1,size(ranks)
        rank_count = ranks(n)
        do a=1,2
            do b=-1,1,2
                call source_test(b*threshold,.true.)
                call source_test(b*threshold*0.5_real64,.false.)
                call source_test(b*threshold*1.5_real64,.true.)
            end do
        end do
    end do
    call clear()
contains
    subroutine check_pairs()
        logical :: expected(4,4), seen(4,4)
        integer :: left,right,idx,first,second
        expected = .false.
        seen = .false.
        do left=1,3
            do right=left+1,4
                if (orbital_kappa(left)/=orbital_kappa(right)) cycle
                if (is_orbital_fixed(left).neqv.is_orbital_fixed(right)) then
                    expected(left,right) = .true.
                else if (.not.is_orbital_fixed(left)) then
                    expected(left,right) = min(orbital_occupation_weights(left),orbital_occupation_weights(right)) < 2
                end if
            end do
        end do
        call initialize_multiplier_pairs(1)
        if (lagrange_multiplier_count/=count(expected)) error stop "Pair count"
        do idx=1,lagrange_multiplier_count
            first = mod(lagrange_orbital_pair_labels(idx),orbital_index_radix)
            second = lagrange_orbital_pair_labels(idx)/orbital_index_radix
            if (findloc(orbital_update_order(:4),first,dim=1)>=findloc(orbital_update_order(:4),second,dim=1)) &
                error stop "Pair orientation"
            seen(min(first,second),max(first,second)) = .true.
        end do
        if (any(seen.neqv.expected)) error stop "Duplicate or absent pair"
        call clear()
    end subroutine
    subroutine clear()
        if (associated(lagrange_orbital_pair_labels)) deallocate(lagrange_orbital_pair_labels)
        if (associated(lagrange_multiplier_values)) deallocate(lagrange_multiplier_values)
        first_multiplier_call = .true.
    end subroutine
    subroutine source_test(coefficient,active)
        real(real64), intent(in) :: coefficient
        logical, intent(in) :: active
        real(real64) :: expected(4), tol
        lagrange_multiplier_values(1) = coefficient*orbital_occupation_weights(a)*speed_of_light_au
        large_exchange_source = 0
        small_exchange_source = 0
        call apply_lagrange_constraints(a,rank_count)
        expected = 0
        if (active) expected(2:3) = coefficient*radial_grid(2:3)
        tol = 32*epsilon(coefficient)*abs(coefficient)
        if (any(abs(large_exchange_source(:4)*rank_count+2*expected)>tol)) error stop "P source threshold or sign"
        if (any(abs(small_exchange_source(:4)*rank_count+3*expected)>tol)) error stop "Q source threshold or sign"
        ! Flipping the partner with a frozen multiplier must reverse the source.
        large_exchange_source = 0
        small_exchange_source = 0
        call apply_lagrange_constraints(a,rank_count,[3-a,0])
        if (any(abs(large_exchange_source(:4)*rank_count-2*expected)>tol)) error stop "frozen phase P"
        if (any(abs(small_exchange_source(:4)*rank_count-3*expected)>tol)) error stop "frozen phase Q"
    end subroutine
end program
