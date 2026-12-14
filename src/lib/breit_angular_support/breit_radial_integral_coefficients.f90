! Weights for the radial terms in a two-electron Breit angular kernel.
module breit_radial_integral_coefficients
    use, intrinsic :: iso_fortran_env, only: error_unit
    use input_error_handling, only: abort_input
    implicit none (type, external)

    private
    public :: calculate_breit_radial_integral_coefficients, set_breit_abort_handler
    procedure(abort_input), pointer :: breit_abort_handler => null()

contains

    subroutine set_breit_abort_handler(handler)
        procedure(abort_input) :: handler
        breit_abort_handler => handler
    end subroutine set_breit_abort_handler

    ! Orbitals enter in bra, bra, ket, ket order, with signed 2*kappa in the same order.
    ! The caller selects the radial order nu and tensor rank K. For the general and
    ! double-coincidence exchange cases it supplies nu in {K-1, K, K+1}.
    ! The twelve output slots are cleared on entry. The case and radial order determine
    ! which slots acquire weights. Callers attach the radial-integral type and orbital labels.
    subroutine calculate_breit_radial_integral_coefficients(radial_integral_coefficients, orbital_indices, &
        twice_orbital_kappa, radial_integral_order, tensor_rank, radial_integral_case, direct_exchange_code)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use reduced_angular_matrix_element, only: reduced_angular_element
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: radial_integral_order
        integer, intent(in) :: tensor_rank
        integer, intent(in) :: radial_integral_case
        integer, intent(in) :: direct_exchange_code
        integer, intent(in) :: orbital_indices(4)
        integer, intent(in) :: twice_orbital_kappa(4)
        real(real64), intent(inout) :: radial_integral_coefficients(12)

        ! Local declarations
        integer :: orbital_a, orbital_b, orbital_c, orbital_d, kappa_a, kappa_b, kappa_c, kappa_d, kappa_swap, orbital_swap, &
            & phase_exponent, two_rank_plus_one
        real(real64) :: tensor_rank_product, reduced_angular_product, first_kappa_difference, second_kappa_difference, &
            real_tensor_rank, real_next_tensor_rank, leading_prefactor, mixed_prefactor, exchange_kappa_difference
        real(real64) :: first_kappa_difference_minus_rank
        real(real64) :: first_kappa_difference_plus_rank
        real(real64) :: second_kappa_difference_minus_rank
        real(real64) :: second_kappa_difference_plus_rank
        real(real64) :: first_kappa_difference_minus_next_rank
        real(real64) :: first_kappa_difference_plus_next_rank
        real(real64) :: second_kappa_difference_minus_next_rank
        real(real64) :: second_kappa_difference_plus_next_rank
        real(real64) :: exchange_kappa_difference_plus_rank
        real(real64) :: exchange_kappa_difference_minus_rank
        real(real64) :: exchange_kappa_difference_plus_next_rank
        real(real64) :: exchange_kappa_difference_minus_next_rank
        radial_integral_coefficients = 0.0_real64
        orbital_a = orbital_indices(1)
        orbital_b = orbital_indices(2)
        orbital_c = orbital_indices(3)
        orbital_d = orbital_indices(4)
        kappa_a = twice_orbital_kappa(1)/2
        kappa_b = twice_orbital_kappa(2)/2
        kappa_c = twice_orbital_kappa(3)/2
        kappa_d = twice_orbital_kappa(4)/2
        ! Exchange (code 2) swaps the ket orbitals before forming the two radial pairs.
        if (direct_exchange_code == 2) then
            kappa_swap = kappa_d
            orbital_swap = orbital_d
            kappa_d = kappa_c
            orbital_d = orbital_c
            kappa_c = kappa_swap
            orbital_c = orbital_swap
        end if
        select case (radial_integral_case)
        case default
            call stop_invalid_orbital_combination
        ! General pairing. Equal weights occupy slots 1:4 when nu = K.
        case (1)
            if (radial_integral_order - tensor_rank >= 0) then
                if (radial_integral_order - tensor_rank <= 0) then
                    radial_integral_coefficients(1) = -(kappa_a + kappa_c)*(kappa_d + kappa_b)
                    if (tensor_rank == 0) call stop_invalid_orbital_combination("Invalid tensor_rank = 0")
                    tensor_rank_product = tensor_rank*(tensor_rank + 1)
                    reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank, &
                        & kappa_c)*reduced_angular_element(kappa_b,tensor_rank,kappa_d)
                    if (mod(tensor_rank,2) /= 0) reduced_angular_product = -reduced_angular_product
                    radial_integral_coefficients(1) = radial_integral_coefficients(1)*reduced_angular_product/tensor_rank_product
                    radial_integral_coefficients(2:4) = radial_integral_coefficients(1)
                    return
                end if
                ! nu = K+1 uses the four products of kappa differences shifted by K+1.
                first_kappa_difference = kappa_c - kappa_a
                second_kappa_difference = kappa_d - kappa_b
                real_tensor_rank = tensor_rank
                real_next_tensor_rank = tensor_rank + 1
                first_kappa_difference_minus_next_rank = first_kappa_difference - real_next_tensor_rank
                first_kappa_difference_plus_next_rank = first_kappa_difference + real_next_tensor_rank
                second_kappa_difference_minus_next_rank = second_kappa_difference - real_next_tensor_rank
                second_kappa_difference_plus_next_rank = second_kappa_difference + real_next_tensor_rank
                two_rank_plus_one = tensor_rank + tensor_rank + 1
                reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_c)*reduced_angular_element(kappa_b, &
                    & tensor_rank,kappa_d)
                if (mod(tensor_rank,2) /= 0) reduced_angular_product = -reduced_angular_product
                leading_prefactor = reduced_angular_product*real_tensor_rank/real_next_tensor_rank/real(two_rank_plus_one* &
                    (two_rank_plus_one + 2), kind=real64)
                radial_integral_coefficients(1) = leading_prefactor*first_kappa_difference_minus_next_rank* &
                    & second_kappa_difference_minus_next_rank
                radial_integral_coefficients(2) = leading_prefactor*first_kappa_difference_plus_next_rank* &
                    & second_kappa_difference_plus_next_rank
                radial_integral_coefficients(3) = leading_prefactor*first_kappa_difference_minus_next_rank* &
                    & second_kappa_difference_plus_next_rank
                radial_integral_coefficients(4) = leading_prefactor*first_kappa_difference_plus_next_rank* &
                    & second_kappa_difference_minus_next_rank
                return
            end if
            ! nu = K-1 also fills slots 5:12 with mixed K and K+1 factors.
            first_kappa_difference = kappa_c - kappa_a
            second_kappa_difference = kappa_d - kappa_b
            real_tensor_rank = tensor_rank
            real_next_tensor_rank = tensor_rank + 1
            first_kappa_difference_minus_rank = first_kappa_difference - real_tensor_rank
            first_kappa_difference_plus_rank = first_kappa_difference + real_tensor_rank
            second_kappa_difference_minus_rank = second_kappa_difference - real_tensor_rank
            second_kappa_difference_plus_rank = second_kappa_difference + real_tensor_rank
            first_kappa_difference_minus_next_rank = first_kappa_difference - real_next_tensor_rank
            first_kappa_difference_plus_next_rank = first_kappa_difference + real_next_tensor_rank
            second_kappa_difference_minus_next_rank = second_kappa_difference - real_next_tensor_rank
            second_kappa_difference_plus_next_rank = second_kappa_difference + real_next_tensor_rank
            two_rank_plus_one = tensor_rank + tensor_rank + 1
            reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_c)*reduced_angular_element(kappa_b, &
                & tensor_rank,kappa_d)
            if (mod(tensor_rank,2) /= 0) reduced_angular_product = -reduced_angular_product
            leading_prefactor = reduced_angular_product*real_next_tensor_rank/real_tensor_rank/real(two_rank_plus_one* &
                (two_rank_plus_one - 2), kind=real64)
            radial_integral_coefficients(1) = leading_prefactor*first_kappa_difference_plus_rank*second_kappa_difference_plus_rank
            radial_integral_coefficients(2) = leading_prefactor*first_kappa_difference_minus_rank*second_kappa_difference_minus_rank
            radial_integral_coefficients(3) = leading_prefactor*first_kappa_difference_plus_rank*second_kappa_difference_minus_rank
            radial_integral_coefficients(4) = leading_prefactor*first_kappa_difference_minus_rank*second_kappa_difference_plus_rank
            mixed_prefactor = reduced_angular_product/real(two_rank_plus_one*two_rank_plus_one, kind=real64)
            radial_integral_coefficients(5) = mixed_prefactor*first_kappa_difference_plus_rank* &
                & second_kappa_difference_minus_next_rank
            radial_integral_coefficients(6) = mixed_prefactor*second_kappa_difference_plus_rank* &
                & first_kappa_difference_minus_next_rank
            radial_integral_coefficients(7) = mixed_prefactor*first_kappa_difference_minus_rank* &
                & second_kappa_difference_plus_next_rank
            radial_integral_coefficients(8) = mixed_prefactor*second_kappa_difference_minus_rank* &
                & first_kappa_difference_plus_next_rank
            radial_integral_coefficients(9) = mixed_prefactor*first_kappa_difference_plus_rank* &
                & second_kappa_difference_plus_next_rank
            radial_integral_coefficients(10) = mixed_prefactor*second_kappa_difference_minus_rank* &
                & first_kappa_difference_minus_next_rank
            radial_integral_coefficients(11) = mixed_prefactor*first_kappa_difference_minus_rank* &
                & second_kappa_difference_minus_next_rank
            radial_integral_coefficients(12) = mixed_prefactor*second_kappa_difference_plus_rank* &
                & first_kappa_difference_plus_next_rank
            return
        ! One coincident radial pair. The caller supplies nu = K and only odd K can contribute.
        case (2)
            if (orbital_a/=orbital_c .or. orbital_b==orbital_d) then
                if (orbital_a==orbital_c .or. orbital_b/=orbital_d) call stop_invalid_orbital_combination
                ! Move the coincident pair into the first position for the single weight.
                orbital_swap = orbital_b
                orbital_b = orbital_a
                orbital_a = orbital_swap
                orbital_swap = orbital_d
                orbital_d = orbital_c
                orbital_c = orbital_swap
                kappa_swap = kappa_b
                kappa_b = kappa_a
                kappa_a = kappa_swap
                kappa_swap = kappa_d
                kappa_d = kappa_c
                kappa_c = kappa_swap
            end if
            if (mod(tensor_rank,2) /= 1) return
            tensor_rank_product = tensor_rank*(tensor_rank + 1)
            reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_c)*reduced_angular_element(kappa_b, &
                & tensor_rank,kappa_d)/tensor_rank_product
            radial_integral_coefficients(1) = reduced_angular_product*real(4*kappa_a*(kappa_b + kappa_d), kind=real64)
            return
        ! Two coincident direct pairs. One magnetic F weight is possible at odd K.
        case (3)
            if (orbital_a/=orbital_c .or. orbital_b/=orbital_d) call stop_invalid_orbital_combination
            if (mod(tensor_rank,2) /= 1) return
            tensor_rank_product = tensor_rank*(tensor_rank + 1)
            reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_a)*reduced_angular_element(kappa_b, &
                & tensor_rank,kappa_b)/tensor_rank_product
            radial_integral_coefficients(1) = reduced_angular_product*real(16*kappa_a*kappa_b, kind=real64)
            return
        ! Two coincident pairs in the exchange case. Slots 1:3 are magnetic G weights.
        case (4)
            if (orbital_a/=orbital_d .or. orbital_b/=orbital_c) call stop_invalid_orbital_combination
            if (radial_integral_order - tensor_rank >= 0) then
                if (radial_integral_order - tensor_rank <= 0) then
                    radial_integral_coefficients(1) = real(kappa_a + kappa_b, kind=real64)*reduced_angular_element(kappa_a, &
                        tensor_rank,kappa_b)
                    phase_exponent = abs(kappa_a) - abs(kappa_b) + tensor_rank + 1
                    radial_integral_coefficients(1) = radial_integral_coefficients(1)*radial_integral_coefficients(1) &
                        /real(tensor_rank*(tensor_rank + 1), kind=real64)
                    if (mod(phase_exponent,2) /= 0) radial_integral_coefficients(1) = -radial_integral_coefficients(1)
                    radial_integral_coefficients(3) = radial_integral_coefficients(1)
                    radial_integral_coefficients(2) = radial_integral_coefficients(1) + radial_integral_coefficients(1)
                    return
                end if
                ! nu = K+1 fills only the G weights.
                exchange_kappa_difference = kappa_b - kappa_a
                real_next_tensor_rank = tensor_rank + 1
                real_tensor_rank = tensor_rank
                exchange_kappa_difference_plus_next_rank = exchange_kappa_difference + real_next_tensor_rank
                exchange_kappa_difference_minus_next_rank = exchange_kappa_difference - real_next_tensor_rank
                two_rank_plus_one = tensor_rank + tensor_rank + 1
                reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_b)**2
                if (kappa_a*kappa_b < 0) reduced_angular_product = -reduced_angular_product
                leading_prefactor = reduced_angular_product*real_tensor_rank/real_next_tensor_rank/real(two_rank_plus_one* &
                    (two_rank_plus_one + 2), kind=real64)
                radial_integral_coefficients(1) = -leading_prefactor*exchange_kappa_difference_plus_next_rank* &
                    & exchange_kappa_difference_plus_next_rank
                radial_integral_coefficients(2) = -2.0_real64*leading_prefactor*exchange_kappa_difference_plus_next_rank* &
                    & exchange_kappa_difference_minus_next_rank
                radial_integral_coefficients(3) = -leading_prefactor*exchange_kappa_difference_minus_next_rank* &
                    & exchange_kappa_difference_minus_next_rank
                return
            end if
            ! nu = K-1 also fills the four H weights in slots 4:7.
            exchange_kappa_difference = kappa_b - kappa_a
            real_tensor_rank = tensor_rank
            real_next_tensor_rank = tensor_rank + 1
            exchange_kappa_difference_plus_rank = exchange_kappa_difference + real_tensor_rank
            exchange_kappa_difference_minus_rank = exchange_kappa_difference - real_tensor_rank
            exchange_kappa_difference_plus_next_rank = exchange_kappa_difference + real_next_tensor_rank
            exchange_kappa_difference_minus_next_rank = exchange_kappa_difference - real_next_tensor_rank
            two_rank_plus_one = tensor_rank + tensor_rank + 1
            reduced_angular_product = reduced_angular_element(kappa_a,tensor_rank,kappa_b)**2
            if (kappa_a*kappa_b < 0) reduced_angular_product = -reduced_angular_product
            leading_prefactor = reduced_angular_product*real_next_tensor_rank/real_tensor_rank/real(two_rank_plus_one* &
                (two_rank_plus_one - 2), kind=real64)
            radial_integral_coefficients(1) = -leading_prefactor*exchange_kappa_difference_minus_rank* &
                & exchange_kappa_difference_minus_rank
            radial_integral_coefficients(2) = -2.0_real64*leading_prefactor*exchange_kappa_difference_plus_rank* &
                & exchange_kappa_difference_minus_rank
            radial_integral_coefficients(3) = -leading_prefactor*exchange_kappa_difference_plus_rank* &
                & exchange_kappa_difference_plus_rank
            mixed_prefactor = reduced_angular_product/real(two_rank_plus_one*two_rank_plus_one, kind=real64)
            mixed_prefactor = mixed_prefactor + mixed_prefactor
            radial_integral_coefficients(4) = -mixed_prefactor*exchange_kappa_difference_plus_rank* &
                & exchange_kappa_difference_minus_next_rank
            radial_integral_coefficients(5) = -mixed_prefactor*exchange_kappa_difference_minus_rank* &
                & exchange_kappa_difference_plus_next_rank
            radial_integral_coefficients(6) = -mixed_prefactor*exchange_kappa_difference_plus_rank* &
                & exchange_kappa_difference_plus_next_rank
            radial_integral_coefficients(7) = -mixed_prefactor*exchange_kappa_difference_minus_rank* &
                & exchange_kappa_difference_minus_next_rank
            return
        end select
    contains

        ! Report the original arguments before calling the optional abort hook.
        subroutine stop_invalid_orbital_combination(reason)
            character(*), optional, intent(in) :: reason

            if (present(reason)) then
                write(error_unit,"(a)") "Breit integrals: "//reason
            else
                write(error_unit,"(a)") "Breit integrals: invalid orbital combination"
            end if
            write(error_unit,"(a,i0,a,4(1x,i0),a,i0,a,i0,a,i0)") "Case ", radial_integral_case, &
                ", orbitals", orbital_indices, ", radial order ", radial_integral_order, &
                ", tensor rank ", tensor_rank, ", direct/exchange code ", direct_exchange_code
            flush(error_unit)
            if (associated(breit_abort_handler)) call breit_abort_handler()
            error stop 1
        end subroutine stop_invalid_orbital_combination
    end subroutine calculate_breit_radial_integral_coefficients

end module breit_radial_integral_coefficients
