! Accumulate Breit contributions from closed subshells in the Hamiltonian.
module accumulate_closed_shell_breit_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: accumulate_closed_shell_breit
contains

    ! Accumulate same-orbital direct and exchange terms from closed subshells with the shared Breit weights.
    subroutine accumulate_closed_shell_breit(bra_csf_index, ket_csf_index, bra_list_position, bra_list_code, ket_core_list_position)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use breit_core_occupations, only: breit_core_orbital_occupations
        use numeric_constants, only: two, zero
        use debug_output_settings, only: closed_shell_breit_debug_flag
        use csf_pair_angular_state, only: peel_orbital_indices, core_orbital_indices, bra_occupations, ket_occupations
        use orbital_csf_basis, only: orbital_kappa
        use breit_radial_rank_ranges, only: breit_rank_bounds
        use relativistic_three_j, only: relativistic_three_j_value
        use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
        use angular_momentum_triangle, only: satisfies_angular_triangle
        use breit_radial_integral_coefficients, only: calculate_breit_radial_integral_coefficients
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_csf_index
        integer, intent(in) :: ket_csf_index
        integer, intent(in) :: bra_list_position
        integer, intent(in) :: bra_list_code
        integer, intent(in) :: ket_core_list_position

        ! Local constants
        integer, parameter :: max_radial_order_count = 20

        ! Local declarations
        integer :: orbital_indices(4), twice_orbital_kappa(4), two_j_plus_one(4)
        integer :: bra_orbital_index, ket_orbital_index, integral_type_sign, bra_orbital_occupation, ket_orbital_occupation, &
            orbital_slot, first_direct_nu, &
            & direct_nu_count, first_exchange_nu, exchange_nu_count, direct_integral_type, exchange_integral_type, &
            radial_order_index, radial_integral_order, tensor_rank, orbital_kappa_value, signed_integral_type, coefficient_slot, &
                phase_exponent, next_phase_exponent, two_rank_plus_one, next_radial_order
        real(real64) :: exchange_coefficients(7, 20)
        real(real64) :: radial_integral_coefficients(12)
        real(real64) :: occupation_product, three_j_value, degeneracy_squared, order_times_next_order, direct_weight, &
            & exchange_prefactor, signed_exchange_prefactor
        if (bra_list_code == 2) then
            bra_orbital_index = core_orbital_indices(bra_list_position)
        else
            bra_orbital_index = peel_orbital_indices(bra_list_position)
        end if
        ket_orbital_index = core_orbital_indices(ket_core_list_position)
        integral_type_sign = 1
        if (bra_csf_index == ket_csf_index) then
            if (breit_core_orbital_occupations(bra_orbital_index)/=0 .and. &
                breit_core_orbital_occupations(ket_orbital_index)/=0) then
                if (bra_csf_index > 1) return
                integral_type_sign = -1
            end if
        end if
        orbital_indices(1) = bra_orbital_index
        orbital_indices(2) = ket_orbital_index
        orbital_indices(3) = bra_orbital_index
        orbital_indices(4) = ket_orbital_index
        bra_orbital_occupation = bra_occupations(bra_orbital_index)
        ket_orbital_occupation = ket_occupations(ket_orbital_index)
        do orbital_slot = 1, 4
            twice_orbital_kappa(orbital_slot) = 2*orbital_kappa(orbital_indices(orbital_slot))
            two_j_plus_one(orbital_slot) = iabs(twice_orbital_kappa(orbital_slot))
        end do
        occupation_product = bra_orbital_occupation*ket_orbital_occupation
        if (closed_shell_breit_debug_flag /= 0) then
            call ensure_debug_output()
            write (angular_debug_unit, '("accumulate_closed_shell_breit: orbitals ",2i3)') bra_orbital_index, ket_orbital_index
        end if
        ! Find the largest orbital 2j for the tensor bounds.
        call breit_rank_bounds (orbital_indices, twice_orbital_kappa, two_j_plus_one, first_direct_nu, direct_nu_count, &
            & first_exchange_nu, &
            & exchange_nu_count, direct_integral_type, exchange_integral_type)
        if (closed_shell_breit_debug_flag /= 0) then
            call ensure_debug_output()
            write (angular_debug_unit, '(2x,A,I0)') "first_direct_nu = ", first_direct_nu, "direct_nu_count = ", direct_nu_count, &
                "first_exchange_nu = ", first_exchange_nu, "exchange_nu_count = ", exchange_nu_count, &
                "direct_integral_type = ", direct_integral_type, "exchange_integral_type = ", exchange_integral_type
        end if
        if (bra_orbital_index == ket_orbital_index) then
            ! Direct term with all four orbital indices equal.
            do radial_order_index = 1, direct_nu_count
                radial_integral_order = first_direct_nu + 2*(radial_order_index - 1)
                tensor_rank = radial_integral_order
                if (mod(tensor_rank,2) /= 1) return
                orbital_kappa_value = twice_orbital_kappa(1)/2
                three_j_value = relativistic_three_j_value(orbital_kappa_value,radial_integral_order,orbital_kappa_value)
                degeneracy_squared = two_j_plus_one(1)*two_j_plus_one(1)
                order_times_next_order = radial_integral_order*(radial_integral_order + 1)
                direct_weight = occupation_product*two*degeneracy_squared*three_j_value*three_j_value/order_times_next_order
                if (closed_shell_breit_debug_flag /= 0) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2x,A,I0,2(A,ES16.8E3))') "Direct contribution: radial_integral_order = ", &
                        radial_integral_order, ", three_j_value = ", three_j_value, ", direct_weight = ", direct_weight
                end if
                signed_integral_type = integral_type_sign*4
                call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, radial_integral_order, &
                    & bra_orbital_index, bra_orbital_index, &
                    & bra_orbital_index, bra_orbital_index, signed_integral_type, direct_weight)
            end do
            return
        end if
        ! Calculate exchange interactions
        if (exchange_integral_type < 0) return
        if (exchange_nu_count > max_radial_order_count) then
            write (error_unit, '("accumulate_closed_shell_breit: Exchange radial order exceeds capacity.")')
            stop
        end if
        exchange_coefficients(:,:exchange_nu_count) = zero
        exchange_prefactor = -occupation_product/real(two_j_plus_one(1)*two_j_plus_one(2), kind=real64)
        ! Negative sign arises from Pauli phase factor
        do radial_order_index = 1, exchange_nu_count
            radial_integral_order = first_exchange_nu + 2*(radial_order_index - 1)
            tensor_rank = radial_integral_order
            phase_exponent = (two_j_plus_one(1)-two_j_plus_one(2))/2 + tensor_rank
            next_phase_exponent = phase_exponent + 1
            if (radial_integral_order /= 0) then
                two_rank_plus_one = tensor_rank + tensor_rank + 1
                if (satisfies_angular_triangle(two_j_plus_one(1),two_j_plus_one(2),two_rank_plus_one) /= 0) then
                    signed_exchange_prefactor = exchange_prefactor
                    if (mod(phase_exponent,2) /= 0) signed_exchange_prefactor = -signed_exchange_prefactor
                    call calculate_breit_radial_integral_coefficients(radial_integral_coefficients, orbital_indices, &
                        twice_orbital_kappa, radial_integral_order, tensor_rank, exchange_integral_type, 2)
                    if (closed_shell_breit_debug_flag /= 0) then
                        call ensure_debug_output()
                        write (angular_debug_unit, '(2x,A,es16.8e3,/,A,7es16.8e3)') &
                            "signed_exchange_prefactor = ", signed_exchange_prefactor, &
                            "radial_integral_coefficients = ", &
                            (radial_integral_coefficients(coefficient_slot), coefficient_slot=1,3)
                    end if
                    exchange_coefficients(:3,radial_order_index) = exchange_coefficients(:3, &
                        & radial_order_index) + signed_exchange_prefactor* &
                        radial_integral_coefficients(:3)
                end if
                tensor_rank = radial_integral_order - 1
                two_rank_plus_one = tensor_rank + tensor_rank + 1
                if (satisfies_angular_triangle(two_j_plus_one(1),two_j_plus_one(2),two_rank_plus_one) /= 0) then
                    signed_exchange_prefactor = exchange_prefactor
                    if (mod(next_phase_exponent,2) /= 0) signed_exchange_prefactor = -signed_exchange_prefactor
                    call calculate_breit_radial_integral_coefficients(radial_integral_coefficients, orbital_indices, &
                        twice_orbital_kappa, radial_integral_order, tensor_rank, exchange_integral_type, 2)
                    if (closed_shell_breit_debug_flag /= 0) then
                        call ensure_debug_output()
                        write (angular_debug_unit, '(2x,A,es16.8e3,/,A,7es16.8e3)') &
                            "signed_exchange_prefactor = ", signed_exchange_prefactor, &
                            "radial_integral_coefficients = ", &
                            (radial_integral_coefficients(coefficient_slot), coefficient_slot=1,3)
                    end if
                    exchange_coefficients(:3,radial_order_index) = exchange_coefficients(:3, &
                        & radial_order_index) + signed_exchange_prefactor* &
                        radial_integral_coefficients(:3)
                end if
            end if
            if (radial_order_index == exchange_nu_count) exit
            tensor_rank = radial_integral_order + 1
            two_rank_plus_one = tensor_rank + tensor_rank + 1
            signed_exchange_prefactor = exchange_prefactor
            if (mod(next_phase_exponent,2) /= 0) signed_exchange_prefactor = -signed_exchange_prefactor
            call calculate_breit_radial_integral_coefficients(radial_integral_coefficients, orbital_indices, &
                twice_orbital_kappa, radial_integral_order, tensor_rank, exchange_integral_type, 2)
            if (closed_shell_breit_debug_flag /= 0) then
                call ensure_debug_output()
                write (angular_debug_unit, '(2x,A,es16.8e3,/,A,7es16.8e3)') &
                    "signed_exchange_prefactor = ", signed_exchange_prefactor, &
                    "radial_integral_coefficients = ", &
                    (radial_integral_coefficients(coefficient_slot), coefficient_slot=1,7)
            end if
            exchange_coefficients(:,radial_order_index) = exchange_coefficients(:,radial_order_index) + signed_exchange_prefactor* &
                radial_integral_coefficients(:7)
        end do
        do radial_order_index = 1, exchange_nu_count
            radial_integral_order = first_exchange_nu + 2*(radial_order_index - 1)
            signed_integral_type = integral_type_sign*5
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, radial_integral_order, ket_orbital_index, &
                & bra_orbital_index, &
                & ket_orbital_index, bra_orbital_index, signed_integral_type, exchange_coefficients(1,radial_order_index))
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, radial_integral_order, bra_orbital_index, &
                & ket_orbital_index, &
                & ket_orbital_index, bra_orbital_index, signed_integral_type, exchange_coefficients(2,radial_order_index))
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, radial_integral_order, bra_orbital_index, &
                & ket_orbital_index, &
                & bra_orbital_index, ket_orbital_index, signed_integral_type, exchange_coefficients(3,radial_order_index))
            if (radial_order_index == exchange_nu_count) cycle
            next_radial_order = radial_integral_order + 1
            signed_integral_type = integral_type_sign*6
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, next_radial_order, bra_orbital_index, &
                & ket_orbital_index, &
                & bra_orbital_index, &
                & ket_orbital_index, signed_integral_type, exchange_coefficients(4,radial_order_index))
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, next_radial_order, ket_orbital_index, &
                & bra_orbital_index, &
                & ket_orbital_index, &
                & bra_orbital_index, signed_integral_type, exchange_coefficients(5,radial_order_index))
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, next_radial_order, bra_orbital_index, &
                & ket_orbital_index, &
                & ket_orbital_index, &
                & bra_orbital_index, signed_integral_type, exchange_coefficients(6,radial_order_index))
            call collect_breit_angular_coefficient (bra_csf_index, ket_csf_index, next_radial_order, ket_orbital_index, &
                & bra_orbital_index, &
                & bra_orbital_index, &
                & ket_orbital_index, signed_integral_type, exchange_coefficients(7,radial_order_index))
        end do
        return
        return
    end subroutine accumulate_closed_shell_breit

end module accumulate_closed_shell_breit_interface
