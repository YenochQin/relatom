! Compute a one-electron matrix element of a hyperfine operator.
module hyperfine_one_electron_element_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: hyperfine_one_electron_element
contains

    ! Evaluate the angular part of the reduced multipole and Landé-operator matrix elements.
    subroutine hyperfine_one_electron_element(bra_orbital_index, tensor_rank, ket_orbital_index, hyperfine_angular_factor, &
                & magnetic_angular_factor, anomalous_angular_factor)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_kappa
        use relativistic_three_j, only: relativistic_three_j_value
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_orbital_index
        integer, intent(in) :: tensor_rank
        integer, intent(in) :: ket_orbital_index
        real(real64), intent(out) :: hyperfine_angular_factor
        real(real64), intent(out) :: magnetic_angular_factor
        real(real64), intent(out) :: anomalous_angular_factor

        ! Local declarations
        integer      :: bra_kappa, tensor_ket_kappa, bra_orbital_l, tensor_ket_orbital_l
        real(real64) :: angular_phase, phase_times_sqrt_ket_multiplicity
        ! Select the ket kappa for the tensor parity.
        bra_kappa = orbital_kappa(bra_orbital_index)
        if (mod(tensor_rank,2) == 1) then
            tensor_ket_kappa = -orbital_kappa(ket_orbital_index)
        else
            tensor_ket_kappa = orbital_kappa(ket_orbital_index)
        end if
        ! Determine the l quantum numbers
        if (bra_kappa > 0) then
            bra_orbital_l = bra_kappa
        else
            bra_orbital_l = (-bra_kappa) - 1
        end if
        if (tensor_ket_kappa > 0) then
            tensor_ket_orbital_l = tensor_ket_kappa
        else
            tensor_ket_orbital_l = (-tensor_ket_kappa) - 1
        end if
        if (mod(bra_orbital_l + tensor_rank + tensor_ket_orbital_l,2) == 0) then
            ! Parity selection rule satisfied
            !
            ! Determine the phase factor
            if (mod(bra_kappa + 1,2) == 0) then
                angular_phase = 1.0_real64
            else
                angular_phase = -1.0_real64
            end if
            ! Apply the phase and the ket multiplicity factor sqrt(2*j + 1).
            phase_times_sqrt_ket_multiplicity = angular_phase*sqrt(real(2*abs(tensor_ket_kappa), kind=real64))
            if (mod(tensor_rank,2) == 1) then
                ! These are for the magnetic multipole moments and the two operators of the g_j factor
                hyperfine_angular_factor = (bra_kappa + orbital_kappa(ket_orbital_index))*relativistic_three_j_value(bra_kappa, &
                & tensor_rank,tensor_ket_kappa)*phase_times_sqrt_ket_multiplicity
                magnetic_angular_factor = hyperfine_angular_factor
                anomalous_angular_factor = -(bra_kappa + orbital_kappa(ket_orbital_index)-1.0_real64)* &
                & relativistic_three_j_value(bra_kappa,tensor_rank,tensor_ket_kappa)*phase_times_sqrt_ket_multiplicity
            else
                ! These are for the electric multipole moments
                hyperfine_angular_factor = relativistic_three_j_value(bra_kappa,tensor_rank,tensor_ket_kappa)* &
                & phase_times_sqrt_ket_multiplicity
            end if
        else
            hyperfine_angular_factor = 0.0_real64
            magnetic_angular_factor = 0.0_real64
            anomalous_angular_factor = 0.0_real64
        end if
        return
    end subroutine hyperfine_one_electron_element
end module hyperfine_one_electron_element_interface
