! A packed orbital pair and order identify a slot only within one physical context.
module breit_bessel_cache_keys
    use, intrinsic :: iso_fortran_env, only: int64
    use breit_bessel_workspace, only: breit_photon_wave_numbers
    use radial_grid_factors, only: grid_generation
    use radial_grid_state, only: radial_point_count
    use relativistic_parameters, only: light_speed_generation
    use orbital_csf_basis, only: orbital_energy_parameters
    use atomic_calculation_state, only: working_tolerance
    use breit_frequency_scale, only: transverse_photon_frequency_scale
    implicit none (type, external)
    private
    public :: kernel_context, kernel_matches, publish_kernel, clear_kernel_keys

    integer, protected, public :: breit_bessel_kernel_keys(2,2) = 0
    integer(int64) :: context(7,2,2), wave_bits(2,2)
    integer(int64), parameter, public :: wave_tag_bytes = storage_size(0_int64,kind=int64)/8*4
contains
    subroutine clear_kernel_keys()
        breit_bessel_kernel_keys = 0
    end subroutine

    ! Compare once per candidate slot, never inside a radial loop.
    pure function kernel_context(a,b) result(bits)
        integer, intent(in) :: a,b
        integer(int64) :: bits(7)

        bits = [grid_generation, light_speed_generation, int(radial_point_count,int64), &
            transfer(working_tolerance,0_int64), transfer(transverse_photon_frequency_scale,0_int64), &
            transfer(orbital_energy_parameters(min(a,b)),0_int64), transfer(orbital_energy_parameters(max(a,b)),0_int64)]
    end function

    pure logical function kernel_matches(rank_slot,frequency_slot,key,a,b) result(hit)
        integer, intent(in) :: rank_slot,frequency_slot,key,a,b

        hit = key /= 0 .and. breit_bessel_kernel_keys(rank_slot,frequency_slot) == key
        ! Both rank positions share a frequency. A sibling write can make an old key stale.
        if (hit) hit = wave_bits(rank_slot,frequency_slot) == transfer(breit_photon_wave_numbers(frequency_slot),0_int64)
        if (hit) hit = all(context(:,rank_slot,frequency_slot) == kernel_context(a,b))
    end function

    subroutine publish_kernel(rank_slot,frequency_slot,key,a,b)
        integer, intent(in) :: rank_slot,frequency_slot,key,a,b

        wave_bits(rank_slot,frequency_slot) = transfer(breit_photon_wave_numbers(frequency_slot),0_int64)
        context(:,rank_slot,frequency_slot) = kernel_context(a,b)
        breit_bessel_kernel_keys(rank_slot,frequency_slot) = key
    end subroutine
end module breit_bessel_cache_keys
