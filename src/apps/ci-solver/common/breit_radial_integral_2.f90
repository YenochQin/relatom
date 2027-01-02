! Look up a precomputed type-2 Breit integral by packed quartet within its rank interval.
module breit_radial_integral_2_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral_2
contains

    subroutine breit_radial_integral_2 (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_rank,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_count
        use breit_integral_tables, only: breit_key, rank_slice_value, breit_integral_indices_2, breit_integral_values_2
        use breit_rank_offsets, only: valid_breit_order, second_breit_integral_group_offsets
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d, radial_integral_rank
        real(real64), intent(out) :: radial_integral_value

        if (.not.valid_breit_order(2,radial_integral_rank)) error stop "Invalid Breit radial order"
        if (.not. allocated(breit_integral_indices_2)) error stop "Breit table 2 is not initialized"
        radial_integral_value = rank_slice_value(breit_integral_indices_2,breit_integral_values_2, &
            second_breit_integral_group_offsets,radial_integral_rank, &
            int(breit_key(orbital_count,orbital_a,orbital_b,orbital_c,orbital_d,0)))
    end subroutine breit_radial_integral_2
end module breit_radial_integral_2_interface
