! Look up a precomputed type-1 Breit integral by packed quartet within its rank interval.
module breit_radial_integral_1_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral_1
contains

    subroutine breit_radial_integral_1 (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_rank,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_count
        use breit_integral_tables, only: breit_key, rank_slice_value, breit_integral_indices_1, breit_integral_values_1
        use breit_rank_offsets, only: valid_breit_order, first_breit_integral_group_offsets
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d, radial_integral_rank
        real(real64), intent(out) :: radial_integral_value

        if (.not.valid_breit_order(1,radial_integral_rank)) error stop "Invalid Breit radial order"
        if (.not. allocated(breit_integral_indices_1)) error stop "Breit table 1 is not initialized"
        radial_integral_value = rank_slice_value(breit_integral_indices_1,breit_integral_values_1, &
            first_breit_integral_group_offsets,radial_integral_rank, &
            int(breit_key(orbital_count,orbital_a,orbital_b,orbital_c,orbital_d,0)))
    end subroutine breit_radial_integral_1
end module breit_radial_integral_1_interface
