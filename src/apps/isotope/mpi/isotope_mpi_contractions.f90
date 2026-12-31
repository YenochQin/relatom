module isotope_mpi_contractions
    use isotope_matrix_elements, only: isotope_terms
    use isotope_direct_blocks, only: isotope_direct_block_view
    use isotope_direct_rows, only: direct_rows
    use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank
    use ieee_arithmetic, only: ieee_round_type, ieee_get_rounding_mode, ieee_nearest, operator(==)
    use open_isotope_shift_angular_cache_interface, only: reopen_angular_cache, one_body_cache_unit, two_body_cache_unit
    use read_field_shift_factors_mpi_interface, only: read_field_shift_factors_mpi
    use seltzer_factor_input_mpi, only: read_seltzer_field_shift_factors_mpi
    use calculate_field_shift_factors_mpi_interface, only: calculate_field_shift_factors_mpi
    use seltzer_field_shift_mpi, only: calculate_seltzer_field_shift_factors_mpi
    use read_specific_mass_shift_mpi_interface, only: read_specific_mass_shift_mpi
    use calculate_specific_mass_shift_mpi_interface, only: calculate_specific_mass_shift_mpi
    implicit none (type, external)
    private
    public :: prepare_rows, distributed_one_body, distributed_sms

    type, public :: distribution
        type(isotope_direct_block_view) :: blocks
        type(direct_rows) :: rows
    end type
contains
    subroutine prepare_rows(terms,work,mixing_level_ends)
        type(isotope_terms), intent(in) :: terms
        type(distribution), intent(inout) :: work
        integer, intent(in) :: mixing_level_ends(:)
        type(ieee_round_type) :: rounding_mode
        if (.not. terms%one_hit .or. .not. terms%sms_hit) then
            if (mpi_rank == 0) call work%blocks%initialize(mixing_level_ends)
            call mpi_bcast(work%blocks%block_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
            if (work%blocks%block_count > 0) then
                call mpi_bcast(work%blocks%level_ends, work%blocks%block_count, mpi_integer, 0, &
                    mpi_comm_world, mpi_error_code)
                ! Outputs start at +0. With round-to-nearest, adding a
                ! structural zero of either sign preserves each partial sum.
                call ieee_get_rounding_mode(rounding_mode)
                work%blocks%limit_levels = rounding_mode == ieee_nearest
            end if
            call work%rows%initialize(.not. terms%one_hit, .not. terms%sms_hit)
        end if

    end subroutine prepare_rows

    subroutine distributed_one_body(terms,work)
        type(isotope_terms), intent(in) :: terms
        type(distribution), intent(inout) :: work
        if (terms%one_hit) then
            call reopen_angular_cache(terms%state,1,one_body_cache_unit)
            if (terms%higher) then
                call read_seltzer_field_shift_factors_mpi(terms%contact,terms%nms, &
                    & terms%radius,terms%square,terms%inverse,terms%inverse_square, &
                    terms%leading,terms%density, &
                        & terms%points)
            else
                call read_field_shift_factors_mpi(terms%contact,terms%nms,terms%radius, &
                    & terms%square,terms%inverse,terms%inverse_square,terms%leading)
            end if
            close(one_body_cache_unit)
        else
            if(terms%higher) then
                call calculate_seltzer_field_shift_factors_mpi(work%blocks,work%rows, &
                    terms%one_mode,terms%contact, &
                    & terms%nms,terms%radius,terms%square,terms%inverse, &
                    & terms%inverse_square, &
                    terms%leading,terms%density, &
                        & terms%points)
            else
                call calculate_field_shift_factors_mpi(work%blocks,work%rows,terms%one_mode,terms%contact, &
                    & terms%nms,terms%radius,terms%square,terms%inverse, &
                    & terms%inverse_square,terms%leading)
            end if
        end if

    end subroutine distributed_one_body

    subroutine distributed_sms(terms,work)
        type(isotope_terms), intent(in) :: terms
        type(distribution), intent(inout) :: work
        if (terms%sms_hit) then
            call reopen_angular_cache(terms%state,2,two_body_cache_unit)
            call read_specific_mass_shift_mpi(terms%vinti,terms%corrected)
            close(two_body_cache_unit)
        else
            call calculate_specific_mass_shift_mpi(work%blocks,work%rows,terms%sms_mode,terms%vinti, &
                terms%corrected)
        end if

    end subroutine distributed_sms

end module isotope_mpi_contractions
