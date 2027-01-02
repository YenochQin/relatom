! Serial and distributed jobs use the same radial matrices and cache formats.
module isotope_matrix_elements
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use numeric_constants, only: matrix_element_screening_cutoff => property_cutoff
    use orbital_csf_basis, only: orbital_count, orbital_kappa
    use isotope_radial_factors, only: isotope_factors, prepare_isotope_factors
    use field_shift_radial_integral_interface, only: field_shift_radial_integral
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    use field_shift_radial_integral_vector_interface, only: field_shift_radial_integral_vector
    use normal_mass_shift_radial_integral_interface, only: normal_mass_shift_radial_integral
    use reduced_angular_matrix_element, only: reduced_angular_element
    use vinti_radial_integral_interface, only: vinti_radial_integral
    use specific_mass_shift_radial_integral_2_interface, only: specific_mass_shift_radial_integral_2
    use specific_mass_shift_radial_integral_3_interface, only: specific_mass_shift_radial_integral_3
    use open_isotope_shift_angular_cache_interface, only: create_angular_cache, reopen_angular_cache, &
        one_body_cache_unit, two_body_cache_unit
    use read_field_shift_factors_interface, only: read_field_shift_factors
    use read_seltzer_field_shift_factors_interface, only: read_seltzer_field_shift_factors
    use seltzer_field_shift, only: calculate_seltzer_field_shift_factors
    use calculate_field_shift_factors_interface, only: calculate_field_shift_factors
    use read_specific_mass_shift_interface, only: read_specific_mass_shift
    use calculate_specific_mass_shift_interface, only: calculate_specific_mass_shift
    implicit none (type, external)
    private

    type, public :: isotope_terms
        character(:), allocatable :: state
        logical :: one_hit, sms_hit, higher
        integer :: one_mode=0, sms_mode=0, points=0
        real(real64), allocatable :: density(:,:,:)
        real(real64), dimension(max_orbitals,max_orbitals) :: vinti, corrected, contact, nms, radius, square
        real(real64), dimension(max_orbitals,max_orbitals) :: inverse, inverse_square, leading
    end type
    public :: tabulate, local_one_body, local_sms
contains
    subroutine tabulate(terms)
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        type(isotope_terms), intent(inout) :: terms
        integer :: bra,ket
        real(real64) :: angular
        type(isotope_factors) :: factors

        if (orbital_count == 0) return
        call prepare_isotope_factors(factors,maxval(orbitals%last_grid_index(:orbital_count)), &
            merge(terms%points,0,terms%higher))

        do bra = 1,orbital_count
            do ket = 1,orbital_count
                if (orbital_kappa(bra)==orbital_kappa(ket)) then
                    terms%contact(bra,ket) = field_shift_radial_integral(bra,ket,factors%density_area)
                    if (terms%higher) then
                        call field_shift_radial_integral_vector(bra,ket,terms%density,terms%points,factors%density_area)
                    end if
                    call normal_mass_shift_radial_integral(bra,ket,terms%nms(bra,ket),terms%leading(bra,ket),factors%mass)
                    terms%radius(bra,ket) = &
                        & integrate_weighted_radial_overlap(bra,ket,1)
                    terms%square(bra,ket) = &
                        & integrate_weighted_radial_overlap(bra,ket,2)
                    terms%inverse(bra,ket) = &
                        & integrate_weighted_radial_overlap(bra,ket,-1,factors%powers(:,-1))
                    terms%inverse_square(bra,ket) = &
                        & integrate_weighted_radial_overlap(bra,ket,-2,factors%powers(:,-2))
                else
                    terms%contact(bra,ket) = 0.0_real64
                    terms%density(bra,ket,:) = 0.0_real64
                    terms%nms(bra,ket) = 0.0_real64
                    terms%radius(bra,ket) = 0.0_real64
                    terms%square(bra,ket) = 0.0_real64
                    terms%inverse(bra,ket) = 0.0_real64
                    terms%inverse_square(bra,ket) = 0.0_real64
                    terms%leading(bra,ket) = 0.0_real64
                end if
            end do
        end do
        ! Calculate and save the Vinti integrals
        do bra = 1,orbital_count
            do ket = 1,orbital_count
                if (bra/=ket) then
                    angular = reduced_angular_element(orbital_kappa(bra),1, &
                        & orbital_kappa(ket))
                    if (abs(angular) > matrix_element_screening_cutoff) then
                        terms%vinti  (bra,ket) = &
                            & vinti_radial_integral(bra,ket)
                        terms%corrected(bra,ket) = &
                            & terms%vinti(bra, &
                            & ket) &
                            + specific_mass_shift_radial_integral_2(bra,ket)/ &
                                & angular                         &
                            + specific_mass_shift_radial_integral_3(bra,ket)
                    else
                        terms%vinti (bra,ket) = 0.0_real64
                        terms%corrected(bra,ket) = 0.0_real64
                    end if
                else
                    terms%vinti (bra,ket) = 0.0_real64
                    terms%corrected(bra,ket) = 0.0_real64
                end if
            end do
        end do
    end subroutine tabulate

    subroutine local_one_body(terms,distributed)
        type(isotope_terms), intent(in) :: terms
        logical, intent(in) :: distributed
        if (terms%one_hit) then
            if (distributed) call reopen_angular_cache(terms%state,1,one_body_cache_unit)
            if (terms%higher) then
                call read_seltzer_field_shift_factors(terms%contact,terms%nms, &
                    & terms%radius,terms%square,terms%inverse,terms%inverse_square, &
                    terms%leading,terms%density, &
                        & terms%points, distributed=distributed)
            else
                call read_field_shift_factors(terms%contact,terms%nms,terms%radius, &
                    & terms%square,terms%inverse,terms%inverse_square, &
                    & terms%leading, distributed=distributed)
            end if
            close(one_body_cache_unit)
        else
            if (terms%one_mode == 1) then
                call create_angular_cache(terms%state,1,one_body_cache_unit)
            end if
            if (terms%higher) then
                call calculate_seltzer_field_shift_factors(terms%one_mode,terms%contact, &
                    & terms%nms,terms%radius,terms%square,terms%inverse, &
                    & terms%inverse_square, &
                    terms%leading,terms%density, &
                        & terms%points, distributed=distributed)
            else
                call calculate_field_shift_factors(terms%one_mode,terms%contact, &
                    & terms%nms,terms%radius,terms%square,terms%inverse, &
                    & terms%inverse_square,terms%leading, distributed=distributed)
            end if
        end if

    end subroutine local_one_body

    subroutine local_sms(terms,distributed)
        type(isotope_terms), intent(in) :: terms
        logical, intent(in) :: distributed
        if (terms%sms_hit) then
            if (distributed) call reopen_angular_cache(terms%state,2,two_body_cache_unit)
            call read_specific_mass_shift(terms%vinti,terms%corrected, distributed=distributed)
            close(two_body_cache_unit)
        else
            if (terms%sms_mode == 1) then
                call create_angular_cache(terms%state,2,two_body_cache_unit)
            end if
            call calculate_specific_mass_shift(terms%sms_mode,terms%vinti,terms%corrected, &
                distributed=distributed)
        end if
    end subroutine local_sms

end module isotope_matrix_elements
