! Look up the radial factors needed by the assembled Breit interaction.
module lookup_breit_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: lookup_breit_radial_integral
contains

    ! Prepare the Bessel kernels for the requested type and evaluate its radial integral.
    real(real64) function lookup_breit_radial_integral (breit_integral_type, orbital_a, orbital_b, orbital_c, orbital_d, &
        & multipole_rank)
        ! Module dependencies
        use grasp_parameters, only: orbital_index_radix, max_orbitals
        use breit_rank_offsets, only: valid_breit_order
        use breit_bessel_cache_keys, only: kernel_matches

        ! Procedure interfaces
        use build_breit_bessel_kernels_interface, only: build_breit_bessel_kernels
        use breit_radial_integral_interface, only: breit_radial_integral

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: breit_integral_type
        integer, intent(in) :: orbital_a
        integer, intent(in) :: orbital_b
        integer, intent(in) :: orbital_c
        integer, intent(in) :: orbital_d
        integer, intent(in) :: multipole_rank

        ! Local constants
        integer, parameter :: orbital_label_radix_squared = orbital_index_radix*orbital_index_radix

        ! Local declarations
        integer :: packed_orbital_pair, second_pair_lower_rank_key, second_pair_upper_rank_key, first_pair_lower_rank_key, &
            & first_pair_upper_rank_key
        logical :: kernels_cached

        if (.not.valid_breit_order(breit_integral_type,multipole_rank)) error stop "Invalid Breit radial order"
        if (min(orbital_a,orbital_b,orbital_c,orbital_d) < 1 .or. &
            max(orbital_a,orbital_b,orbital_c,orbital_d) > max_orbitals) error stop "Invalid Breit orbital"
        select case (breit_integral_type)
        case (2, 6)
            ! Types 2 and 6 use Bessel functions at k-1 and k+1.
            kernels_cached = .false.
            if (breit_integral_type == 2) then
                if (orbital_a/=orbital_c .or. orbital_b/=orbital_d .or. orbital_a/=orbital_d .or. orbital_c/=orbital_b) then
                    packed_orbital_pair = max(orbital_c,orbital_d) + orbital_index_radix*min(orbital_c,orbital_d)
                    second_pair_lower_rank_key = packed_orbital_pair + orbital_label_radix_squared*(multipole_rank - 1)
                    second_pair_upper_rank_key = packed_orbital_pair + orbital_label_radix_squared*(multipole_rank + 1)
                    packed_orbital_pair = max(orbital_a,orbital_b) + orbital_index_radix*min(orbital_a,orbital_b)
                    first_pair_lower_rank_key = packed_orbital_pair + orbital_label_radix_squared*(multipole_rank - 1)
                    first_pair_upper_rank_key = packed_orbital_pair + orbital_label_radix_squared*(multipole_rank + 1)
                    ! In reversed order both terms are consumed as before. For paired
                    ! or exchanged orbitals both unordered pairs are identical.
                    kernels_cached = (kernel_matches(1,2,second_pair_lower_rank_key,orbital_c,orbital_d) .and. &
                        kernel_matches(2,2,second_pair_upper_rank_key,orbital_c,orbital_d) .and. &
                        kernel_matches(1,1,first_pair_lower_rank_key,orbital_a,orbital_b) .and. &
                        kernel_matches(2,1,first_pair_upper_rank_key,orbital_a,orbital_b)) .or. &
                        (kernel_matches(1,1,second_pair_lower_rank_key,orbital_c,orbital_d) .and. &
                        kernel_matches(2,1,second_pair_upper_rank_key,orbital_c,orbital_d) .and. &
                        kernel_matches(1,2,first_pair_lower_rank_key,orbital_a,orbital_b) .and. &
                        kernel_matches(2,2,first_pair_upper_rank_key,orbital_a,orbital_b))
                    if (.not. kernels_cached) then
                        call build_breit_bessel_kernels (orbital_c, orbital_d, 1, 2, multipole_rank - 1)
                        call build_breit_bessel_kernels (orbital_c, orbital_d, 2, 2, multipole_rank + 1)
                    end if
                end if
            end if
            if (.not. kernels_cached) then
                call build_breit_bessel_kernels (orbital_a, orbital_b, 1, 1, multipole_rank - 1)
                call build_breit_bessel_kernels (orbital_a, orbital_b, 2, 1, multipole_rank + 1)
            end if
        case (3)
            ! Type 3 uses the Bessel functions for each nonzero frequency.
            if (orbital_a /= orbital_b) call build_breit_bessel_kernels (orbital_a, orbital_b, 1, 1, multipole_rank)
            if (orbital_c /= orbital_d) call build_breit_bessel_kernels (orbital_c, orbital_d, 1, 2, multipole_rank)
        case (4)
        ! Type 4 needs no Bessel kernels.
        case default
            ! Types 1 and 5 use the Bessel functions at k. Other types
            ! follow the type 1 path, as in the original dispatch.
            if (breit_integral_type /= 5) then
                if (orbital_a/=orbital_c .or. orbital_b/=orbital_d .or. orbital_a/=orbital_d .or. orbital_c==orbital_b) call &
                    & build_breit_bessel_kernels ( &
                    & orbital_c, orbital_d, 1, 2&
                    , multipole_rank)
            end if
            call build_breit_bessel_kernels (orbital_a, orbital_b, 1, 1, multipole_rank)
        end select
        ! Compute the integral
        lookup_breit_radial_integral = &
            & breit_radial_integral(breit_integral_type,orbital_a,orbital_b,orbital_c,orbital_d,multipole_rank)
        return
    end function lookup_breit_radial_integral
end module lookup_breit_radial_integral_interface
