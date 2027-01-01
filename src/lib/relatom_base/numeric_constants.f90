! Supplies shared real64 numerical values and independent numerical guards.
module numeric_constants
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Selection threshold used in density and isotope contractions.
    real(real64), parameter :: property_cutoff = 1.0e-10_real64

    ! Compatibility values for discrete branches and exceptional arithmetic.
    ! None of these controls angular contribution screening.
    real(real64), parameter :: quasispin_tolerance = 1.0e-8_real64
    real(real64), parameter :: occupation_bias = 1.0e-8_real64
    real(real64), parameter :: cg_denominator_guard = 1.0e-8_real64
    real(real64), parameter :: recurrence_weight_guard = 1.0e-8_real64

    ! Module state. These values are initialized module variables.
    real(real64) :: zero  = 0.0_real64, &
        half  = 0.5_real64, &
        tenth = 0.1_real64, &
        one   = 1.0_real64, &
        two   = 2.0_real64, &
        three = 3.0_real64, &
        four  = 4.0_real64, &
        seven = 7.0_real64, &
        ten   =10.0_real64, &
        eleven=11.0_real64
end module numeric_constants
