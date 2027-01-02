! Keep the original real64 expressions for the shared mathematical constants.
module mathematical_constants
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private

    real(real64), parameter, public :: pi = 4.0_real64*atan(1.0_real64)
    real(real64), parameter, public :: two_pi = pi + pi
    real(real64), parameter, public :: four_pi = 4.0_real64*pi
    real(real64), parameter, public :: pi_squared = pi*pi
end module mathematical_constants
