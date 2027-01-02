! A small factor may be amplified or cancel another term. Skip only exact
! zeros until a complete angular weight is ready for emission.
module angular_screening
    use, intrinsic :: iso_fortran_env, only: real64, int64
    implicit none (type, external)
    private
    public :: small_angular_term, keep_angular_term, keep_angular_weight, small_closed_shell_weight
    public :: require_finite

    real(real64), parameter, public :: intermediate_cutoff = 0.0_real64
    real(real64), parameter, public :: emission_cutoff = 1.0e-12_real64
    real(real64), parameter, public :: angular_file_cutoff = emission_cutoff
    real(real64), parameter, public :: ci_angular_cutoff = emission_cutoff
    real(real64), parameter, public :: hamiltonian_element_cutoff = 1.0e-12_real64  ! Hartree
    real(real64), parameter :: closed_shell_cutoff = emission_cutoff

    ! Version 2 binds Final, including the emission order and kernel revision.
    ! Rule bits: exact-zero exit, strict final boundary, finite checks, original order.
    ! Matrix bits: retain every diagonal, strict off-diagonal boundary (Hartree),
    ! and Breit Z normalization by the rounded reciprocal of r**k.
    integer, parameter, public :: angular_convention = 2
    integer(int64), parameter :: angular_policy = 15_int64
    integer(int64), parameter, public :: angular_identity(4) = [int(angular_convention,int64), angular_policy, &
        transfer(intermediate_cutoff,0_int64), transfer(emission_cutoff,0_int64)]
    integer(int64), parameter :: matrix_policy = 7_int64
    integer(int64), parameter, public :: ci_identity(6) = [angular_identity, matrix_policy, &
        transfer(hamiltonian_element_cutoff,0_int64)]

    interface
        module subroutine require_finite(value, stage, block, bra, ket)
            real(real64), intent(in) :: value
            character(*), intent(in) :: stage
            integer, optional, intent(in) :: block, bra, ket
        end subroutine
    end interface
contains

    logical function small_angular_term(value)
        real(real64), intent(in) :: value
        call require_finite(value, "Angular intermediate")
        small_angular_term = abs(value) <= intermediate_cutoff
    end function

    logical function keep_angular_term(value)
        real(real64), intent(in) :: value
        call require_finite(value, "Angular intermediate")
        keep_angular_term = abs(value) > intermediate_cutoff
    end function

    logical function keep_angular_weight(value)
        real(real64), intent(in) :: value
        call require_finite(value, "Angular emission")
        keep_angular_weight = abs(value) > emission_cutoff
    end function

    logical function small_closed_shell_weight(value)
        real(real64), intent(in) :: value
        call require_finite(value, "Closed-shell MCP")
        small_closed_shell_weight = abs(value) <= closed_shell_cutoff
    end function
end module angular_screening

! Keep the IEEE environment local to the implementation. Importing ieee_arithmetic
! through the public module can add save/restore calls in every angular kernel.
submodule (angular_screening) angular_finiteness
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
contains
    module procedure require_finite
        character(128) :: message

        if (ieee_is_finite(value)) return
        message = "Nonfinite contribution"
        if (present(bra) .and. present(ket)) write(message,'(a,i0,a,i0)') "Nonfinite contribution at CSF pair ",bra,",",ket
        call fail_file_io(stage, 0, trim(message), block)
    end procedure
end submodule angular_finiteness
