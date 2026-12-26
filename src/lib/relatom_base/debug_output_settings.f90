! Stores switches for writes from the angular, radial, and property routines.
module debug_output_settings
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    integer :: angular_debug_unit = -1
    integer :: angular_coefficient_debug_flag, closed_shell_breit_debug_flag, ibug3
    integer :: legacy_mct_quantum_number_debug_flag, legacy_jj_term_table_debug_flag
    integer :: legacy_mct_recoupling_debug_flag
    logical :: angular_debug_flags(5)
    logical :: general_debug_flags(5)
    logical :: rmcdhf_debug_flags(30)
    real(real64) :: matrix_element_screening_cutoff  ! Magnitude cutoff for matrix elements and their contributions.
contains

    subroutine ensure_debug_output()
        use input_error_handling, only: open_required_file
        ! Workers and standalone callers can emit traces without a named debug file.
        if (angular_debug_unit == -1) then
            call open_required_file(angular_debug_unit, "fort.99", &
                action="write", status="unknown")
        end if
    end subroutine ensure_debug_output
end module debug_output_settings
