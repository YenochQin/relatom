! Terminal sections between the existing serial or MPI startup and finish calls.
module run_report
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use run_timer, only: write_run_stage
    use application_config, only: report_config
    use terminal_output, only: write_field, write_line, rank_prefix
    implicit none (type, external)
    private

    ! Shared titles. Application-specific tables and compatibility records stay with their owners.
    character(*), parameter, public :: stage_input = "Input", stage_results = "Results", stage_output = "Output"
    character(*), parameter, public :: stage_configurations = "configurations"
    character(*), parameter, public :: stage_initial_orbitals = "Initial orbitals"
    character(*), parameter, public :: stage_spin_angular = "Spin-angular coefficients"
    character(*), parameter, public :: stage_scf = "Self-consistent field iterations"
    character(*), parameter, public :: stage_ci = "Configuration interaction"
    character(*), parameter, public :: stage_biorthogonal = "Biorthogonal transformation"
    character(*), parameter, public :: stage_transition = "Transition"
    character(*), parameter, public :: stage_gj = "Landé g factors"
    character(*), parameter, public :: stage_hyperfine = "Hyperfine structure"
    character(*), parameter, public :: stage_isotope = "Isotope shifts"
    character(*), parameter, public :: stage_density = "Radial density"
    character(*), parameter, public :: stage_lsj = "LS coupling conversion"
    character(*), parameter, public :: stage_checks = "Checks"

    ! One instance per run. The default instance is serial. No MPI runtime or collective is needed.
    public :: report_for_rank
    type, public :: terminal_report
        private
        integer :: rank = 0, process_count = 1
        character(:), allocatable :: current_stage
    contains
        procedure :: stage => report_stage
        procedure :: field => report_field
        procedure :: result => report_result
        procedure :: output => report_output
        procedure :: warning => report_warning
        procedure :: error => report_error
        procedure :: local_line => report_local_line
    end type
contains
    pure function report_for_rank(rank, process_count) result(report)
        integer, intent(in) :: rank, process_count
        type(terminal_report) :: report

        report%rank = rank
        report%process_count = process_count
    end function

    subroutine report_stage(self, name)
        class(terminal_report), intent(inout) :: self
        character(*), intent(in) :: name

        if (self%rank /= 0 .or. len_trim(name) == 0) return
        if (allocated(self%current_stage)) then
            if (self%current_stage == name) return
        end if
        if (name == stage_configurations) then
            call report_config()
        else
            call write_run_stage(name)
        end if
        self%current_stage = trim(name)
    end subroutine

    subroutine report_field(self, label, value)
        class(terminal_report), intent(in) :: self
        character(*), intent(in) :: label, value

        if (self%rank == 0) call write_field(label, value)
    end subroutine

    ! Receive a formatted terminal row only. File records bypass this path.
    subroutine report_result(self, row)
        class(terminal_report), intent(inout) :: self
        character(*), intent(in) :: row

        if (self%rank /= 0 .or. len_trim(row) == 0) return
        call self%stage(stage_results)
        call write_line(output_unit, row, continuation="  | ")
    end subroutine

    ! Only the caller knows whether this run actually published the file.
    subroutine report_output(self, role, path, written)
        class(terminal_report), intent(inout) :: self
        character(*), intent(in) :: role
        character(*), optional, intent(in) :: path
        logical, optional, intent(in) :: written

        if (self%rank /= 0 .or. .not. present(path)) return
        if (present(written)) then
            if (.not. written) return
        end if
        if (len_trim(path) == 0) return
        call self%stage(stage_output)
        call self%field(role, path)
    end subroutine

    subroutine report_local_line(self, text)
        class(terminal_report), intent(in) :: self
        character(*), intent(in) :: text
        character(:), allocatable :: prefix

        prefix = rank_prefix(self%rank, self%process_count)
        call write_line(output_unit, prefix//text, continuation=prefix)
    end subroutine

    subroutine report_warning(self, stage, message, local)
        class(terminal_report), intent(in) :: self
        character(*), intent(in) :: stage, message
        logical, optional, intent(in) :: local

        call diagnostic(self, "Warning", stage, message, local)
    end subroutine

    subroutine report_error(self, stage, message, local)
        class(terminal_report), intent(in) :: self
        character(*), intent(in) :: stage, message
        logical, optional, intent(in) :: local

        call diagnostic(self, "Error", stage, message, local)
    end subroutine

    ! Leave retry, exit status and MPI abort decisions to the application.
    subroutine diagnostic(self, severity, stage, message, local)
        class(terminal_report), intent(in) :: self
        character(*), intent(in) :: severity, stage, message
        logical, optional, intent(in) :: local
        logical :: rank_local
        character(:), allocatable :: prefix

        rank_local = .false.
        if (present(local)) rank_local = local
        if (.not. rank_local .and. self%rank /= 0) return
        prefix = ""
        if (rank_local) prefix = rank_prefix(self%rank, self%process_count)
        flush (output_unit)
        call write_line(error_unit, prefix//severity//" ["//trim(stage)//"] "//message, continuation=prefix//"  ")
        flush (error_unit)
    end subroutine
end module run_report
