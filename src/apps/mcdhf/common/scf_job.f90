! Immutable launch paths and SCF controls are resolved before opening
! any output. MPI gives each rank its own angular shard path.
module scf_job
    use iso_fortran_env, only: int64
    use application_config, only: cfg_text
    use calculation_state_files, only: state_files,state_name_length,files_for_state,check_orbital_output
    use calculation_input_defaults, only: nondefault_options_flag
    use solver_dimensions, only: davidson_options,read_davidson_options
    use scf_policy, only: choice_length,policy_defaults,read_scf_settings,resolve_default_phase,read_orthogonalization_order
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use scf_report, only: report_input,report_output
    use run_report, only: terminal_report
    use log_factorial_table, only: initialize_log_factorial_table
    use rmcdhf_input_summary, only: write_input_summary
    use nucleus_data_format, only: nucleus_data_filename
    implicit none (type,external)
    private
    integer, parameter :: maximum_blocks=50
    type, public :: job
        type(terminal_report) :: report
        type(davidson_options) :: options
        integer(int64) :: started
        character(state_name_length+1) :: state
        character(8) :: labels(maximum_blocks)
        character(choice_length) :: phase
        character(:), allocatable :: root,angular,descriptors,initial,nucleus,orbitals,mixing,summary
        logical :: eol,sort_by_error,defaults
    contains
        procedure :: configure, check_output, prepare, describe, results
    end type
contains
    subroutine configure(self,root)
        class(job), intent(inout) :: self
        character(*), intent(in) :: root
        type(state_files) :: files
        character(choice_length) :: choices(size(policy_defaults))

        self%root=root
        self%state=cfg_text("conf")
        call read_davidson_options(self%options)
        call read_scf_settings(self%defaults,choices)
        nondefault_options_flag=merge(0,1,self%defaults)
        self%phase=choices(6)
        files=files_for_state(self%state)
        self%descriptors=root//files%descriptors
        self%initial=root//files%initial_orbitals
        self%nucleus=root//nucleus_data_filename
        self%orbitals=root//files%orbitals
        self%mixing=root//files%mixing
        self%summary=root//files%scf_summary
    end subroutine

    subroutine check_output(self)
        class(job), intent(in) :: self
        call check_orbital_output(self%orbitals,writing_initial=.false.)
    end subroutine

    subroutine prepare(self,owner)
        class(job), intent(inout) :: self
        logical, intent(in) :: owner
        call resolve_default_phase(self%phase,self%eol,enforce_orbital_orthogonality)
        if (owner) call write_input_summary()
        call initialize_log_factorial_table()
        call read_orthogonalization_order(self%sort_by_error)
    end subroutine

    subroutine describe(self)
        class(job), intent(inout) :: self
        call report_input(self%report,self%angular,self%eol)
    end subroutine

    subroutine results(self)
        class(job), intent(inout) :: self
        call report_output(self%report,self%orbitals,self%mixing,self%summary,self%eol)
    end subroutine
end module scf_job
