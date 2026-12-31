! Run-level options and files are owned by the coordinator, never by OpenMP workers.
module jj2lsj_report
    use iso_fortran_env, only: output_unit, real64
    use run_report, only: terminal_report, stage_configurations, stage_lsj
    implicit none (type, external)
    private

    type, public :: conversion_run
        type(terminal_report) :: report
        integer :: row_threads = 1
        character(:), allocatable :: labels, csf_list, expansion, unique_labels, unique_summary
    contains
        procedure :: begin_conversion, finish_conversion, weight_warning
    end type
contains
    subroutine begin_conversion(self)
        use application_config, only: cfg_flag
!$      use omp_lib, only: omp_get_max_threads
        class(conversion_run), intent(inout) :: self

        call self%report%stage(stage_configurations)
        call self%report%stage(stage_lsj)
!$      self%row_threads = omp_get_max_threads()
        if (cfg_flag("serial")) self%row_threads = 1
        if (self%row_threads > 1) then
            write(output_unit, "(a,/,2x,a,t21,a,i0)") " jj2lsj OpenMP:", "max threads", "= ", self%row_threads
        else
            call self%report%field("LS row backend", "Serial")
        end if
    end subroutine

    subroutine weight_warning(self, reason, level, weight)
        class(conversion_run), intent(in) :: self
        character(*), intent(in) :: reason
        integer, intent(in) :: level
        real(real64), intent(in) :: weight
        character(80) :: detail

        write(detail, "(a,i0,a,es0.16e3)") "level = ", level, ", sum of weights in LSJ = ", weight
        call self%report%warning(stage_lsj, trim(reason)//", "//trim(detail))
    end subroutine

    ! Called only after the optional reports and profile have been closed successfully.
    subroutine finish_conversion(self)
        class(conversion_run), intent(inout) :: self

        call self%report%output("Labels", self%labels)
        call self%report%output("CSF list", self%csf_list)
        call self%report%output("LS expansion", self%expansion)
        call self%report%output("Unique labels", self%unique_labels)
        call self%report%output("Unique summary", self%unique_summary)
    end subroutine
end module jj2lsj_report
