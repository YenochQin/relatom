! Run-level options and files are owned by the coordinator, never by OpenMP workers.
module jj2lsj_report
    use iso_fortran_env, only: output_unit, real64
    use run_report, only: terminal_report, stage_input, stage_lsj
    use calculation_state_files, only: files_for_state, state_files, mixing_input_path
    implicit none (type, external)
    private

    type, public :: conversion_run
        type(terminal_report) :: report
        integer :: row_threads = 1
        character(:), allocatable :: labels, csf_list, expansion, unique_labels, unique_summary, profile, cache
    contains
        procedure :: begin_conversion, finish_conversion, weight_warning
    end type
contains
    subroutine begin_conversion(self, state, from_ci, counts, omitted, coefficient, composition, convention, cache_mode)
!$      use omp_lib, only: omp_get_max_threads
        class(conversion_run), intent(inout) :: self
        character(*), intent(in) :: state
        logical, intent(in) :: from_ci
        integer, intent(in) :: counts(:), convention, cache_mode
        real(real64), intent(in) :: omitted, coefficient, composition
        type(state_files) :: files
        character(64) :: value
        character(16) :: serial_backend_setting
        integer :: block, status

        files = files_for_state(state)
        call self%report%stage(stage_input)
        call self%report%field("State", state)
        call self%report%field("CSF file", files%descriptors)
        call self%report%field("CSF header", files%header)
        call self%report%field("Mixing", mixing_input_path(state, from_ci))
        do block = 1, size(counts)
            write(value, "(i0,a,i0)") block, "  Selected levels = ", counts(block)
            call self%report%field("Block", value)
        end do
        write(value, "(g0)") omitted
        call self%report%field("Max omitted (%)", value)
        write(value, "(es24.16e3)") coefficient
        call self%report%field("Component cutoff", adjustl(value))
        write(value, "(es24.16e3)") composition
        call self%report%field("Print cutoff", adjustl(value))
        call self%report%field("d-shell labels", merge("Seniority     ", "Nielson-Koster", convention == 0))
        if (convention == 1) then
            call self%report%field("Label scope", "Labels, unique reports and LS expansion when enabled")
            call self%report%field("Other files", "Seniority")
        end if
        call self%report%field("CSF list", merge("Yes", "No ", allocated(self%csf_list)))
        call self%report%field("LS expansion", merge("Yes", "No ", allocated(self%expansion)))
        call self%report%field("Unique labels", merge("Yes", "No ", allocated(self%unique_labels)))
        call self%report%field("Profile", merge("Yes", "No ", allocated(self%profile)))
        select case (cache_mode)
        case (1)
            call self%report%field("Transform cache", "Write")
        case (2)
            call self%report%field("Transform cache", "Read "//self%cache)
        case default
            call self%report%field("Transform cache", "Off")
        end select

        call self%report%stage(stage_lsj)
!$      self%row_threads = omp_get_max_threads()
        call get_environment_variable("JJ2LSJ_SERIAL", serial_backend_setting, status=status)
        if (status == 0 .and. serial_backend_setting == "1") self%row_threads = 1
        if (cache_mode /= 0) self%row_threads = 1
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

    ! Called only after the cache, optional reports and profile have been closed successfully.
    subroutine finish_conversion(self, cache_mode)
        class(conversion_run), intent(inout) :: self
        integer, intent(in) :: cache_mode

        call self%report%output("Labels", self%labels)
        call self%report%output("CSF list", self%csf_list)
        call self%report%output("LS expansion", self%expansion)
        call self%report%output("Unique labels", self%unique_labels)
        call self%report%output("Unique summary", self%unique_summary)
        call self%report%output("Profile", self%profile)
        call self%report%output("Transform cache", self%cache, written=cache_mode == 1)
    end subroutine
end module jj2lsj_report
