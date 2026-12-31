module scf_detail
    use application_config, only: cfg_flag
    use run_report, only: terminal_report
    implicit none (type, external)
    private
    public :: select_detail, report_snapshots
    logical, public, protected :: detailed_scf=.false.
contains
    subroutine select_detail()
        detailed_scf=cfg_flag("detailed_scf")
    end subroutine

    subroutine report_snapshots(report,capture)
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: capture
        character(:), allocatable :: stem
        if (capture /= "") then
            stem = trim(capture)//"/sweep-<iteration>"
            call report%output("Capture directory", capture)
            call report%output("Snapshot orbitals", stem//".wfn")
            call report%output("Snapshot mixing", stem//".mix")
            call report%output("Snapshot context", stem//".context")
            call report%output("Snapshot marker", stem//".ready")
        end if
    end subroutine
end module scf_detail
