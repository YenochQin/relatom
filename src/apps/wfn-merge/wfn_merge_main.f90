program wfn_merge
    use iso_fortran_env, only: output_unit
    use run_timer, only: write_version
    use run_report, only: terminal_report, stage_input, stage_checks, stage_output
    use wfn_merge_command, only: merge_request, parse_command, usage
    use orbital_merge_validation, only: merge_plan, prepare_plan
    use radial_orbital_projection, only: project_additional_orbitals, projection_report
    use orbital_handoff, only: verify_handoff
    use orbital_merge_report, only: publish_result
    implicit none (type, external)

    type(merge_request) :: request
    type(merge_plan) :: plan
    type(projection_report) :: checks
    type(terminal_report) :: report
    logical :: help
    character(:), allocatable :: problem

    call parse_command(request, help, problem)
    if (allocated(problem)) then
        call report%error(stage_input,problem)
        call usage()
        stop 2, quiet=.true.
    end if
    if (help) then
        call usage()
        stop 0, quiet=.true.
    end if
    write(output_unit,"(a)") "wfn-merge "//request%mode
    call write_version(output_unit)
    call report%stage(stage_input)
    call report%field("WFN",request%input)
    if (allocated(request%mapping)) call report%field("Map",request%mapping)
    if (request%mode == "verify") then
        call verify_handoff(request,problem)
        if (allocated(problem)) then
            call report%error(stage_checks,problem)
            stop 3, quiet=.true.
        end if
        write(output_unit,"(a)") "WFN_MERGE_VERIFIED"
        stop 0, quiet=.true.
    end if
    call prepare_plan(request,plan,problem)
    if (allocated(problem)) then
        call report%error(stage_input,problem)
        stop 3, quiet=.true.
    end if
    call report%stage(stage_checks)
    call report%field("Input SHA-256",plan%files(0)%digest)
    if (request%mode /= "select") then
        call report%field("Grid",plan%grid%family)
        call project_additional_orbitals(plan%data,plan%group,checks)
        if (.not. plan%calibrated .and. .not. allocated(checks%rejection)) then
            if (request%mode == "merge") then
                checks%rejection = "No calibrated publication budget for this production grid length"
            else
                call report%warning(stage_checks,"Uncalibrated grid length. Diagnostics only.")
            end if
        end if
    end if
    call publish_result(request,plan,checks,problem)
    if (allocated(problem)) then
        call report%error(stage_output,problem)
        stop 1, quiet=.true.
    end if
    if (allocated(checks%rejection)) then
        call report%error(stage_checks,checks%rejection)
        stop 4, quiet=.true.
    end if
    select case (request%mode)
    case ("select")
        call report%result("Selected payload verified bit for bit. No projection performed.")
    case ("inspect")
        call report%result("Projection checks passed. No WFN written.")
        if (.not. allocated(request%header)) call report%warning(stage_checks,"Target header not checked")
    case ("merge")
        call report%result("Serial readback passed. Run verify with the paired V3 descriptor before use.")
    end select
    if (allocated(request%output)) call report%output("WFN",request%output)
    call report%output("Report",request%report_dir//"/summary.json")
end program wfn_merge
