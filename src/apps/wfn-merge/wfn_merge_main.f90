program wfn_merge
    use, intrinsic :: iso_c_binding, only: c_null_char
    use, intrinsic :: iso_fortran_env, only: output_unit, int64
    use posix_services, only: stream_stored_size
    use state_file_services, only: file_sha256
    use run_timer, only: write_version
    use run_report, only: terminal_report, stage_input, stage_checks, stage_output
    use wfn_merge_command, only: selection_request, parse_command, usage
    use radial_orbital_mapping, only: stored_wavefunction, orbital_mapping, load_stored_wavefunction, resolve_mapping
    use orbital_merge_report, only: publish_selection
    implicit none (type, external)

    type(selection_request) :: request
    type(stored_wavefunction) :: data
    type(orbital_mapping) :: mapping
    type(terminal_report) :: report
    logical :: help
    integer(int64) :: bytes
    character(64) :: input_hash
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
    write(output_unit,"(a)") "wfn-merge select"
    call write_version(output_unit)
    call report%stage(stage_input)
    call report%field("WFN",request%input)
    call report%field("Map",request%mapping)
    if (stream_stored_size(request%input//c_null_char,bytes) /= 0) then
        problem = "Expected a regular input file: "//request%input
    else if (file_sha256(request%input//c_null_char,input_hash) /= 0) then
        problem = "Cannot hash input: "//request%input
    else
        call load_stored_wavefunction(request%input, data, problem)
    end if
    if (.not. allocated(problem)) call resolve_mapping(data, request%mapping, mapping, problem)
    if (allocated(problem)) then
        call report%error(stage_input,problem)
        stop 3, quiet=.true.
    end if
    call report%stage(stage_checks)
    call report%field("Input SHA-256",input_hash)
    call publish_selection(request, data, mapping, input_hash, problem)
    if (allocated(problem)) then
        call report%error(stage_output,problem)
        stop 1, quiet=.true.
    end if
    call report%result("Selected payload verified bit for bit. No projection performed.")
    call report%output("WFN",request%output)
    call report%output("Report",request%report_dir//"/summary.json")
end program wfn_merge
