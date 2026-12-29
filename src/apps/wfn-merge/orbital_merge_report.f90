module orbital_merge_report
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: compiler_version
    use binary_stream_writer, only: stream_writer
    use posix_services, only: stream_create_directory, check_target
    use state_file_services, only: file_sha256
    use radial_orbital_mapping, only: orbital_label, stage_selection, check_selection
    use radial_orbital_projection, only: projection_report
    use run_timer, only: release_version, revision
    use quality_report_format, only: json_document, json_start, json_member, json_open, json_close, json_string, &
        json_integer, json_real, json_logical
    use wfn_merge_command, only: merge_request
    use orbital_merge_validation, only: merge_plan, inputs_unchanged, digest_matches
    use orbital_readback, only: check_production_readback
    use orbital_handoff, only: write_handoff
    use projection_tables, only: write_tables
    implicit none (type, external)
    private
    public :: publish_result
contains
    subroutine stage_summary(summary, request, plan, checks, output_hash, readback)
        type(stream_writer), intent(out) :: summary
        type(merge_request), intent(in) :: request
        type(merge_plan), intent(in) :: plan
        type(projection_report), intent(in) :: checks
        character(*), intent(in) :: output_hash, readback
        type(json_document) :: doc
        integer :: i
        logical :: rejected

        rejected = allocated(checks%rejection)
        call json_start(doc)
        call json_member(doc,"format",json_string("relatom-wfn-merge"))
        call json_member(doc,"format_version","1")
        call json_member(doc,"operation",json_string(request%mode))
        call json_member(doc,"version",json_string(release_version))
        call json_member(doc,"revision",json_string(revision))
        call json_member(doc,"compiler",json_string(compiler_version()))
        call json_member(doc,"input",json_string(request%input))
        call json_member(doc,"input_sha256",json_string(plan%files(0)%digest))
        if (request%mode == "select") then
            call json_member(doc,"map",json_string(request%mapping))
            call json_member(doc,"projection",json_string("not_applicable"))
        else
            call json_open(doc,"sources","[")
            do i = 1, size(request%sources)
                call json_open(doc,"","{")
                call json_member(doc,"path",json_string(request%sources(i)%path))
                call json_member(doc,"sha256",json_string(plan%files(i)%digest))
                call json_member(doc,"map",json_string(request%sources(i)%mapping))
                call json_close(doc,"}")
            end do
            call json_close(doc,"]")
            call json_member(doc,"target_checked",json_logical(allocated(request%header)))
            if (allocated(request%header)) then
                call json_member(doc,"header",json_string(request%header))
                call json_member(doc,"header_sha256",json_string(plan%files(ubound(plan%files,1))%digest))
                call json_member(doc,"closed_core_count",json_integer(plan%header%core_count))
                call json_member(doc,"electron_count",json_integer(plan%header%electrons))
            end if
            call json_member(doc,"projection",json_string("ordered_mgs2"))
            call json_member(doc,"protected_count",json_integer(plan%protected_count))
            call json_member(doc,"grid_family",json_string(plan%grid%family))
            call json_member(doc,"grid_charge",json_real(plan%grid%nuclear_charge))
            call json_member(doc,"grid_step",json_real(plan%grid%transformed_grid_step))
            call json_member(doc,"production_points",json_integer(plan%grid%radial_point_count))
            call json_member(doc,"budget_calibrated",json_logical(plan%calibrated))
            call json_member(doc,"gram_tolerance",json_real(checks%tolerance))
            call json_member(doc,"eta_floor",json_real(checks%eta_floor))
            call json_member(doc,"amplification_limit",json_real(1/checks%eta_floor))
            call json_member(doc,"tail_cutoff",json_real(checks%tail_cutoff))
            call json_member(doc,"rank_metric",json_string("production_gram_and_trapezoidal_dr_svd"))
        end if
        call json_member(doc,"orbital_count",json_integer(size(plan%output%source)))
        if (.not. rejected) call json_member(doc,"grid_points", &
            json_integer(maxval(plan%data%radial%last_grid_index(plan%output%source))))
        if (output_hash /= "") then
            call json_member(doc,"output",json_string(request%output))
            call json_member(doc,"output_sha256",json_string(output_hash))
        end if
        if (output_hash /= "" .or. readback == "serial_rejected") then
            call json_member(doc,"raw_readback",json_string("bitwise_equal"))
        else
            call json_member(doc,"raw_readback",json_string("not_run"))
        end if
        call json_member(doc,"production_readback",json_string(readback))
        call json_member(doc,"descriptor_binding",json_string("not_verified"))
        call json_member(doc,"nuclear_model",json_string("not_verified"))
        call json_member(doc,"diagnostics_complete",json_logical(.not. rejected))
        call json_member(doc,"publication_allowed",json_logical(output_hash /= ""))
        call json_member(doc,"ci_ready","false")
        if (rejected) then
            i = checks%failed_column
            call json_member(doc,"status",json_string("rejected"))
            call json_member(doc,"reason",json_string(checks%rejection))
            if (i > 0) call json_member(doc,"failed_key",json_string(orbital_label(plan%data%n(i),plan%data%kappa(i))))
        else
            call json_member(doc,"status",json_string("success"))
        end if
        call json_close(doc,"}")
        call summary%open_staged(request%report_dir//"/summary.json",exclusive_target=.true.)
        call summary%append(doc%text//new_line("a"))
        call summary%seal()
    end subroutine

    ! The WFN and report may be on different filesystems. Only summary.json commits the pair.
    subroutine publish_result(request,plan,checks,problem)
        type(merge_request), intent(in) :: request
        type(merge_plan), intent(in) :: plan
        type(projection_report), intent(inout) :: checks
        character(:), allocatable, intent(out) :: problem
        type(stream_writer) :: out, summary
        logical :: exists, write_wfn
        integer :: status

        write_wfn = allocated(request%output) .and. .not. allocated(checks%rejection)
        if (allocated(request%output)) then
            inquire(file=request%output,exist=exists,iostat=status)
            if (status /= 0 .or. exists .or. request%output == request%report_dir) then
                problem = "Output already exists or conflicts with report directory: "//request%output
                return
            end if
        end if
        if (write_wfn) then
            call stage_selection(out, request%output, plan%data, plan%output)
            if (out%error%code /= 0) then
                problem = request%output//": "//out%error%message
                return
            end if
        end if
        call verify_and_publish()
        if (allocated(problem)) then
            call out%abort()
            call summary%abort()
        end if
    contains
        subroutine verify_and_publish()
            character(64) :: output_hash
            character(:), allocatable :: readback

            output_hash = ""
            if (write_wfn) then
                call check_selection(out%staging_path(),plan%data,plan%output,problem)
                if (allocated(problem)) return
                if (file_sha256(out%staging_path()//c_null_char,output_hash) /= 0) then
                    problem = "Cannot hash staged WFN"
                    return
                end if
            end if
            if (stream_create_directory(request%report_dir//c_null_char) /= 0) then
                problem = "Cannot create new report directory: "//request%report_dir
                return
            end if
            if (allocated(request%output)) then
                if (check_target(request%output//c_null_char) /= 0) then
                    problem = "Output conflicts with report directory"
                    return
                end if
            end if
            readback = "not_run"
            if (write_wfn .and. request%mode == "merge") then
                call check_production_readback(out%staging_path(),request%report_dir,plan,checks%tolerance, &
                    checks%failed_column,problem)
                if (allocated(problem)) return
                readback = "serial_passed"
                if (checks%failed_column /= 0) then
                    readback = "serial_rejected"
                    checks%rejection = "Production load changed a protected column or exceeded the readback budget"
                    call out%abort()
                    output_hash = ""
                    write_wfn = .false.
                end if
            end if
            call write_tables(request%report_dir,plan,checks,write_wfn,problem)
            if (allocated(problem)) return
            call stage_summary(summary,request,plan,checks,output_hash,readback)
            if (summary%error%code /= 0) then
                problem = "Cannot stage summary.json: "//summary%error%message
                return
            end if
            if (write_wfn .and. request%mode == "merge") then
                call write_handoff(request%report_dir,summary%staging_path(),output_hash, &
                    plan%files(ubound(plan%files,1))%digest,problem)
                if (allocated(problem)) return
            end if
            if (.not. inputs_unchanged(plan)) then
                problem = "Input changed before publication"
                return
            end if
            if (write_wfn) then
                call out%publish()
                if (out%error%code /= 0) then
                    problem = request%output//": "//out%error%message
                    return
                end if
                if (.not. digest_matches(request%output,output_hash)) then
                    problem = "Published WFN digest mismatch"
                    return
                end if
            end if
            call summary%publish()
            if (summary%error%code /= 0) problem = "Cannot publish summary.json: "//summary%error%message
        end subroutine
    end subroutine
end module orbital_merge_report
