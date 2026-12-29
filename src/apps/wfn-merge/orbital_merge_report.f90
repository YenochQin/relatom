module orbital_merge_report
    use, intrinsic :: iso_c_binding, only: c_null_char
    use, intrinsic :: iso_fortran_env, only: compiler_version
    use binary_stream_writer, only: stream_writer
    use posix_services, only: stream_create_directory, check_target
    use state_file_services, only: file_sha256
    use radial_orbital_mapping, only: stored_wavefunction, orbital_mapping, orbital_label, stage_selection, check_selection
    use run_timer, only: release_version, revision
    use quality_report_format, only: json_document, json_start, json_member, json_close, json_string, integer_text, real_text
    use wfn_merge_command, only: selection_request
    implicit none (type, external)
    private
    public :: publish_selection
contains
    subroutine write_mapping(path, data, mapping, problem)
        character(*), intent(in) :: path
        type(stored_wavefunction), intent(in) :: data
        type(orbital_mapping), intent(in) :: mapping
        character(:), allocatable, intent(out) :: problem
        type(stream_writer) :: table
        integer :: i, j

        call table%open_staged(path,exclusive_target=.true.)
        call table%append("source_group,source_key,target_key,source_column,target_slot,kappa,protected,phase,"// &
            "energy_hartree,origin,last_grid_index,bitwise_equal"//new_line("a"))
        do i = 1, size(mapping%source)
            j = mapping%source(i)
            call table%append("1,"//orbital_label(data%n(j),data%kappa(j))//","// &
                orbital_label(mapping%target_n(i),data%kappa(j))//","//integer_text(j)//","//integer_text(i)//","// &
                integer_text(data%kappa(j))//",false,1,"//real_text(data%energy(j))//","// &
                real_text(data%radial%origin_parameters(j))//","//integer_text(data%radial%last_grid_index(j))// &
                ",true"//new_line("a"))
        end do
        call table%finish_and_publish()
        if (table%error%code /= 0) problem = path//": "//table%error%message
    end subroutine

    subroutine stage_summary(summary, request, input_hash, output_hash, columns, rows)
        type(stream_writer), intent(out) :: summary
        type(selection_request), intent(in) :: request
        character(*), intent(in) :: input_hash, output_hash
        integer, intent(in) :: columns, rows
        type(json_document) :: doc

        call json_start(doc)
        call json_member(doc,"format",json_string("relatom-wfn-merge"))
        call json_member(doc,"format_version","1")
        call json_member(doc,"operation",json_string("select"))
        call json_member(doc,"version",json_string(release_version))
        call json_member(doc,"revision",json_string(revision))
        call json_member(doc,"compiler",json_string(compiler_version()))
        call json_member(doc,"input",json_string(request%input))
        call json_member(doc,"input_sha256",json_string(input_hash))
        call json_member(doc,"map",json_string(request%mapping))
        call json_member(doc,"output",json_string(request%output))
        call json_member(doc,"output_sha256",json_string(output_hash))
        call json_member(doc,"orbital_count",integer_text(columns))
        call json_member(doc,"grid_points",integer_text(rows))
        call json_member(doc,"raw_readback",json_string("bitwise_equal"))
        call json_member(doc,"projection",json_string("not_applicable"))
        call json_member(doc,"production_readback",json_string("not_run"))
        call json_member(doc,"descriptor_binding",json_string("not_verified"))
        call json_member(doc,"nuclear_model",json_string("not_verified"))
        call json_member(doc,"diagnostics_complete","true")
        call json_member(doc,"publication_allowed","true")
        call json_member(doc,"ci_ready","false")
        call json_member(doc,"status",json_string("success"))
        call json_close(doc,"}")
        call summary%open_staged(request%report_dir//"/summary.json",exclusive_target=.true.)
        call summary%append(doc%text//new_line("a"))
        call summary%seal()
    end subroutine

    ! The WFN and report may be on different filesystems. Only summary.json commits the pair.
    subroutine publish_selection(request, data, mapping, input_hash, problem)
        type(selection_request), intent(in) :: request
        type(stored_wavefunction), intent(in) :: data
        type(orbital_mapping), intent(in) :: mapping
        character(*), intent(in) :: input_hash
        character(:), allocatable, intent(out) :: problem
        type(stream_writer) :: out, summary
        logical :: exists
        integer :: status

        inquire(file=request%output,exist=exists,iostat=status)
        if (status /= 0 .or. exists .or. request%output == request%report_dir) then
            problem = "Output already exists or conflicts with report directory: "//request%output
            return
        end if
        call stage_selection(out, request%output, data, mapping)
        if (out%error%code /= 0) then
            problem = request%output//": "//out%error%message
            return
        end if
        call verify_and_publish()
        if (allocated(problem)) then
            call out%abort()
            call summary%abort()
        end if
    contains
        subroutine verify_and_publish()
            character(64) :: output_hash

            call check_selection(out%staging_path(), data, mapping, problem)
            if (allocated(problem)) return
            if (file_sha256(out%staging_path()//c_null_char,output_hash) /= 0) then
                problem = "Cannot hash staged WFN"
                return
            end if
            if (stream_create_directory(request%report_dir//c_null_char) /= 0) then
                problem = "Cannot create new report directory: "//request%report_dir
                return
            end if
            if (check_target(request%output//c_null_char) /= 0) then
                problem = "Output conflicts with report directory"
                return
            end if
            call write_mapping(request%report_dir//"/mapping.csv", data, mapping, problem)
            if (allocated(problem)) return
            call stage_summary(summary, request, input_hash, output_hash, size(mapping%source), &
                maxval(data%radial%last_grid_index(mapping%source)))
            if (summary%error%code /= 0) then
                problem = "Cannot stage summary.json: "//summary%error%message
                return
            end if
            if (.not. digest_matches(request%input,input_hash)) then
                problem = "Input changed before publication"
                return
            end if
            call out%publish()
            if (out%error%code /= 0) then
                problem = request%output//": "//out%error%message
                return
            end if
            if (.not. digest_matches(request%output,output_hash)) then
                problem = "Published WFN digest mismatch"
                return
            end if
            call summary%publish()
            if (summary%error%code /= 0) problem = "Cannot publish summary.json: "//summary%error%message
        end subroutine
    end subroutine

    logical function digest_matches(path, expected)
        character(*), intent(in) :: path, expected
        character(64) :: digest

        digest_matches = file_sha256(path//c_null_char,digest) == 0
        if (digest_matches) digest_matches = digest == expected
    end function
end module orbital_merge_report
