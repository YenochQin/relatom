! A successful merge seals its summary and the inputs needed at the CI handoff.
! The V3 reader checks both directions of the header/Parquet binding.
module orbital_handoff
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer
    use posix_services, only: stream_stored_size
    use state_file_services, only: file_sha256
    use csf_descriptor_reader, only: descriptor_source, open_descriptor_source, close_descriptor_source
    use radial_orbital_mapping, only: stored_wavefunction, load_stored_wavefunction
    use wfn_merge_command, only: merge_request
    use orbital_merge_validation, only: digest_matches
    implicit none (type, external)
    private
    public :: write_handoff, verify_handoff
    character(*), parameter :: receipt = "/handoff.sha256"
contains
    subroutine manifest(directory,summary,wfn_hash,header_hash,text,problem)
        character(*), intent(in) :: directory,summary,wfn_hash,header_hash
        character(:), allocatable, intent(out) :: text,problem
        character(24), parameter :: reports(*) = [character(24) :: "summary.json","mapping.csv","projection.csv", &
            "overlaps.csv","rank.csv","orbitals.csv","readback.csv","readback_pairs.csv"]
        character(:), allocatable :: path
        character(64) :: hash
        integer(int64) :: bytes
        integer :: i

        text = "wfn-merge v1 serial-readback passed"//new_line("a")//wfn_hash//"  WFN"//new_line("a")// &
            header_hash//"  header"//new_line("a")
        do i = 1,size(reports)
            path = directory//"/"//trim(reports(i))
            if (i == 1) path = summary
            if (stream_stored_size(path//c_null_char,bytes) /= 0) then
                problem = "Missing report: "//path
                return
            end if
            if (file_sha256(path//c_null_char,hash) /= 0) then
                problem = "Cannot hash report: "//path
                return
            end if
            text = text//hash//"  "//trim(reports(i))//new_line("a")
        end do
    end subroutine

    subroutine write_handoff(directory,summary,wfn_hash,header_hash,problem)
        character(*), intent(in) :: directory,summary,wfn_hash,header_hash
        character(:), allocatable, intent(out) :: problem
        character(:), allocatable :: text
        type(stream_writer) :: out

        call manifest(directory,summary,wfn_hash,header_hash,text,problem)
        if (allocated(problem)) return
        call out%open_staged(directory//receipt,exclusive_target=.true.)
        call out%append(text)
        call out%finish_and_publish()
        if (out%error%code /= 0) problem = "Cannot publish handoff: "//out%error%message
    end subroutine

    subroutine verify_handoff(request,problem)
        type(merge_request), intent(in) :: request
        character(:), allocatable, intent(out) :: problem
        type(descriptor_source) :: source
        type(stored_wavefunction) :: data
        character(:), allocatable :: text,path,expected
        character(64) :: wfn_hash,header_hash
        integer(int64) :: bytes
        integer :: unit,status,closed

        status = stream_stored_size(request%input//c_null_char,bytes)
        if (status==0) status = stream_stored_size(request%header//c_null_char,bytes)
        if (status==0) status = stream_stored_size(request%descriptor//c_null_char,bytes)
        if (status/=0) then
            problem = "Expected regular WFN, header and descriptor files"
            return
        end if
        status = file_sha256(request%input//c_null_char,wfn_hash)
        if (status==0) status = file_sha256(request%header//c_null_char,header_hash)
        if (status/=0) then
            problem = "Cannot hash WFN or header"
            return
        end if
        call manifest(request%report_dir,request%report_dir//"/summary.json",wfn_hash,header_hash,expected,problem)
        if (allocated(problem)) return
        path = request%report_dir//receipt
        status = stream_stored_size(path//c_null_char,bytes)
        if (status /= 0) then
            problem = "Missing merge handoff"
            return
        end if
        if (bytes /= len(expected)) then
            problem = "Missing or incomplete merge handoff"
            return
        end if
        allocate(character(len(expected)) :: text)
        open(newunit=unit,file=path,status="old",action="read",access="stream",form="unformatted",iostat=status)
        if (status /= 0) then
            problem = "Cannot open merge handoff"
            return
        end if
        read(unit,iostat=status) text
        close(unit,iostat=closed)
        if (status /= 0 .or. closed /= 0) then
            problem = "Cannot read merge handoff"
            return
        end if
        if (text /= expected) then
            problem = "Stale or inconsistent merge handoff"
            return
        end if
        call load_stored_wavefunction(request%input,data,problem)
        if (allocated(problem)) return
        call open_descriptor_source(source,request%descriptor,huge(0),request%header,status)
        if (status /= 0) then
            problem = "V3 descriptor/header binding failed"
            return
        end if
        if (source%orbital_count /= size(data%n)) then
            problem = "Descriptor orbital count differs from WFN"
        else if (any(source%principal_numbers /= data%n) .or. any(source%relativistic_kappas /= data%kappa)) then
            problem = "Descriptor orbital order differs from WFN"
        else
            block
                logical :: unchanged
                unchanged = digest_matches(request%input,wfn_hash)
                if (unchanged) unchanged = digest_matches(request%header,header_hash)
                if (unchanged) unchanged = digest_matches(request%descriptor,source%basis_id)
                if (.not.unchanged) problem = "Handoff input changed during verification"
            end block
        end if
        call close_descriptor_source(source)
    end subroutine
end module orbital_handoff
