! File handoff between the biorthogonal transform and radiative transitions.
module biorthogonal_state_files
    use terminal_output, only: write_line
    use, intrinsic :: iso_c_binding, only: c_int, c_null_char
    use, intrinsic :: iso_fortran_env, only: iostat_end, output_unit
    use calculation_state_files, only: state_name_length, state_files, mixing_input_path, files_for_state, orbital_input_path
    use input_error_handling, only: abort_input, fail_input_io
    use run_timer, only: write_run_stage
    use posix_services, only: make_directory
    use state_file_services, only: file_sha256, lock_state_files, unlock_state_files
    implicit none (type, external)
    private

    public :: biorthogonal_pair, files_for_biorthogonal_pair, begin_biorthogonal_output
    public :: complete_biorthogonal_output, validate_biorthogonal_input, release_biorthogonal_lock
    public :: report_pair_inputs

    character(*), parameter :: manifest_signature = "GRASP-BIORTH-1"

    type :: biorthogonal_pair
        character(:), allocatable :: result_directory
        type(state_files) :: transition_files(2), original_files(2)
        character(5), private :: mixing_source_label = ""
        character(64), private :: original_file_digests(4) = ""
        integer(c_int), private :: lock_descriptor = -1
    end type

contains
    subroutine report_pair_inputs(pair, names, include_transformed)
        type(biorthogonal_pair), intent(in) :: pair
        character(*), intent(in) :: names(2)
        logical, intent(in) :: include_transformed
        character(7), parameter :: roles(2) = [character(7) :: "Initial", "Final"]
        character(20) :: label
        integer :: side

        call write_run_stage("Input")
        do side = 1, 2
            call write_line(output_unit, "  "//trim(roles(side))//" state: "//names(side))
            associate (files => pair%original_files(side))
                label = trim(roles(side))//" CSF file"
                call write_line(output_unit, "  "//label//files%descriptors)
                label = trim(roles(side))//" CSF header"
                call write_line(output_unit, "  "//label//files%header)
                call write_line(output_unit, "    "//files%orbitals)
                call write_line(output_unit, "    "//files%mixing)
            end associate
        end do
        if (include_transformed .and. allocated(pair%result_directory)) then
            call write_line(output_unit, "  Biorthogonal manifest: "//pair%result_directory//"/manifest")
            do side = 1, 2
                call write_line(output_unit, "    "//pair%transition_files(side)%orbitals)
                call write_line(output_unit, "    "//pair%transition_files(side)%mixing)
            end do
        end if
    end subroutine report_pair_inputs

    function files_for_biorthogonal_pair(names, from_ci, startup_directory) result(pair)
        character(*), intent(in) :: names(2), startup_directory
        logical, intent(in) :: from_ci
        type(biorthogonal_pair) :: pair

        character(:), allocatable :: startup_path_prefix, original_state_prefix, transformed_state_prefix
        character(7), parameter :: side_labels(2) = [character(7) :: "initial", "final"]
        integer :: side_index

        startup_path_prefix = trim(startup_directory)//"/"
        pair%mixing_source_label = merge("ci   ", "mcdhf", from_ci)
        do side_index = 1, 2
            original_state_prefix = startup_path_prefix//trim(names(side_index))
            pair%original_files(side_index) = files_for_state(original_state_prefix)
            pair%original_files(side_index)%mixing = mixing_input_path(original_state_prefix, from_ci)
        end do
        if (names(1) == names(2)) then
            pair%transition_files = pair%original_files
            return
        end if

        pair%result_directory = startup_path_prefix//"biorth/"//trim(names(1))//"/"//trim(names(2))//"/"// &
            trim(pair%mixing_source_label)
        do side_index = 1, 2
            transformed_state_prefix = pair%result_directory//"/"//trim(side_labels(side_index))//".biorth"
            pair%transition_files(side_index)%orbitals = orbital_input_path(transformed_state_prefix)
            pair%transition_files(side_index)%mixing = mixing_input_path(transformed_state_prefix, from_ci)
        end do
    end function

    subroutine begin_biorthogonal_output(pair, abort_handler)
        type(biorthogonal_pair), intent(inout) :: pair
        procedure(abort_input), optional :: abort_handler

        character(:), allocatable :: manifest_path
        integer :: manifest_unit, io_status
        logical :: manifest_exists

        call make_directory(pair%result_directory, io_status)
        if (io_status /= 0) call fail_input_io(io_status, -1, "Cannot create "//pair%result_directory, abort_handler)
        pair%lock_descriptor = lock_state_files(pair%result_directory//"/.lock"//c_null_char, 1_c_int)
        if (pair%lock_descriptor < 0) call fail_input_io(0, -1, "Cannot lock "//pair%result_directory, abort_handler)
        manifest_path = pair%result_directory//"/manifest"
        inquire(file=manifest_path, exist=manifest_exists)
        if (manifest_exists) then
            open(newunit=manifest_unit, file=manifest_path, status="old", iostat=io_status, &
                action="read")
            if (io_status /= 0) call fail_input_io(io_status, -1, "Cannot open "//manifest_path, abort_handler)
            close(manifest_unit, status="delete", iostat=io_status)
            if (io_status /= 0) call fail_input_io(io_status, manifest_unit, "Cannot remove "//manifest_path, abort_handler)
        end if
        call pair_digests(pair%original_files, pair%original_file_digests, abort_handler)
    end subroutine

    subroutine complete_biorthogonal_output(pair, names, basis_ids, abort_handler)
        type(biorthogonal_pair), intent(inout) :: pair
        character(*), intent(in) :: names(2), basis_ids(2)
        procedure(abort_input), optional :: abort_handler

        character(64) :: transformed_file_digests(4)
        character(:), allocatable :: manifest_path
        integer :: manifest_unit, manifest_io_status

        call pair_digests(pair%transition_files, transformed_file_digests, abort_handler)
        manifest_path = pair%result_directory//"/manifest"
        open(newunit=manifest_unit, file=manifest_path, status="new", action="write", iostat=manifest_io_status)
        if (manifest_io_status /= 0) call fail_input_io(manifest_io_status, -1, "Cannot create "//manifest_path, abort_handler)
        write(manifest_unit, "(a)", iostat=manifest_io_status) manifest_signature, trim(names(1)), trim(names(2)), &
            trim(pair%mixing_source_label), basis_ids, &
            pair%original_file_digests, transformed_file_digests
        if (manifest_io_status /= 0) call fail_input_io(manifest_io_status, manifest_unit, "Cannot write "//manifest_path, &
            abort_handler)
        close(manifest_unit, iostat=manifest_io_status)
        if (manifest_io_status /= 0) call fail_input_io(manifest_io_status, manifest_unit, "Cannot complete "//manifest_path, &
            abort_handler)
        call write_run_stage("Output")
        call write_line(output_unit, "Biorthogonal result directory: "//pair%result_directory)
        call release_biorthogonal_lock(pair)
    end subroutine

    subroutine validate_biorthogonal_input(pair, names, basis_ids, abort_handler)
        type(biorthogonal_pair), intent(inout) :: pair
        character(*), intent(in) :: names(2), basis_ids(2)
        procedure(abort_input), optional :: abort_handler

        character(:), allocatable :: manifest_path, transform_hint
        character(64) :: saved_signature, saved_mixing_source, saved_basis_ids(2)
        character(state_name_length+1) :: saved_names(2)
        character(64) :: saved_original_digests(4), saved_transformed_digests(4), current_file_digests(4)
        integer :: manifest_unit, manifest_io_status, trailing_read_status

        if (.not. allocated(pair%result_directory)) return
        manifest_path = pair%result_directory//"/manifest"
        transform_hint = ". Run biorthtransform or biorthtransform_mpi for this ordered pair and mixing source."
        pair%lock_descriptor = lock_state_files(pair%result_directory//"/.lock"//c_null_char, 0_c_int)
        if (pair%lock_descriptor < 0) call fail_input_io(0, -1, "Cannot lock biorthogonal results at "//pair%result_directory &
            //transform_hint, abort_handler)
        open(newunit=manifest_unit, file=manifest_path, status="old", action="read", iostat=manifest_io_status)
        if (manifest_io_status /= 0) call fail_input_io(manifest_io_status, -1, "Missing biorthogonal manifest "// &
            manifest_path//transform_hint, abort_handler)
        read(manifest_unit, "(a)", iostat=manifest_io_status) saved_signature, saved_names, saved_mixing_source, &
            saved_basis_ids, saved_original_digests, saved_transformed_digests
        if (manifest_io_status == 0) then
            read(manifest_unit, "(a)", iostat=trailing_read_status)
            if (trailing_read_status /= iostat_end) manifest_io_status = 1
        end if
        close(manifest_unit)
        if (manifest_io_status /= 0) &
            call fail_input_io(manifest_io_status, -1, "Invalid biorthogonal manifest "//manifest_path//transform_hint, &
                abort_handler)
        if (saved_signature /= manifest_signature .or. any(saved_names /= names) .or. &
            saved_mixing_source /= pair%mixing_source_label .or. &
            any(saved_basis_ids /= basis_ids)) &
            call fail_input_io(0, -1, "Invalid biorthogonal manifest "//manifest_path//transform_hint, abort_handler)
        call pair_digests(pair%original_files, current_file_digests, abort_handler)
        if (any(saved_original_digests /= current_file_digests)) &
            call fail_input_io(0, -1, "Biorthogonal input digest mismatch at "//manifest_path//transform_hint, abort_handler)
        call pair_digests(pair%transition_files, current_file_digests, abort_handler)
        if (any(saved_transformed_digests /= current_file_digests)) &
            call fail_input_io(0, -1, "Biorthogonal output digest mismatch at "//manifest_path//transform_hint, abort_handler)
    end subroutine

    subroutine pair_digests(paths, digests, abort_handler)
        type(state_files), intent(in) :: paths(2)
        character(64), intent(out) :: digests(4)
        procedure(abort_input), optional :: abort_handler

        integer :: side_index

        do side_index = 1, 2
            if (file_sha256(paths(side_index)%orbitals//c_null_char, digests(side_index)) /= 0) &
                call fail_input_io(0, -1, "Cannot hash biorthogonal orbital file "//paths(side_index)%orbitals, abort_handler)
            if (file_sha256(paths(side_index)%mixing//c_null_char, digests(2+side_index)) /= 0) &
                call fail_input_io(0, -1, "Cannot hash biorthogonal mixing file "//paths(side_index)%mixing, abort_handler)
        end do
    end subroutine

    subroutine release_biorthogonal_lock(pair)
        type(biorthogonal_pair), intent(inout) :: pair

        if (pair%lock_descriptor < 0) return
        call unlock_state_files(pair%lock_descriptor)
        pair%lock_descriptor = -1
    end subroutine
end module biorthogonal_state_files
