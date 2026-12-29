! Keep projection order independent of the final header's interleaving of symmetries.
module orbital_merge_validation
    use iso_fortran_env, only: int64, real64
    use iso_c_binding, only: c_null_char
    use cal_constants, only: max_orbitals
    use posix_services, only: stream_file_identity
    use state_file_services, only: file_sha256
    use radial_header_table, only: radial_header, read_radial_header
    use radial_grid_identification, only: radial_grid_match, identify_default_radial_grid
    use radial_wavefunctions, only: allocate_radial_orbital_set
    use radial_orbital_mapping, only: stored_wavefunction, orbital_mapping, load_stored_wavefunction, &
        resolve_mapping, orbital_label
    use wfn_merge_command, only: merge_request
    implicit none (type, external)
    private
    public :: merge_plan, prepare_plan, inputs_unchanged, digest_matches

    type :: file_record
        character(:), allocatable :: path
        character(64) :: digest
        integer(int64) :: identity(2)
    end type
    type :: merge_plan
        type(stored_wavefunction) :: data
        type(orbital_mapping) :: output
        type(radial_header) :: header
        type(radial_grid_match) :: grid
        type(file_record), allocatable :: files(:)
        integer, allocatable :: group(:), column(:), source_n(:)
        integer :: protected_count = 0
        logical :: calibrated = .false.
    end type
contains
    subroutine record_file(file, path, problem)
        type(file_record), intent(out) :: file
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: problem

        file%path = path
        if (stream_file_identity(path//c_null_char,file%identity) /= 0) then
            problem = "Expected a regular input file: "//path
        else if (file_sha256(path//c_null_char,file%digest) /= 0) then
            problem = "Cannot hash input: "//path
        end if
    end subroutine

    logical function digest_matches(path, expected)
        character(*), intent(in) :: path, expected
        character(64) :: digest

        digest_matches = file_sha256(path//c_null_char,digest) == 0
        if (digest_matches) digest_matches = digest == expected
    end function

    logical function inputs_unchanged(plan)
        type(merge_plan), intent(in) :: plan
        integer :: i
        integer(int64) :: identity(2)

        inputs_unchanged = .false.
        do i = 0, ubound(plan%files,1)
            associate(file => plan%files(i))
                if (stream_file_identity(file%path//c_null_char,identity) /= 0) return
                if (any(identity /= file%identity)) return
                if (.not. digest_matches(file%path,file%digest)) return
            end associate
        end do
        inputs_unchanged = .true.
    end function

    subroutine prepare_plan(request, plan, problem)
        type(merge_request), intent(in) :: request
        type(merge_plan), intent(out) :: plan
        character(:), allocatable, intent(out) :: problem
        type(stored_wavefunction) :: source
        type(orbital_mapping) :: mapping
        integer :: groups, total, i, j, g, used, status

        groups = size(request%sources)
        allocate(plan%files(0:groups+merge(1,0,allocated(request%header))))
        call record_file(plan%files(0),request%input,problem)
        if (allocated(problem)) return
        if (request%mode == "select") then
            call load_stored_wavefunction(request%input,plan%data,problem)
            if (.not. allocated(problem)) call resolve_mapping(plan%data,request%mapping,plan%output,problem)
            return
        end if
        call load_stored_wavefunction(request%input,source,problem)
        if (allocated(problem)) return
        plan%protected_count = size(source%n)
        total = plan%protected_count + groups
        do g = 1, groups
            associate(map => request%sources(g)%mapping)
                do i = 1, len(map)
                    if (map(i:i) == ",") total = total+1
                end do
            end associate
        end do
        if (total > max_orbitals) then
            problem = "Merged basis exceeds orbital capacity"
            return
        end if
        allocate(plan%group(total),plan%column(total),plan%source_n(total))
        allocate(plan%data%n(total),plan%data%kappa(total),plan%data%energy(total))
        call allocate_radial_orbital_set(plan%data%radial,total,status)
        if (status /= 0) then
            problem = "Cannot allocate merged radial basis"
            return
        end if
        used = 0
        do g = 0, groups
            if (g == 0) then
                mapping%source = [(i,i=1,plan%protected_count)]
                mapping%target_n = source%n
            else
                associate(input => request%sources(g))
                    call record_file(plan%files(g),input%path,problem)
                    if (allocated(problem)) return
                    call load_stored_wavefunction(input%path,source,problem)
                    if (allocated(problem)) return
                    call resolve_mapping(source,input%mapping,mapping,problem)
                    if (allocated(problem)) return
                end associate
            end if
            call validate_grid(plan,source,problem)
            if (allocated(problem)) return
            do i = 1, size(mapping%source)
                j = mapping%source(i)
                call append_column(plan,source,g,j,mapping%target_n(i),used,problem)
                if (allocated(problem)) return
            end do
        end do
        ! These are the grid lengths of the calibration fixtures, not array capacities.
        plan%calibrated = (plan%grid%family == "default_finite_nucleus" .and. plan%grid%radial_point_count == 590) &
            .or. (plan%grid%family == "default_point_nucleus" .and. plan%grid%radial_point_count == 220)
        plan%output%source = [(i,i=1,total)]
        plan%output%target_n = plan%data%n
        if (allocated(request%header)) then
            call record_file(plan%files(groups+1),request%header,problem)
            if (allocated(problem)) return
            call read_radial_header(request%header,plan%header,problem)
            if (allocated(problem)) return
            call check_order(plan,problem)
        end if
    end subroutine

    subroutine validate_grid(plan, source, problem)
        type(merge_plan), intent(inout) :: plan
        type(stored_wavefunction), intent(in) :: source
        character(:), allocatable, intent(out) :: problem
        integer :: n

        if (size(source%grid) < 2) then
            problem = "Insufficient grid for projection"
            return
        end if
        if (source%grid(2) < tiny(1.0_real64)) then
            problem = "Unresolvable grid scale"
            return
        end if
        if (allocated(plan%data%grid)) then
            n = min(size(plan%data%grid),size(source%grid))
            if (any(transfer(plan%data%grid(:n),[0_int64]) /= transfer(source%grid(:n),[0_int64]))) then
                problem = "Grid prefix differs from base"
                return
            end if
            if (size(source%grid) <= size(plan%data%grid)) return
        end if
        call identify_default_radial_grid(source%grid,plan%grid)
        if (.not. plan%grid%verified) then
            problem = "Unknown production grid: "//plan%grid%reason
            return
        end if
        plan%data%grid = source%grid
    end subroutine

    subroutine append_column(plan, source, group, j, n, used, problem)
        type(merge_plan), intent(inout) :: plan
        type(stored_wavefunction), intent(in) :: source
        integer, intent(in) :: group, j, n
        integer, intent(inout) :: used
        character(:), allocatable, intent(out) :: problem
        integer :: i

        do i = 1, used
            if (plan%data%n(i) == n .and. plan%data%kappa(i) == source%kappa(j)) then
                problem = "Target collision: "//orbital_label(n,source%kappa(j))
                return
            end if
            if (plan%column(i) /= j) cycle
            if (all(plan%files(plan%group(i))%identity == plan%files(group)%identity)) then
                problem = "Repeated input column: "//orbital_label(source%n(j),source%kappa(j))
                return
            end if
        end do
        used = used+1
        plan%group(used) = group
        plan%column(used) = j
        plan%source_n(used) = source%n(j)
        plan%data%n(used) = n
        plan%data%kappa(used) = source%kappa(j)
        plan%data%energy(used) = source%energy(j)
        associate(a => plan%data%radial, b => source%radial)
            a%origin_parameters(used) = b%origin_parameters(j)
            a%last_grid_index(used) = b%last_grid_index(j)
            a%large_components(:,used) = b%large_components(:,j)
            a%small_components(:,used) = b%small_components(:,j)
        end associate
    end subroutine

    subroutine check_order(plan,problem)
        type(merge_plan), intent(inout) :: plan
        character(:), allocatable, intent(out) :: problem
        logical :: used(size(plan%group))
        integer :: i,j

        used = .false.
        associate(h => plan%header, data => plan%data)
            if (h%count /= size(data%n)) then
                problem = "Header count disagrees with requested union"
                return
            end if
            if (h%electrons > sum(2*abs(data%kappa(:plan%protected_count)))) then
                problem = "Header electron_count exceeds protected basis capacity"
                return
            end if
            do i = 1, h%count
                ! A symmetry's next unused entry is the only allowed one.
                j = findloc(.not. used .and. data%kappa == h%kappa(i),.true.,dim=1)
                if (j == 0) then
                    problem = "Unexpected header symmetry"
                    return
                end if
                if (data%n(j) /= h%n(i) .or. (i <= h%core_count .and. plan%group(j) /= 0)) then
                    problem = "Header key, order or closed-core conflict: "//orbital_label(h%n(i),h%kappa(i))
                    return
                end if
                used(j) = .true.
                plan%output%source(i) = j
                plan%output%target_n(i) = h%n(i)
            end do
        end associate
    end subroutine
end module orbital_merge_validation
