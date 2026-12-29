! Stored WFN columns have no dependency on the active SCF basis or interpolation grid.
module radial_orbital_mapping
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use cal_constants, only: max_orbitals, max_radial_points, csf_orbital_letters
    use radial_wavefunctions, only: radial_orbital_set, allocate_radial_orbital_set
    use radial_wavefunction_format, only: wavefunction_layout, open_wavefunction_input, read_wavefunction_header, &
        read_orbital_metadata, read_orbital_payload, wavefunction_orbital_count, wavefunction_row_count, &
        stage_radial_orbital_set
    use binary_stream_writer, only: stream_writer
    implicit none (type, external)
    private
    public :: stored_wavefunction, orbital_mapping, load_stored_wavefunction, orbital_label, resolve_mapping, &
        stage_selection, check_selection

    type :: stored_wavefunction
        integer, allocatable :: n(:), kappa(:)
        real(real64), allocatable :: energy(:), grid(:)
        type(radial_orbital_set), allocatable :: radial
    end type

    ! Array position gives the destination slot. Only n may change.
    type :: orbital_mapping
        integer, allocatable :: source(:), target_n(:)
    end type
contains
    function decimal(number) result(text)
        integer, intent(in) :: number
        character(:), allocatable :: text
        character(16) :: buffer
        write(buffer,"(i0)") number
        text = trim(buffer)
    end function

    function orbital_label(n, kappa) result(label)
        integer, intent(in) :: n, kappa
        character(:), allocatable :: label
        integer :: l

        label = ""
        if (kappa < -len(csf_orbital_letters) .or. kappa >= len(csf_orbital_letters) .or. kappa == 0) return
        l = merge(kappa, -kappa-1, kappa > 0)
        if (n <= l) return
        label = decimal(n)//csf_orbital_letters(l+1:l+1)
        if (kappa > 0) label = label//"-"
    end function

    ! Check the exponent without a floating-point operation on a signaling NaN.
    elemental logical function finite(value)
        real(real64), intent(in) :: value
        finite = ibits(transfer(value,0_int64),52,11) /= 2047
    end function

    subroutine load_stored_wavefunction(path, data, problem)
        character(*), intent(in) :: path
        type(stored_wavefunction), intent(out) :: data
        character(:), allocatable, intent(out) :: problem
        type(wavefunction_layout) :: layout
        integer :: unit, status, closed, count, rows, i, last
        character(:), allocatable :: label

        call open_wavefunction_input(unit, path, status)
        if (status /= 0) then
            problem = "Cannot open WFN "//path
            return
        end if
        call read_wavefunction_header(unit, layout, status, problem, [max_orbitals,max_radial_points])
        close(unit, iostat=closed)
        if (status /= 0) return
        if (closed /= 0) then
            problem = "Cannot close WFN "//path
            return
        end if
        count = wavefunction_orbital_count(layout)
        rows = wavefunction_row_count(layout)
        call allocate_radial_orbital_set(data%radial, count, status)
        if (status /= 0) then
            problem = "Cannot allocate WFN columns"
            return
        end if
        allocate(data%n(count), data%kappa(count), data%energy(count), data%grid(rows))
        associate(r => data%radial)
            do i = 1, count
                call read_orbital_metadata(layout, data%n(i), data%kappa(i), data%energy(i), last, status)
                label = orbital_label(data%n(i),data%kappa(i))
                if (status /= 0 .or. label == "") then
                    problem = "Invalid orbital metadata at column "//decimal(i)
                    return
                end if
                if (any(data%n(:i-1) == data%n(i) .and. data%kappa(:i-1) == data%kappa(i))) then
                    problem = "Duplicate input orbital "//label
                    return
                end if
                r%last_grid_index(i) = last
                associate(p => r%large_components(:rows,i), q => r%small_components(:rows,i))
                    call read_orbital_payload(layout, r%origin_parameters(i), p, q, data%grid)
                    if (.not. finite(data%energy(i)) .or. .not. finite(r%origin_parameters(i)) .or. &
                        .not. all(finite(p)) .or. .not. all(finite(q))) then
                        problem = "Nonfinite metadata or P/Q in "//label
                        return
                    end if
                    if (any(abs(p(last+1:)) > 0) .or. any(abs(q(last+1:)) > 0)) then
                        problem = "Nonzero padding in "//label
                        return
                    end if
                end associate
            end do
        end associate
        if (.not. all(finite(data%grid))) then
            problem = "Nonfinite grid"
        else if (abs(data%grid(1)) > 0 .or. any(data%grid(2:) <= data%grid(:rows-1))) then
            problem = "Grid must start at zero and increase strictly"
        end if
    end subroutine

    ! Source labels are matched literally against the canonical keys. For the target,
    ! round-trip the decimal prefix with the source kappa to reject changes of symmetry.
    subroutine resolve_mapping(data, request, mapping, problem)
        type(stored_wavefunction), intent(in) :: data
        character(*), intent(in) :: request
        type(orbital_mapping), intent(out) :: mapping
        character(:), allocatable, intent(out) :: problem
        character(:), allocatable :: item, source, target
        integer :: i, j, first, comma, equals, digits, status, n, kappa, items

        items = 1
        do i = 1, len(request)
            if (request(i:i) == ",") items = items + 1
        end do
        if (items > max_orbitals) then
            problem = "Mapping exceeds orbital capacity"
            return
        end if
        allocate(mapping%source(items),mapping%target_n(items))
        first = 1
        do i = 1, items
            comma = index(request(first:),",") + first - 1
            if (i == items) comma = len(request)+1
            item = request(first:comma-1)
            first = comma+1
            equals = index(item,"=")
            if (equals <= 1 .or. equals >= len(item) .or. index(item," ") /= 0) then
                problem = "Expected source=target at mapping "//decimal(i)
                return
            end if
            source = item(:equals-1)
            target = item(equals+1:)
            do j = 1, size(data%n)
                if (source == orbital_label(data%n(j),data%kappa(j))) exit
            end do
            if (j > size(data%n)) then
                problem = "Missing or invalid source orbital "//source
                return
            end if
            if (any(mapping%source(:i-1) == j)) then
                problem = "Repeated source orbital "//source
                return
            end if
            kappa = data%kappa(j)
            digits = verify(target,"0123456789") - 1
            status = 1
            if (digits > 0 .and. digits <= 10) read(target(:digits),"(i10)",iostat=status) n
            if (status /= 0) then
                problem = "Invalid target orbital "//target
                return
            end if
            if (target /= orbital_label(n,kappa)) then
                problem = "Invalid target or changed kappa in "//item
                return
            end if
            if (any(mapping%target_n(:i-1) == n .and. data%kappa(mapping%source(:i-1)) == kappa)) then
                problem = "Repeated target orbital "//target
                return
            end if
            mapping%source(i) = j
            mapping%target_n(i) = n
        end do
    end subroutine

    subroutine stage_selection(out, path, data, mapping)
        type(stream_writer), intent(out) :: out
        character(*), intent(in) :: path
        type(stored_wavefunction), intent(in) :: data
        type(orbital_mapping), intent(in) :: mapping

        associate(r => data%radial)
            call stage_radial_orbital_set(out, path, size(mapping%source), mapping%target_n, data%kappa, data%energy, &
                r%last_grid_index, r%origin_parameters, r%large_components, r%small_components, &
                data%grid, exclusive_target=.true., source_columns=mapping%source)
        end associate
    end subroutine

    elemental logical function differs(a,b)
        real(real64), intent(in) :: a,b
        differs = transfer(a,0_int64) /= transfer(b,0_int64)
    end function

    subroutine check_selection(path, data, mapping, problem)
        character(*), intent(in) :: path
        type(stored_wavefunction), intent(in) :: data
        type(orbital_mapping), intent(in) :: mapping
        character(:), allocatable, intent(out) :: problem
        type(stored_wavefunction) :: saved
        integer :: i, j, rows, first, last

        call load_stored_wavefunction(path, saved, problem)
        if (allocated(problem)) return
        rows = maxval(data%radial%last_grid_index(mapping%source))
        if (size(saved%n) /= size(mapping%source) .or. size(saved%grid) /= rows) then
            problem = "Readback dimensions differ"
            return
        end if
        first = findloc(differs(data%grid(:rows),saved%grid),.true.,dim=1)
        if (first > 0) then
            problem = "Grid differs at point "//decimal(first)
            return
        end if
        associate(a => data%radial, b => saved%radial)
            do i = 1, size(mapping%source)
                j = mapping%source(i)
                last = a%last_grid_index(j)
                if (saved%n(i) /= mapping%target_n(i) .or. saved%kappa(i) /= data%kappa(j) .or. &
                    b%last_grid_index(i) /= last .or. differs(data%energy(j),saved%energy(i)) .or. &
                    differs(a%origin_parameters(j),b%origin_parameters(i))) then
                    problem = "Readback metadata differs at slot "//decimal(i)
                    return
                end if
                first = findloc(differs(a%large_components(:last,j),b%large_components(:last,i)) .or. &
                    differs(a%small_components(:last,j),b%small_components(:last,i)),.true.,dim=1)
                if (first > 0) then
                    problem = "P/Q differ at slot "//decimal(i)//", point "//decimal(first)
                    return
                end if
            end do
        end associate
    end subroutine
end module radial_orbital_mapping
