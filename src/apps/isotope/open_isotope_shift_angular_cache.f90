! Open or validate cached angular coefficients for the isotope-shift calculation.
module open_isotope_shift_angular_cache_interface
    use, intrinsic :: iso_fortran_env, only: int64
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use debug_output_settings, only: matrix_element_screening_cutoff
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)

    ! Module interface
    private
    public :: open_isotope_shift_angular_cache, finish_angular_cache, isotope_shift_cache_path
    character(*), parameter :: cache_suffixes(2) = [".one-body.angular.cache", ".two-body.angular.cache"]
    character(8), parameter :: cache_version = "RISANG01"
contains
    function isotope_shift_cache_path(state_name, operator_kind) result(cache_path)
        character(*), intent(in) :: state_name
        integer, intent(in) :: operator_kind
        character(:), allocatable :: cache_path
        cache_path = trim(state_name)//".isotope"//cache_suffixes(operator_kind)
    end function isotope_shift_cache_path

    subroutine finish_angular_cache(cache_unit, operator_kind)
        integer, intent(in) :: cache_unit, operator_kind

        ! Keep the short end record consumed by the coefficient readers.
        write(cache_unit) -1
        write(cache_unit) cache_version, loaded_csf_basis_id, operator_kind, orbital_index_radix, &
            transfer(matrix_element_screening_cutoff, 0_int64)
    end subroutine finish_angular_cache

    subroutine open_isotope_shift_angular_cache(state_name,cache_available,operator_kind,cache_io_status,cache_unit)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: iostat_end, error_unit, output_unit
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name
        logical, intent(out) :: cache_available
        integer, intent(in)  :: operator_kind
        integer, intent(out) :: cache_io_status
        integer, intent(out) :: cache_unit

        ! Local declarations
        logical :: cache_exists
        integer :: cache_probe_unit, trailer_io_status, end_marker, close_status
        character(:), allocatable :: cache_path
        character(8) :: stored_cache_version
        character(64) :: stored_basis_id
        integer :: stored_operator_kind, stored_orbital_radix
        integer(int64) :: stored_cutoff_bits
        character :: probe_byte

        cache_available = .false.
        cache_unit = -1
        cache_io_status = 0
        if (operator_kind < 1 .or. operator_kind > 2) then
            cache_io_status = 1
            return
        end if
        cache_path = isotope_shift_cache_path(state_name, operator_kind)
        inquire(file=cache_path, exist=cache_exists, iostat=cache_io_status)
        if (cache_io_status /= 0) return
        if (.not. cache_exists) then
            cache_path = trim(state_name)//".ris4"//cache_suffixes(operator_kind)
            inquire(file=cache_path, exist=cache_exists, iostat=cache_io_status)
            if (cache_io_status /= 0) return
        end if
        if (.not.cache_exists) then
            if (operator_kind==1) write (output_unit, *)  " One-body angular file not available"
            if (operator_kind==2) write (output_unit, *)  " Two-body angular file not available"
            cache_available = .false.
            return
        end if
        ! Missing/incomplete optional caches may be recomputed. Access and
        ! positioning failures on an otherwise usable cache are fatal to callers.
        ! Check raw readability separately from sequential-record decoding so an
        ! OS read error is not mistaken for an incomplete record (e.g. a directory).
        open(newunit=cache_probe_unit,file=trim(cache_path),status="OLD",action="READ", &
            access="STREAM",form="UNFORMATTED",iostat=cache_io_status)
        if (cache_io_status /= 0) return
        read(cache_probe_unit,iostat=cache_io_status) probe_byte
        if (cache_io_status == iostat_end) cache_io_status = 0
        close(unit=cache_probe_unit,iostat=close_status)
        if (close_status /= 0 .and. cache_io_status == 0) cache_io_status = close_status
        if (cache_io_status /= 0) return
        open(newunit=cache_unit,file=trim(cache_path),status="OLD",action="READ", &
            position="APPEND",form="UNFORMATTED",iostat=cache_io_status)
        if (cache_io_status /= 0) return
        backspace(unit=cache_unit,iostat=trailer_io_status)
        if (trailer_io_status == 0) then
            read(cache_unit,iostat=trailer_io_status) stored_cache_version, stored_basis_id, stored_operator_kind, &
                & stored_orbital_radix, stored_cutoff_bits
            if (trailer_io_status == 0) cache_available = stored_cache_version == cache_version .and. stored_basis_id == &
                & loaded_csf_basis_id .and. &
                stored_operator_kind == operator_kind .and. stored_orbital_radix == orbital_index_radix .and. &
                stored_cutoff_bits == transfer(matrix_element_screening_cutoff, 0_int64)
            if (cache_available) then
                backspace(cache_unit,iostat=trailer_io_status)
                if (trailer_io_status == 0) backspace(cache_unit,iostat=trailer_io_status)
                if (trailer_io_status == 0) read(cache_unit,iostat=trailer_io_status) end_marker
                cache_available = .false.
                if (trailer_io_status == 0) cache_available = end_marker == -1
            end if
        end if
        if (cache_available) then
            rewind(unit=cache_unit,iostat=cache_io_status)
            if (cache_io_status == 0) then
                if (operator_kind==1) write (output_unit, *)  " One-body angular file available"
                if (operator_kind==2) write (output_unit, *)  " Two-body angular file available"
                return
            end if
        end if
        cache_available = .false.
        close(unit=cache_unit,iostat=close_status)
        if (close_status /= 0 .and. cache_io_status == 0) cache_io_status = close_status
        if (cache_io_status /= 0) return
        cache_unit = -1
        write (error_unit, *)  " Angular file incomplete or incompatible: ", trim(cache_path), "; iostat=", trailer_io_status
        return
    end subroutine open_isotope_shift_angular_cache
end module open_isotope_shift_angular_cache_interface
