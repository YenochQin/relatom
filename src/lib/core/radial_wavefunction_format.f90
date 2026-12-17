! Read and write RAD--WFN streams on little-endian hosts with IEEE binary64 support.
module radial_wavefunction_format
    use input_error_handling, only: fail_file_io
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, file_storage_size, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_support_datatype
    implicit none (type, external)
    private
    public :: wavefunction_layout, write_radial_orbitals, open_wavefunction_input, read_wavefunction_header, &
        read_orbital_metadata, read_orbital_payload, write_radial_orbital_set, wavefunction_orbital_count, &
        wavefunction_row_count

    character(8), parameter :: stream_signature = "RAD--WFN"
    integer, parameter :: header_bytes = 16, orbital_bytes = 32

    type :: wavefunction_layout
        private
        integer(int8), allocatable :: orbital_metadata_bytes(:,:)
        real(real64), allocatable :: radial_columns(:,:)
        integer :: current_orbital_index = 0
    end type
contains
    logical function supports_stream_encoding()
        integer(int8) :: byte_order(4)

        byte_order = transfer(1_int32, byte_order)
        supports_stream_encoding = file_storage_size == 8 .and. ieee_support_datatype(0.0_real64) .and. &
            all(byte_order == [1_int8, 0_int8, 0_int8, 0_int8])
    end function

    subroutine write_radial_orbitals(unit)
        use radial_grid_state, only: radial_grid, radial_point_count
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa, orbital_energy_parameters
        use radial_wavefunctions, only: current_radial_orbitals
        integer, intent(in) :: unit
        call write_radial_orbital_set(unit, orbital_count, orbital_principal_n, orbital_kappa, &
            orbital_energy_parameters, current_radial_orbitals%last_grid_index, current_radial_orbitals%origin_parameters, &
            current_radial_orbitals%large_components, current_radial_orbitals%small_components, radial_grid(:radial_point_count))
    end subroutine

    subroutine write_radial_orbital_set(unit, orbital_count, principal_n, kappa, energies, point_counts, &
            origins, large_components, small_components, grid)
        integer, intent(in) :: unit, orbital_count, principal_n(:), kappa(:), point_counts(:)
        real(real64), intent(in) :: energies(:), origins(:), large_components(:,:), small_components(:,:), grid(:)
        integer :: record_status
        character(512) :: record_message
        integer :: orbital_index, orbital_point_count, maximum_point_count
        integer(int8), allocatable :: orbital_metadata_bytes(:,:)
        real(real64), allocatable :: radial_columns(:,:)

        if (.not. supports_stream_encoding()) error stop "Wavefunction stream requires little-endian IEEE binary64"
        if (orbital_count < 1) error stop "Cannot write an empty wavefunction"
        if (any(point_counts(:orbital_count) < 1)) error stop "Invalid orbital length"
        maximum_point_count = maxval(point_counts(:orbital_count))
        if (maximum_point_count > size(grid)) error stop "Orbital exceeds the radial grid"

        allocate(orbital_metadata_bytes(orbital_bytes,orbital_count), radial_columns(maximum_point_count,2*orbital_count+1))
        ! Store the shared grid, then one P and Q column per orbital, padded with zeros.
        radial_columns = 0.0_real64
        radial_columns(:,1) = grid(:maximum_point_count)
        do orbital_index = 1, orbital_count
            orbital_point_count = point_counts(orbital_index)
            ! Store n, kappa, point count and a reserved zero before the energy and origin coefficient.
            orbital_metadata_bytes(:16,orbital_index) = transfer([int(principal_n(orbital_index),int32), &
                int(kappa(orbital_index),int32), int(orbital_point_count,int32), 0_int32], [0_int8])
            orbital_metadata_bytes(17:,orbital_index) = transfer([energies(orbital_index), origins(orbital_index)], [0_int8])
            radial_columns(:orbital_point_count,2*orbital_index) = large_components(:orbital_point_count,orbital_index)
            radial_columns(:orbital_point_count,2*orbital_index+1) = small_components(:orbital_point_count,orbital_index)
        end do
        ! Byte arrays keep the wire encoding independent of unformatted I/O conversion settings.
        write(unit, iostat=record_status, iomsg=record_message) stream_signature, transfer(int([orbital_count, &
            maximum_point_count],int32), [0_int8]), &
            orbital_metadata_bytes, transfer(radial_columns, [0_int8])
        if (record_status /= 0) &
            call fail_file_io("Writing RAD--WFN stream", record_status, record_message)
    end subroutine

    subroutine open_wavefunction_input(unit, path, status)
        integer, intent(out) :: unit, status
        character(*), intent(in) :: path
        unit = -1
        open(newunit=unit, file=path, status="old", action="read", form="unformatted", access="stream", iostat=status)
    end subroutine

    ! A nonzero status rejects the stream. The optional message names the failed check.
    subroutine read_wavefunction_header(unit, layout, status, message)
        integer, intent(in) :: unit
        type(wavefunction_layout), intent(out) :: layout
        integer, intent(out) :: status
        character(:), allocatable, intent(out), optional :: message
        character(:), allocatable :: failure

        call scan_wavefunction_stream(unit, layout, status, failure)
        if (present(message) .and. allocated(failure)) message = failure
    end subroutine

    subroutine scan_wavefunction_stream(unit, layout, status, failure)
        integer, intent(in) :: unit
        type(wavefunction_layout), intent(inout) :: layout
        integer, intent(out) :: status
        character(:), allocatable, intent(out) :: failure
        character(8) :: file_signature
        integer(int8) :: packed_dimensions(8)
        integer(int32) :: dimensions(2)
        integer :: row_point_count, file_orbital_count, radial_column_count
        integer(int64) :: file_bytes, radial_bytes, channel_row_bytes
        integer(int8), allocatable :: packed_radial_bytes(:)

        status = 1
        if (.not. supports_stream_encoding()) then
            failure = "Wavefunction stream requires little-endian IEEE binary64"
            return
        end if
        read(unit, iostat=status) file_signature, packed_dimensions
        if (status /= 0) then
            failure = "Cannot read the RAD--WFN header"
            return
        end if
        dimensions = transfer(packed_dimensions, dimensions)
        file_orbital_count = dimensions(1)
        row_point_count = dimensions(2)
        status = 1
        if (file_signature /= stream_signature) then
            failure = "Expected RAD--WFN signature"
            return
        end if
        if (min(file_orbital_count,row_point_count) < 1 .or. file_orbital_count > (huge(0)-1)/2) then
            failure = "Invalid RAD--WFN orbital or grid point count"
            return
        end if

        inquire(unit=unit, size=file_bytes, iostat=status)
        if (status /= 0) then
            failure = "Cannot determine the RAD--WFN stream size"
            return
        end if
        radial_column_count = 2*file_orbital_count+1
        radial_bytes = file_bytes - header_bytes - int(orbital_bytes,int64)*file_orbital_count
        channel_row_bytes = 8_int64*radial_column_count
        status = 1
        if (radial_bytes < 0 .or. radial_bytes/channel_row_bytes /= row_point_count .or. &
            mod(radial_bytes,channel_row_bytes) /= 0) then
            failure = "RAD--WFN stream length disagrees with its header"
            return
        end if

        allocate(layout%orbital_metadata_bytes(orbital_bytes,file_orbital_count), layout%radial_columns(row_point_count, &
            radial_column_count), packed_radial_bytes(radial_bytes), stat=status)
        if (status /= 0) then
            failure = "Cannot allocate the RAD--WFN payload"
            return
        end if
        read(unit, iostat=status) layout%orbital_metadata_bytes, packed_radial_bytes
        if (status /= 0) then
            failure = "Cannot read the RAD--WFN payload"
            return
        end if
        layout%radial_columns = reshape(transfer(packed_radial_bytes, [0.0_real64]), [row_point_count,radial_column_count])
    end subroutine scan_wavefunction_stream

    ! Report the stored orbital count after a successful header read.
    pure integer function wavefunction_orbital_count(layout)
        type(wavefunction_layout), intent(in) :: layout

        wavefunction_orbital_count = 0
        if (allocated(layout%orbital_metadata_bytes)) wavefunction_orbital_count = size(layout%orbital_metadata_bytes,2)
    end function

    ! Report the stored grid rows, including the zero padding after shorter orbitals.
    pure integer function wavefunction_row_count(layout)
        type(wavefunction_layout), intent(in) :: layout

        wavefunction_row_count = 0
        if (allocated(layout%radial_columns)) wavefunction_row_count = size(layout%radial_columns,1)
    end function

    subroutine read_orbital_metadata(layout, n, kappa, energy, points, status)
        type(wavefunction_layout), intent(inout) :: layout
        integer, intent(out) :: n, kappa, points, status
        real(real64), intent(out) :: energy
        integer(int32) :: integer_metadata(4)

        ! Advance the shared metadata/payload cursor by one orbital.
        status = iostat_end
        if (layout%current_orbital_index == size(layout%orbital_metadata_bytes,2)) return
        layout%current_orbital_index = layout%current_orbital_index+1
        integer_metadata = transfer(layout%orbital_metadata_bytes(:16,layout%current_orbital_index), integer_metadata)
        n = integer_metadata(1)
        kappa = integer_metadata(2)
        points = integer_metadata(3)
        energy = transfer(layout%orbital_metadata_bytes(17:24,layout%current_orbital_index), energy)
        status = 1
        if (n < 1 .or. kappa == 0 .or. points < 1 .or. points > size(layout%radial_columns,1) .or. integer_metadata(4) /= 0) return
        status = 0
    end subroutine

    subroutine read_orbital_payload(layout, origin, large_component, small_component, radii)
        type(wavefunction_layout), intent(in) :: layout
        real(real64), intent(out) :: origin, large_component(:), small_component(:), radii(:)
        integer :: requested_point_count, orbital_index

        requested_point_count = size(radii)
        orbital_index = layout%current_orbital_index
        origin = transfer(layout%orbital_metadata_bytes(25:32,orbital_index), origin)
        radii = layout%radial_columns(:requested_point_count,1)
        large_component = layout%radial_columns(:requested_point_count,2*orbital_index)
        small_component = layout%radial_columns(:requested_point_count,2*orbital_index+1)
    end subroutine

end module radial_wavefunction_format
