! Read and write RAD--WFN streams on little-endian hosts with IEEE binary64 support.
module radial_wavefunction_format
    use input_error_handling, only: fail_file_io
    use binary_stream_codec, only: supported_encoding, little_endian
    use binary_stream_writer, only: stream_writer, require_stream
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, iostat_end
    implicit none (type, external)
    private
    public :: stage_radial_orbital_set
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
    subroutine write_radial_orbitals(path,exclusive_target)
        use radial_grid_state, only: radial_grid, radial_point_count
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa, orbital_energy_parameters
        use radial_wavefunctions, only: current_radial_orbitals
        character(*), intent(in) :: path
        logical, optional, intent(in) :: exclusive_target
        call write_radial_orbital_set(path, orbital_count, orbital_principal_n, orbital_kappa, &
            orbital_energy_parameters, current_radial_orbitals%last_grid_index, current_radial_orbitals%origin_parameters, &
            current_radial_orbitals%large_components, current_radial_orbitals%small_components, &
            radial_grid(:radial_point_count),exclusive_target)
    end subroutine

    subroutine write_radial_orbital_set(path, orbital_count, principal_n, kappa, energies, point_counts, &
            origins, large_components, small_components, grid, exclusive_target)
        character(*), intent(in) :: path
        logical, optional, intent(in) :: exclusive_target
        integer, intent(in) :: orbital_count, principal_n(:), kappa(:), point_counts(:)
        real(real64), intent(in) :: energies(:), origins(:), large_components(:,:), small_components(:,:), grid(:)
        type(stream_writer) :: out
        call stage_radial_orbital_set(out, path, orbital_count, principal_n, kappa, energies, point_counts, &
            origins, large_components, small_components, grid, exclusive_target)
        call out%publish()
        call require_stream(out)
    end subroutine

    ! Leave the closed stream private for callers that must verify it before publication.
    subroutine stage_radial_orbital_set(out, path, orbital_count, principal_n, kappa, energies, point_counts, &
            origins, large_components, small_components, grid, exclusive_target, source_columns)
        character(*), intent(in) :: path
        logical, optional, intent(in) :: exclusive_target
        integer, intent(in) :: orbital_count, principal_n(:), kappa(:), point_counts(:)
        real(real64), intent(in) :: energies(:), origins(:), large_components(:,:), small_components(:,:), grid(:)
        integer, optional, intent(in) :: source_columns(:)
        type(stream_writer), intent(out) :: out
        integer :: i,j,n,maximum,available
        integer(int64) :: padding

        ! principal_n is in destination order. All other fields share the source column.
        available = min(size(kappa),size(point_counts),size(energies),size(origins), &
            size(large_components,2),size(small_components,2))
        if (orbital_count < 1 .or. orbital_count > min(size(principal_n),available)) &
            call fail_file_io("Write RAD--WFN",1,"Invalid orbital count")
        if (present(source_columns)) then
            if (size(source_columns) /= orbital_count .or. any(source_columns < 1) .or. any(source_columns > available)) &
                call fail_file_io("Write RAD--WFN",1,"Invalid source column")
        end if
        maximum = 0
        do i=1,orbital_count
            j = i
            if (present(source_columns)) j = source_columns(i)
            if (point_counts(j) < 1 .or. point_counts(j) > min(size(grid),size(large_components,1),size(small_components,1))) &
                call fail_file_io("Write RAD--WFN",1,"Invalid radial extent")
            maximum = max(maximum,point_counts(j))
        end do

        call out%open_staged(path,exclusive_target=exclusive_target)
        call out%append(stream_signature)
        call out%append([orbital_count,maximum])
        do i=1,orbital_count
            j = i
            if (present(source_columns)) j = source_columns(i)
            call out%append([principal_n(i),kappa(j),point_counts(j),0])
            call out%append([energies(j),origins(j)])
            if (out%error%code /= 0) return
        end do
        ! Only initialized points participate in the finite check. Never copy
        ! allocation tails, which need not be defined or zero on entry.
        call out%append(grid(:maximum))
        if (out%error%code /= 0) return
        do i=1,orbital_count
            j = i
            if (present(source_columns)) j = source_columns(i)
            n = point_counts(j)
            padding = 8_int64*(maximum-n)
            call out%append(large_components(:n,j))
            call out%zeros(padding)
            call out%append(small_components(:n,j))
            call out%zeros(padding)
            if (out%error%code /= 0) return
        end do
        call out%seal()
    end subroutine

    subroutine open_wavefunction_input(unit, path, status)
        integer, intent(out) :: unit, status
        character(*), intent(in) :: path
        unit = -1
        open(newunit=unit, file=path, status="old", action="read", form="unformatted", access="stream", iostat=status)
    end subroutine

    ! A nonzero status rejects the stream. The optional message names the failed check.
    subroutine read_wavefunction_header(unit, layout, status, message, limits)
        integer, intent(in) :: unit
        integer, optional, intent(in) :: limits(2)
        type(wavefunction_layout), intent(out) :: layout
        integer, intent(out) :: status
        character(:), allocatable, intent(out), optional :: message
        character(:), allocatable :: failure

        call scan_wavefunction_stream(unit, layout, status, failure, limits)
        if (present(message) .and. allocated(failure)) message = failure
    end subroutine

    subroutine scan_wavefunction_stream(unit, layout, status, failure, limits)
        integer, intent(in) :: unit
        integer, optional, intent(in) :: limits(2)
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
        if (.not.little_endian .or. .not.supported_encoding()) then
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

        ! Selection has fixed production capacities. Unbounded readers still inspect foreign grids.
        if (present(limits)) then
            if (any(dimensions > limits)) then
                failure = "RAD--WFN orbital or grid point count exceeds capacity"
                return
            end if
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
