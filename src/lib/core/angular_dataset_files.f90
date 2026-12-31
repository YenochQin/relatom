! Dataset envelope shared by the LBL producer and the solver reader.
module angular_dataset_files
    use iso_fortran_env, only: int64, real64
    use angular_sparse_storage
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix, max_orbitals
    implicit none (type, external)
    private
    public :: angular_file, angular_threshold, decode_mcp_label
    real(real64), parameter :: angular_threshold = 1.0e-10_real64

    type :: angular_file
        type(angular_sparse_file) :: file
        character(64) :: basis_id = ''
    contains
        procedure :: open => open_dataset
        procedure :: close => close_dataset
    end type
contains
    subroutine open_dataset(self, path, rank, ranks, maximum_blocks)
        class(angular_file), intent(inout) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: rank, ranks, maximum_blocks
        character(512) :: message
        integer :: status
        if (self%file%unit/=-1) call self%close()
        call open_angular_sparse_file(path,self%file,status,message)
        if (status /= 0) call fail_file_io("Error [Input] Open "//path,status,message)
        associate(h=>self%file%header)
            if (h%rank /= rank .or. h%rank_count /= ranks .or. h%orbital_radix /= orbital_index_radix .or. &
                h%block_count > maximum_blocks .or. h%orbital_count > max_orbitals .or. &
                h%csf_count >= huge(0) .or. h%electron_count > huge(0) .or. h%max_multipole_rank > 67 .or. &
                transfer(h%cutoff,0_int64) /= transfer(angular_threshold,0_int64)) &
                call fail_file_io("Error [Input] Open "//path,0,"Incompatible rank, dimensions, radix or cutoff")
            self%basis_id = h%basis_sha256
        end associate
    end subroutine

    subroutine close_dataset(self)
        class(angular_file), intent(inout) :: self
        integer :: status
        character(512) :: message
        call close_angular_sparse_file(self%file,status,message)
        if (status /= 0) call fail_file_io("Close angular dataset",status,message)
    end subroutine
    pure subroutine decode_mcp_label(label, one_electron, orbitals)
        integer, intent(in) :: label
        logical, intent(in) :: one_electron
        integer, intent(out) :: orbitals(4)
        integer :: remaining_label_digits
        if (one_electron) then
            orbitals(1:2) = [mod(label,orbital_index_radix),label/orbital_index_radix]
            orbitals(3:4) = orbitals(1:2)
        else
            remaining_label_digits = label/orbital_index_radix
            orbitals(4) = mod(label,orbital_index_radix)
            orbitals(2) = mod(remaining_label_digits,orbital_index_radix)
            remaining_label_digits = remaining_label_digits/orbital_index_radix
            orbitals(3) = mod(remaining_label_digits,orbital_index_radix)
            orbitals(1) = remaining_label_digits/orbital_index_radix
        end if
    end subroutine decode_mcp_label
end module angular_dataset_files
