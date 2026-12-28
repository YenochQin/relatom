! Load RMCDHF occupations after validating the descriptor header against the active MCP basis.
module rmcdhf_csf_input
    ! Module dependencies
    use iso_fortran_env, only: int8, int64
    use memory_ledger, only: memory_object
    use calculation_state_files, only: descriptor_path
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use csf_descriptor_reader, only: descriptor_source, open_descriptor_source, close_descriptor_source, &
        descriptor_block_label, read_descriptor_block
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_principal_n, orbital_kappa, orbital_l, orbital_two_j, &
        orbital_symmetry_labels, csf_subshell_occupations
    use atomic_calculation_state, only: electron_count
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use level_symmetry_metadata, only: packed_block_symmetries
    implicit none (type, external)

    ! Module interface
    private
    public :: load_rmcdhf_descriptors, descriptor_path
    type(memory_object), public :: occupation_storage
contains

    subroutine load_rmcdhf_descriptors(state_name, expected_core_count, core_subshell_count, block_labels, &
        status, expected_basis_id, occupations)
        ! Arguments
        use, intrinsic :: iso_fortran_env, only: error_unit
        character(len=*), intent(in) :: state_name
        integer, intent(in) :: expected_core_count
        integer, intent(out) :: core_subshell_count, status
        character(len=8), intent(in) :: block_labels(:)

        character(len=64), intent(in), optional :: expected_basis_id
        integer(int8), contiguous, target, optional, intent(out) :: occupations(:,:)

        ! Local declarations
        type(descriptor_source) :: basis_reader

        call open_descriptor_source(basis_reader, descriptor_path(state_name), &
            size(packed_block_symmetries), status=status)
        if (status /= 0) return
        if (present(expected_basis_id)) then
            if (basis_reader%basis_id /= expected_basis_id) then
                write(error_unit,*) "spin-angular basis identifier does not match the CSF descriptors: ", trim(state_name)
                call close_descriptor_source(basis_reader)
                status = 1
                return
            end if
        end if
        call read_rmcdhf_basis(basis_reader, expected_core_count, core_subshell_count, block_labels, status, occupations)
        call close_descriptor_source(basis_reader)
        if (status /= 0) write(error_unit,*) "RMCDHF descriptor loading or spin-angular data check failed"
    end subroutine load_rmcdhf_descriptors

    subroutine read_rmcdhf_basis(basis_reader, expected_core_count, core_subshell_count, block_labels, status, occupations)
        ! Arguments
        type(descriptor_source), intent(inout) :: basis_reader
        integer, intent(in) :: expected_core_count
        integer, intent(out) :: core_subshell_count, status
        character(len=8), intent(in) :: block_labels(:)
        integer(int8), contiguous, target, optional, intent(out) :: occupations(:,:)

        ! Local declarations
        integer :: block_index, first_csf, last_csf
        integer(int64) :: csf_offset
        type(memory_object) :: incoming
        integer(int8), allocatable, target :: new_occupations(:,:)
        integer(int8), pointer, contiguous :: occupation_buffer(:,:)

        status = 1
        if (basis_reader%core_count /= expected_core_count .or. &
            basis_reader%orbital_count /= orbital_count .or. &
            basis_reader%electron_count /= electron_count .or. &
            basis_reader%total_csf_count /= csf_count .or. &
            basis_reader%block_count /= symmetry_block_count) return
        if (lbound(csf_counts_by_block,1) /= 0) return
        if (csf_counts_by_block(0) /= 0) return
        if (size(block_labels) < basis_reader%block_count) return
        if (any(basis_reader%block_lengths /= csf_counts_by_block(1:symmetry_block_count))) return
        do block_index = 1, basis_reader%block_count
            if (block_labels(block_index) /= descriptor_block_label(basis_reader%block_two_j(block_index), &
                & basis_reader%block_parities(block_index))) return
        end do
        if (present(occupations)) then
            if (any(shape(occupations) /= [max_orbitals,csf_count])) return
            occupation_buffer => occupations
        else
            call incoming%request('csf',0,0,int(max_orbitals,int64)*csf_count)
            allocate(new_occupations(max_orbitals,csf_count), stat=status)
            call incoming%acquire(status,promised=int(max_orbitals,int64)*csf_count)
            if (status /= 0) return
            occupation_buffer => new_occupations
        end if
        csf_offset = 0_int64
        do block_index = 1, basis_reader%block_count
            first_csf = int(csf_offset+1_int64)
            csf_offset = csf_offset+int(basis_reader%block_lengths(block_index),int64)
            last_csf = int(csf_offset)
            call read_descriptor_block(basis_reader, block_index, occupation_buffer(:,first_csf:last_csf), status=status)
            if (status /= 0) return
        end do
        if (.not. present(occupations)) then
            call incoming%touch()
            call move_alloc(new_occupations, csf_subshell_occupations)
            call incoming%move_to(occupation_storage)
        end if
        core_subshell_count = basis_reader%core_count
        orbital_principal_n(:orbital_count) = basis_reader%principal_numbers
        orbital_kappa(:orbital_count) = basis_reader%relativistic_kappas
        orbital_l(:orbital_count) = basis_reader%orbital_momenta
        orbital_two_j(:orbital_count) = basis_reader%single_electron_two_j
        orbital_symmetry_labels(:orbital_count) = basis_reader%orbital_labels
        loaded_csf_basis_id = basis_reader%basis_id
        packed_block_symmetries = 0
        packed_block_symmetries(:symmetry_block_count) = (basis_reader%block_two_j+1)*basis_reader%block_parities
    end subroutine read_rmcdhf_basis
end module rmcdhf_csf_input
