! Load a full CSF basis and compact away unused orbitals outside the closed core.
module csf_full_basis_reader
    ! Module dependencies
    use iso_fortran_env, only: int8, int64
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use csf_descriptor_reader, only: descriptor_source, open_descriptor_source, close_descriptor_source, read_descriptor_block
    use calculation_state_files, only: descriptor_path
    use orbital_csf_basis, only: csf_count, orbital_count, csf_subshell_occupations, orbital_principal_n, orbital_kappa, &
        orbital_l, orbital_two_j, orbital_symmetry_labels
    use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes, csf_angular_code_count
    use atomic_calculation_state, only: electron_count
    use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
    use grasp_parameters, only: max_orbitals
    implicit none (type, external)

    ! Module interface
    private
    public :: load_csf_basis, open_full_csf_basis, read_full_basis
contains
    subroutine load_csf_basis(state_name,core_subshell_count,status,spin_angular)
        ! Arguments
        character(len=*), intent(in) :: state_name
        logical, intent(in), optional :: spin_angular
        integer, intent(out) :: core_subshell_count, status

        ! Local declarations
        type(descriptor_source) :: basis_reader
        integer(int8), allocatable :: occupations(:,:), subshell_codes(:,:,:), angular_codes(:,:)

        call open_full_csf_basis(basis_reader, state_name, status, spin_angular)
        if (status /= 0) return
        allocate(occupations(max_orbitals,basis_reader%total_csf_count), &
            subshell_codes(max_orbitals,3,basis_reader%total_csf_count), &
            angular_codes(csf_angular_code_count,basis_reader%total_csf_count), stat=status)
        if (status == 0) call read_full_basis(basis_reader, core_subshell_count, occupations, subshell_codes, angular_codes, status)
        call close_descriptor_source(basis_reader)
        if (status /= 0) return
        call move_alloc(occupations, csf_subshell_occupations)
        call move_alloc(subshell_codes, csf_subshell_quantum_codes)
        call move_alloc(angular_codes, csf_angular_codes)
    end subroutine load_csf_basis

    subroutine open_full_csf_basis(basis_reader, state_name, status, spin_angular)
        type(descriptor_source), intent(inout) :: basis_reader
        character(len=*), intent(in) :: state_name
        integer, intent(out) :: status
        logical, optional, intent(in) :: spin_angular

        call open_descriptor_source(basis_reader,descriptor_path(state_name),size(cumulative_csf_counts), &
            status=status,spin_angular=spin_angular)
    end subroutine open_full_csf_basis

    subroutine read_full_basis(basis_reader, core_subshell_count, occupations, subshell_codes, angular_codes, status)
        ! Arguments
        type(descriptor_source), intent(inout) :: basis_reader
        integer, intent(out) :: core_subshell_count, status
        integer(int8), intent(out) :: occupations(:,:), subshell_codes(:,:,:), angular_codes(:,:)

        ! Local declarations
        integer :: block_index, first_csf, last_csf, source_orbital_index, retained_orbital_count
        integer(int64) :: csf_offset
        status = 1
        if (size(occupations,2) /= basis_reader%total_csf_count .or. &
            size(subshell_codes,3) /= basis_reader%total_csf_count .or. &
            size(angular_codes,2) /= basis_reader%total_csf_count) return
        status = 0
        csf_offset=0_int64
        do block_index=1,basis_reader%block_count
            first_csf=int(csf_offset+1_int64)
            csf_offset=csf_offset+int(basis_reader%block_lengths(block_index),int64)
            last_csf=int(csf_offset)
            call read_descriptor_block(basis_reader,block_index,occupations(:,first_csf:last_csf), &
                subshell_codes(:,:,first_csf:last_csf),angular_codes(:,first_csf:last_csf),status)
            if (status /= 0) return
        end do
        loaded_csf_basis_id = basis_reader%basis_id
        csf_count=basis_reader%total_csf_count
        core_subshell_count=basis_reader%core_count
        electron_count=basis_reader%electron_count
        basis_block_count=basis_reader%block_count
        cumulative_csf_counts=0
        last_csf=0
        do block_index=1,basis_block_count
            last_csf=last_csf+basis_reader%block_lengths(block_index)
            cumulative_csf_counts(block_index)=last_csf
        end do
        ! Keep the core and occupied peel orbitals in descriptor order, preserving total J and parity.
        retained_orbital_count=0
        do source_orbital_index=1,basis_reader%orbital_count
            if (source_orbital_index > core_subshell_count) then
                if (all(occupations(source_orbital_index,:) == 0)) cycle
            end if
            retained_orbital_count=retained_orbital_count+1
            orbital_principal_n(retained_orbital_count)=basis_reader%principal_numbers(source_orbital_index)
            orbital_kappa(retained_orbital_count)=basis_reader%relativistic_kappas(source_orbital_index)
            orbital_l(retained_orbital_count)=basis_reader%orbital_momenta(source_orbital_index)
            orbital_two_j(retained_orbital_count)=basis_reader%single_electron_two_j(source_orbital_index)
            orbital_symmetry_labels(retained_orbital_count)=basis_reader%orbital_labels(source_orbital_index)
            if (retained_orbital_count /= source_orbital_index) then
                occupations(retained_orbital_count,:)=occupations(source_orbital_index,:)
                subshell_codes(retained_orbital_count,:,:)=subshell_codes(source_orbital_index,:,:)
                angular_codes(retained_orbital_count,:)=angular_codes(source_orbital_index,:)
            end if
        end do
        orbital_count=retained_orbital_count
        occupations(retained_orbital_count+1:,:)=0
        subshell_codes(retained_orbital_count+1:,:,:)=0
        angular_codes(retained_orbital_count+1:max_orbitals,:)=0
    end subroutine read_full_basis
end module csf_full_basis_reader
