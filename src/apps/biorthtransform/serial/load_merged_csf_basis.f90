! Load one descriptor basis into the shared data used by the biorthogonal transformation.
module load_merged_csf_basis_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_merged_csf_basis
contains

    subroutine load_merged_csf_basis(state_path_prefix,core_subshell_count,basis_load_stage)
        ! Module dependencies
        use csf_full_basis_reader, only: load_csf_basis
        use orbital_csf_basis, only: csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_path_prefix
        integer :: core_subshell_count, basis_load_stage

        ! Local declarations
        integer :: descriptor_load_status
        if (basis_load_stage /= 1) then
            if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
            if (allocated(csf_subshell_quantum_codes)) deallocate(csf_subshell_quantum_codes)
            if (allocated(csf_angular_codes)) deallocate(csf_angular_codes)
        end if
        call load_csf_basis(trim(state_path_prefix),core_subshell_count,descriptor_load_status,spin_angular=.true.)
        if (descriptor_load_status /= 0) error stop "Biotransform descriptor load failed"
    end subroutine load_merged_csf_basis
end module load_merged_csf_basis_interface
