! Query occupations, subshell and intermediate angular momenta, and total CSF symmetry.
module csf_quantum_queries
    ! Module dependencies
    use iso_fortran_env, only: int8
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, &
        csf_total_j_slot, csf_parity_slot
    implicit none (type, external)

    ! Module interface
    private
    public :: csf_occupation_pair, csf_subshell_code_pair
    public :: csf_occupation, csf_subshell_quantum_code, csf_cumulative_coupling
    public :: csf_parity_code, csf_total_j_code
    public :: bind_shared_csf_descriptors, clear_shared_csf_descriptors

    ! The MPI loader owns the targets. Serial and mutable bases retain their allocatable arrays.
    integer(int8), pointer, contiguous, asynchronous, protected, public :: shared_csf_occupations(:,:) => null()
    integer(int8), pointer, contiguous, asynchronous, protected, public :: shared_csf_subshell_codes(:,:,:) => null()
    integer(int8), pointer, contiguous, asynchronous, protected, public :: shared_csf_angular_codes(:,:) => null()
contains

    subroutine bind_shared_csf_descriptors(occupations, subshell_codes, angular_codes)
        integer(int8), pointer, contiguous, intent(in) :: occupations(:,:)
        integer(int8), pointer, contiguous, optional, intent(in) :: subshell_codes(:,:,:), angular_codes(:,:)

        shared_csf_occupations => occupations
        if (present(subshell_codes)) shared_csf_subshell_codes => subshell_codes
        if (present(angular_codes)) shared_csf_angular_codes => angular_codes
    end subroutine bind_shared_csf_descriptors

    subroutine clear_shared_csf_descriptors()
        nullify(shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes)
    end subroutine clear_shared_csf_descriptors

    ! Return the stored occupation as a default-kind integer.
    integer function csf_occupation(subshell_index, csf_index)
        ! Arguments
        integer, intent(in) :: subshell_index, csf_index

        if (associated(shared_csf_occupations)) then
            csf_occupation = shared_csf_occupations(subshell_index,csf_index)
        else
            csf_occupation = csf_subshell_occupations(subshell_index,csf_index)
        end if
    end function csf_occupation

    ! Fetch both sides through the same storage binding on each visited shell.
    subroutine csf_occupation_pair(orbital,bra_index,ket_index,bra,ket)
        integer, intent(in) :: orbital, bra_index, ket_index
        integer, intent(out) :: bra, ket

        if (associated(shared_csf_occupations)) then
            bra = shared_csf_occupations(orbital,bra_index)
            ket = shared_csf_occupations(orbital,ket_index)
        else
            bra = csf_subshell_occupations(orbital,bra_index)
            ket = csf_subshell_occupations(orbital,ket_index)
        end if
    end subroutine csf_occupation_pair

    ! Copy the three subshell selectors for both states in one query.
    subroutine csf_subshell_code_pair(orbital,bra_index,ket_index,bra,ket)
        integer, intent(in) :: orbital, bra_index, ket_index
        integer, intent(out) :: bra(3), ket(3)

        if (associated(shared_csf_subshell_codes)) then
            bra = shared_csf_subshell_codes(orbital,:,bra_index)
            ket = shared_csf_subshell_codes(orbital,:,ket_index)
        else
            bra = csf_subshell_quantum_codes(orbital,:,bra_index)
            ket = csf_subshell_quantum_codes(orbital,:,ket_index)
        end if
    end subroutine csf_subshell_code_pair

    ! Selectors 1, 2, and 3 return seniority, w, and subshell 2J+1, respectively.
    integer function csf_subshell_quantum_code(quantum_number_selector, subshell_index, csf_index)
        ! Arguments
        integer, intent(in) :: quantum_number_selector, subshell_index, csf_index

        if (associated(shared_csf_subshell_codes)) then
            csf_subshell_quantum_code = shared_csf_subshell_codes(subshell_index,quantum_number_selector,csf_index)
        else
            csf_subshell_quantum_code = csf_subshell_quantum_codes(subshell_index,quantum_number_selector,csf_index)
        end if
    end function csf_subshell_quantum_code

    integer function csf_cumulative_coupling(orbital_index, csf_index)
        integer, intent(in) :: orbital_index, csf_index
        if (associated(shared_csf_angular_codes)) then
            csf_cumulative_coupling = shared_csf_angular_codes(orbital_index,csf_index)
        else
            csf_cumulative_coupling = csf_angular_codes(orbital_index,csf_index)
        end if
    end function csf_cumulative_coupling

    integer function csf_parity_code(csf_index)
        use, intrinsic :: iso_fortran_env, only: error_unit
        ! Arguments
        integer, intent(in) :: csf_index

        if (csf_index>=1 .and. csf_index<=csf_count) then
            csf_parity_code = csf_cumulative_coupling(csf_parity_slot,csf_index)
        else
            write (error_unit, *) "csf_parity_code: Argument csf_index is out of range."
            write (error_unit, *) "csf_index = ",csf_index," csf_count = ",csf_count
            stop
        end if
    end function csf_parity_code

    ! Return the positive total 2J+1.
    integer function csf_total_j_code(csf_index)
        use, intrinsic :: iso_fortran_env, only: error_unit
        ! Arguments
        integer, intent(in) :: csf_index

        if (csf_index>=1 .and. csf_index<=csf_count) then
            csf_total_j_code = csf_cumulative_coupling(csf_total_j_slot,csf_index)
        else
            write (error_unit, *) "csf_total_j_code: CSF index is out of range."
            stop
        end if
    end function csf_total_j_code
end module csf_quantum_queries
