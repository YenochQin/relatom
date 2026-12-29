module read_transition_mixing_coefficients_interface
    use input_error_handling, only: fail_file_io
    use iso_fortran_env, only: int64, real64
    implicit none (type, external)

    ! Module interface
    private
    public :: open_transition_mixing_pair, read_transition_mixing_coefficients
contains

    subroutine open_transition_mixing_pair(initial, final, paths, basis_ids, same_state)
        use calculation_state_files, only: state_files
        use mixing_file_format, only: mixing_file, open_mixing_input
        implicit none (type, external)
        type(mixing_file), intent(out) :: initial, final
        type(state_files), intent(in) :: paths(2)
        character(*), intent(in) :: basis_ids(2)
        logical, intent(in) :: same_state

        integer :: status
        character(:), allocatable :: message

        call open_mixing_input(initial,paths(1)%mixing,basis_ids(1),status,message)
        if (status /= 0) call fail_file_io("Open initial mix",status,message)
        if (same_state) then
            ! Independent block cursors use positional reads on the same connected unit.
            final = initial
        else
            call open_mixing_input(final,paths(2)%mixing,basis_ids(2),status,message)
            if (status /= 0) call fail_file_io("Open final mix",status,message)
        end if
    end subroutine open_transition_mixing_pair

    ! Advance one stream cursor and fill the chosen side's level arrays and level-major CI vectors.
    subroutine read_transition_mixing_coefficients(input_file, basis_side_code)
        ! Module dependencies
        use mixing_file_format, only: mixing_file, next_mixing_block, read_mixing_levels, read_mixing_vectors
        use biorthogonal_orbital_sets, only: final_csf_count, initial_csf_count
        use eigenstate_expansions, only: final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift, &
            final_shifted_eigenvalues, initial_shifted_eigenvalues, &
            final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use selected_level_indices, only: final_level_indices, initial_level_indices, final_level_count, initial_level_count
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one
        implicit none (type, external)

        ! Arguments
        type(mixing_file), intent(inout) :: input_file
        integer , intent(in) :: basis_side_code

        if (basis_side_code == 1) then
            call read_side(initial_csf_count,initial_level_count,initial_level_indices,initial_level_two_j_plus_one, &
                initial_level_parity_signs,initial_hamiltonian_energy_shift,initial_shifted_eigenvalues, &
                initial_csf_mixing_coefficients)
        else
            call read_side(final_csf_count,final_level_count,final_level_indices,final_level_two_j_plus_one, &
                final_level_parity_signs,final_hamiltonian_energy_shift,final_shifted_eigenvalues, &
                final_csf_mixing_coefficients)
        end if
    contains
        subroutine read_side(csfs,levels,indices,j_codes,parities,shift,energies,coefficients)
            integer, intent(out) :: csfs, levels
            integer, pointer, intent(out) :: indices(:), j_codes(:), parities(:)
            real(real64), intent(out) :: shift
            real(real64), pointer, intent(out) :: energies(:), coefficients(:)
            integer :: block, j_code, parity, status
            integer(int64) :: entries
            character(:), allocatable :: message

            call next_mixing_block(input_file,block,csfs,levels,j_code,parity,status)
            if (status /= 0) call fail_file_io("Advance transition mix",status,"Missing block")
            entries = int(csfs,int64)*levels
            if (entries > huge(0)) call fail_file_io("Read transition mix",1,"Level offset capacity exceeded",block)
            allocate(energies(levels),coefficients(entries),indices(levels),j_codes(levels),parities(levels),stat=status)
            if (status /= 0) call fail_file_io("Allocate transition mix",status,"Insufficient memory",block)
            j_codes = j_code
            parities = parity
            call read_mixing_levels(input_file,indices,shift,energies,status,message)
            if (status /= 0) call fail_file_io("Read transition levels",status,message,block)
            call read_mixing_vectors(input_file,coefficients,csfs,status,message)
            if (status /= 0) call fail_file_io("Read transition vectors",status,message,block)
        end subroutine read_side
    end subroutine read_transition_mixing_coefficients
end module read_transition_mixing_coefficients_interface
