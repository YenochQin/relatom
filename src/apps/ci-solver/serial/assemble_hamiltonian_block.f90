! Layout-specific row ownership and restart output. Shared arithmetic lives in ci_hamiltonian_rows.
module assemble_hamiltonian_block_interface
    use iso_fortran_env, only: real64, output_unit
    use orbital_csf_basis, only: csf_count
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices
    use ci_hamiltonian_rows, only: ci_block_assembly, start_block, assemble_row, account_row, finish_block
    use ci_restart_units, only: restart_matrix_unit
    use rci_restart_records, only: write_matrix_row
    use ci_hamiltonian_rows, only: classify_breit_core
    use rci_matrix_reuse, only: reuse_block, open_reuse_block, finish_reuse_block
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
    subroutine assemble_hamiltonian_block(rank,ranks,block,cutoff,shift,first_row,inverse_mass, &
        self_energies)
        integer, intent(in) :: rank,ranks,block,cutoff,first_row
        real(real64), intent(in) :: inverse_mass,self_energies(*)
        real(real64), intent(inout) :: shift
        type(ci_block_assembly) :: state
        integer :: bra,entries
        type(reuse_block) :: cache

        write(output_unit,"(a,i0)") "Assembling Hamiltonian block ",block
        call start_block(state,block,rank,ranks,inverse_mass)
        call classify_breit_core()
        call open_reuse_block(block,csf_count,cache)
        do bra=first_row,csf_count,ranks
            call assemble_row(state,bra,cutoff,cache,self_energies,shift,entries)
            call write_matrix_row(restart_matrix_unit,block,bra,entries,shift,hamiltonian_values, &
                matrix_partner_indices)
            call account_row(state,bra,entries)
            if (mod(bra,100)==0 .or. bra<ranks*2 .or. bra>csf_count-ranks*2) &
                write(output_unit,"(a,i0,a,i0,a,i0,a)") "Block ",block,", row ",bra,": ",entries," nonzero elements"
        end do
        call finish_reuse_block(cache,block,rank)
        call finish_block(state)
    end subroutine
end module assemble_hamiltonian_block_interface
