! Each SCF block temporarily borrows the reader's sparse row indices.
! The previous mixing vectors live across all blocks of one solve.
module scf_hamiltonian
    use iso_fortran_env, only: real64,int64
    use input_error_handling, only: abort_input,fail_input_io
    use solver_dimensions, only: davidson_options
    use mcdhf_initial_basis, only: valid_previous_basis
    use angular_reader, only: row_loan
    use angular_solver_input, only: angular_input
    use orbital_csf_basis, only: csf_count
    use symmetry_block_offsets, only: csf_offsets_by_block,eigenvalue_offsets_by_block,mixing_offsets_by_block, &
        mixing_coefficient_storage_size
    use sparse_hamiltonian_storage, only: stored_matrix_element_count,hamiltonian_values,stored_segment_end_offsets, &
        matrix_partner_indices
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block,eigenvector_counts_by_block,highest_selected_level_by_block
    use atomic_calculation_state, only: requested_level_indices
    use eigenstate_expansions, only: shifted_eigenvalues,csf_mixing_coefficients,hamiltonian_energy_shift
    use scf_iteration_output, only: write_average_energy
    use scf_damping_factors, only: mixing_damping_factors
    use ci_root_phase, only: damp_ci_roots
    use mixing_file_format, only: write_mixing_block
    use calculation_file_units, only: mixing_output_unit
    implicit none (type,external)
    private
    public :: allocate_values, previous_mixing,local_diagonal_sum,shift_matrix

    type, public :: scf_block
        integer :: number,roots,levels,first,offset,csf_offset
        logical :: warm
        type(row_loan) :: rows
        integer, allocatable :: columns(:)
    contains
        procedure :: select_block, allocate_offsets, damp, write_results
    end type
contains
    subroutine previous_mixing(previous,abort_handler)
        real(real64), allocatable, intent(out) :: previous(:)
        procedure(abort_input), optional :: abort_handler
        integer :: status
        allocate(previous(mixing_coefficient_storage_size),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF mixing workspace",abort_handler)
        previous(:)=csf_mixing_coefficients(:mixing_coefficient_storage_size)
    end subroutine

    subroutine select_block(self,block,options,can_reuse)
        class(scf_block), intent(out) :: self
        integer, intent(in) :: block
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: can_reuse
        csf_count=csf_counts_by_block(block)
        self%number=block
        self%levels=eigenvector_counts_by_block(block)
        if (self%levels==0) return
        self%first=eigenvalue_offsets_by_block(block)
        self%offset=mixing_offsets_by_block(block)
        self%csf_offset=csf_offsets_by_block(block)
        self%roots=highest_selected_level_by_block(block)
        self%warm=.false.
        if (can_reuse.and.csf_count>options%direct_diagonalization_limit) &
            self%warm=valid_previous_basis(requested_level_indices(self%first+1:self%first+self%levels), &
                self%roots,csf_count,self%offset)
    end subroutine

    subroutine allocate_offsets(self,rank,ranks,distributed,abort_handler)
        class(scf_block), intent(inout) :: self
        integer, intent(in) :: rank,ranks
        logical, intent(in) :: distributed
        procedure(abort_input), optional :: abort_handler
        integer :: status

        stored_matrix_element_count=angular_input%current%sparse_positions
        allocate(stored_segment_end_offsets(0:csf_count),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF sparse offsets",abort_handler)
        if (distributed) then
            allocate(self%columns(0:angular_input%file%blocks(self%number)%local_columns),stat=status)
            if (status/=0) call fail_input_io(status,-1,"MCDHF sparse columns",abort_handler)
            self%columns(0)=0
            self%columns(1:)=angular_input%current%column_ends(2:)
            stored_segment_end_offsets=0_int64
            stored_segment_end_offsets(rank+1:csf_count:ranks)=int(self%columns(1:),int64)
        else
            stored_segment_end_offsets=int(angular_input%current%column_ends,int64)
        end if
        call angular_input%borrow_row_indices(self%number,matrix_partner_indices,self%rows)
    end subroutine

    subroutine allocate_values(abort_handler)
        procedure(abort_input), optional :: abort_handler
        integer :: status
        allocate(hamiltonian_values(stored_matrix_element_count),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF Hamiltonian allocation",abort_handler)
        hamiltonian_values=0.0_real64
    end subroutine

    real(real64) function local_diagonal_sum(rank,ranks) result(total)
        integer, intent(in) :: rank,ranks
        integer :: csf
        total=0.0_real64
        do csf=rank+1,csf_count,ranks
            total=total+hamiltonian_values(stored_segment_end_offsets(csf))
        end do
    end function

    subroutine shift_matrix(block,rank,ranks,energy)
        integer, intent(in) :: block,rank,ranks
        real(real64), intent(in) :: energy
        integer :: csf
        integer(int64) :: i
        hamiltonian_energy_shift=energy
        if (rank==0) call write_average_energy(energy,block)
        do csf=rank+1,csf_count,ranks
            i=stored_segment_end_offsets(csf)
            hamiltonian_values(i)=hamiltonian_values(i)-energy
        end do
    end subroutine

    subroutine damp(self,previous,abort_handler)
        class(scf_block), intent(in) :: self
        real(real64), contiguous, intent(in) :: previous(:)
        procedure(abort_input), optional :: abort_handler
        call damp_ci_roots(csf_count,self%number,requested_level_indices(self%first+1:self%first+self%levels), &
            mixing_damping_factors(self%first+1:),previous(self%offset+1:),csf_mixing_coefficients(self%offset+1:),abort_handler)
    end subroutine

    subroutine write_results(self,abort_handler)
        class(scf_block), intent(in) :: self
        procedure(abort_input), optional :: abort_handler
        integer(int64) :: length
        length=int(csf_count,int64)*self%levels
        call write_mixing_block(mixing_output_unit,self%number,requested_level_indices(self%first+1:self%first+self%levels), &
            hamiltonian_energy_shift+shifted_eigenvalues(self%first+1:self%first+self%levels), &
            csf_mixing_coefficients(self%offset+1:self%offset+length),abort_handler)
    end subroutine
end module scf_hamiltonian
