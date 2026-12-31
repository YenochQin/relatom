! The angular reader lends its rows. Only the matrix values and offsets are new.
module mcdhf_solver_memory
    use iso_fortran_env, only: int64
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use solver_dimensions, only: davidson_options
    use solver_memory, only: solver_requirements, eigensolver_plan, mcdhf_sparse, mixing_write_bytes
    use memory_budget, only: checked_add, remaining
    use angular_solver_input, only: angular_input
    implicit none (type, external)
    private
    public :: mcdhf_block_plan, release_block_matrix
contains
    function mcdhf_block_plan(block,roots,levels,options,parallel,owner,warm) result(plan)
        integer, intent(in) :: block,roots,levels
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm
        type(solver_requirements) :: plan
        type(reader_layout) :: layout
        integer(int64) :: ends,decode,reader,output
        integer :: n

        associate(b=>angular_input%file%blocks(block))
            n = int(b%csf_count)
            plan = eigensolver_plan(n,roots,levels,mcdhf_sparse,b%sparse_positions,options,parallel,owner,warm)
            if (plan%peak() < 0) return
            ends = merge(4*(b%local_columns+1),0_int64,parallel)
        end associate
        layout = measure_reader(block)
        decode = 0
        if (angular_input%block /= block) decode = remaining(layout%decode,reader_arrays())
        reader = remaining(layout%arrays,reader_arrays())
        ! Decoding finishes before either set of column offsets is allocated.
        plan%assembly = max(decode,plan%matrix+ends+reader+layout%assembly_work)
        plan%initial = checked_add(plan%initial,reader)
        if (plan%iteration > 0) plan%iteration = checked_add(plan%iteration,reader)
        output = merge(mixing_write_bytes(n,levels),0_int64,owner)
        plan%results = plan%matrix+reader+output
    end function

    subroutine release_block_matrix(block,rows)
        use angular_reader, only: row_loan
        use sparse_hamiltonian_storage, only: matrix_partner_indices,stored_segment_end_offsets,hamiltonian_values
        integer, intent(in) :: block
        type(row_loan), intent(inout) :: rows

        call angular_input%return_row_indices(block,matrix_partner_indices,rows)
        deallocate(hamiltonian_values,stored_segment_end_offsets)
    end subroutine

end module mcdhf_solver_memory
