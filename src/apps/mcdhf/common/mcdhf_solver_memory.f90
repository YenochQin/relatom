! The angular reader lends its rows. Only the matrix values and offsets are new.
module mcdhf_solver_memory
    use iso_fortran_env, only: int64,error_unit
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use memory_settings, only: memory_report_mode,report_memory_boundary
    use memory_snapshot, only: observation
    use solver_dimensions, only: davidson_options
    use solver_memory, only: solver_requirements, eigensolver_plan, mcdhf_sparse, mixing_write_bytes
    use memory_budget, only: checked_add, checked_product, remaining
    use angular_solver_input, only: angular_input
    implicit none (type, external)
    private
    public :: mcdhf_block_plan,matrix_boundary,basis_boundary,release_block_matrix
contains
    function mcdhf_block_plan(block,roots,levels,options,read_capacity,parallel,owner,warm,checks,report,detail, &
            assess) result(plan)
        integer, intent(in) :: block,roots,levels,read_capacity
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm,checks,report,detail
        logical, optional, intent(in) :: assess
        logical :: checking
        type(solver_requirements) :: plan
        type(reader_layout) :: layout
        integer(int64) :: ends,decode,reader,output
        integer :: n

        if (read_capacity < 1) then
            plan%assembly = -1
            return
        end if
        checking = .false.
        if (present(assess)) checking = assess
        associate(b=>angular_input%file%blocks(block))
            n = int(b%csf_count)
            if (checking) then
                ! The saved coefficients are already resident. Only a sparse
                ! block and one Hc column are needed, with no Davidson basis.
                plan%stage = "assess"
                plan%roots = levels
                plan%matrix = checked_add(checked_product(8_int64,b%sparse_positions),8_int64*(n+1_int64))
            else
                plan = eigensolver_plan(n,roots,levels,mcdhf_sparse,b%sparse_positions,options,parallel,owner,checks,warm,report)
            end if
            if (plan%peak() < 0) return
            ends = merge(4*(b%local_columns+1),0_int64,parallel)
        end associate
        layout = measure_reader(block)
        decode = 0
        if (angular_input%block /= block) decode = remaining(layout%decode,reader_arrays())
        reader = remaining(layout%arrays,reader_arrays())
        ! Decoding finishes before either set of column offsets is allocated.
        plan%assembly = max(decode,plan%matrix+ends+reader+layout%assembly_work)
        if (checking) then
            plan%results = checked_add(plan%matrix,reader+8_int64*n)
        else
            plan%initial = checked_add(plan%initial,reader)
            if (plan%iteration > 0) plan%iteration = checked_add(plan%iteration,reader)
            output = merge(mixing_write_bytes(n,levels),0_int64,owner)
            if (detail) output = max(output,8_int64*n)
            plan%results = plan%matrix+reader+output
        end if
        if (memory_report_mode() == 2) then
            write(error_unit,'(*(g0))') 'memory stage=solver_model rank=',angular_input%file%header%rank,' block=',block, &
                ' mode=',trim(plan%stage),' roots=',roots,' levels=',levels,' warm=',plan%warm,' limit=',plan%limit, &
                ' modeled_B=',trim(observation(plan%peak())),' assembly_B=',trim(observation(plan%assembly)), &
                ' initial_B=',plan%initial,' iteration_B=',plan%iteration,' results_B=',plan%results, &
                ' matrix_B=',plan%matrix,' ends_B=',ends,' reader_arrays_B=',reader_arrays(), &
                ' sparse_B=',layout%sparse,' directory_B=',layout%directory,' window_B=',layout%assembly_work
        end if
    end function

    ! These are the application's own allocations. The MPI session and
    ! LAPACK temporaries have separate lifetimes in the preflight model.
    subroutine basis_boundary(block,roots,limit,warm,workspace,diagonal,integers,indices)
        use iso_fortran_env, only: real64
        integer, intent(in) :: block,roots,limit
        logical, intent(in) :: warm
        real(real64), intent(in) :: workspace(:)
        real(real64), optional, intent(in) :: diagonal(:)
        integer, optional, intent(in) :: integers(:),indices(:)
        integer(int64) :: d,i
        integer :: rank
        character(12) :: operation

        if (memory_report_mode() /= 2) return
        rank = angular_input%file%header%rank
        operation = "basis_ready"
        d = 0
        i = 0
        if (present(diagonal)) then
            operation = "pre_davidson"
            d = 8*size(diagonal,kind=int64)
        end if
        if (present(integers)) i = 4*size(integers,kind=int64)
        if (present(indices)) i = i+4*size(indices,kind=int64)
        write(error_unit,'(*(g0))') 'memory stage=basis_objects operation=',trim(operation),' rank=',rank, &
            ' block=',block,' roots=',roots,' limit=',merge(limit,0,rank == 0),' warm=',warm, &
            ' workspace_B=',8*size(workspace,kind=int64),' diagonal_B=',d,' integers_B=',i
        call report_memory_boundary(trim(operation),rank,block)
    end subroutine

    ! Both the residual-only and eigensolve paths finish with the same loan.
    subroutine release_block_matrix(block,iteration,previous,rows,values,indices)
        use angular_reader, only: row_loan
        use memory_ledger, only: memory_object
        use sparse_hamiltonian_storage, only: matrix_partner_indices,stored_segment_end_offsets,hamiltonian_values
        integer, intent(in) :: block,iteration
        integer(int64), intent(in) :: previous
        type(row_loan), intent(inout) :: rows
        type(memory_object), intent(inout) :: values,indices

        call angular_input%return_row_indices(block,matrix_partner_indices,rows)
        deallocate(hamiltonian_values,stored_segment_end_offsets)
        call values%release()
        call indices%release()
        call matrix_boundary("matrix_released",block,iteration,previous=previous)
    end subroutine

    subroutine matrix_boundary(operation,block,iteration,columns,previous)
        use sparse_hamiltonian_storage, only: matrix_partner_indices,stored_segment_end_offsets,hamiltonian_values
        use eigenstate_expansions, only: csf_mixing_coefficients
        character(*), intent(in) :: operation
        integer, intent(in) :: block,iteration
        integer, optional, intent(in) :: columns(:)
        integer(int64), optional, intent(in) :: previous
        integer(int64) :: matrix,ends,mixing,old_mixing

        if (memory_report_mode() /= 2) return
        matrix = 0
        ends = 0
        mixing = 0
        old_mixing = 0
        if (present(previous)) old_mixing = previous
        if (allocated(matrix_partner_indices)) matrix = 4*size(matrix_partner_indices,kind=int64)-angular_input%borrowed_bytes()
        if (allocated(stored_segment_end_offsets)) matrix = matrix+8*size(stored_segment_end_offsets,kind=int64)
        if (allocated(hamiltonian_values)) matrix = matrix+8*size(hamiltonian_values,kind=int64)
        if (present(columns)) ends = 4*size(columns,kind=int64)
        if (allocated(csf_mixing_coefficients)) mixing = 8*size(csf_mixing_coefficients,kind=int64)
        write(error_unit,'(*(g0))') 'memory stage=matrix_objects operation=',operation,' rank=',angular_input%file%header%rank, &
            ' block=',block,' iteration=',iteration,' matrix_B=',matrix,' ends_B=',ends, &
            ' borrowed_rows_B=',angular_input%borrowed_bytes(),' reader_arrays_B=',reader_arrays(), &
            ' mixing_B=',mixing,' previous_mixing_B=',old_mixing
        call report_memory_boundary(operation,angular_input%file%header%rank,block)
    end subroutine
end module mcdhf_solver_memory
