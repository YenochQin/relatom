! The angular reader and the Hamiltonian own distinct row and column arrays.
module mcdhf_solver_memory
    use iso_fortran_env, only: int64,error_unit
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use memory_settings, only: memory_report_mode,report_memory_boundary
    use memory_snapshot, only: observation
    use solver_dimensions, only: davidson_options
    use solver_memory, only: solver_requirements, eigensolver_plan, mcdhf_sparse, mixing_write_bytes
    use memory_budget, only: checked_add, checked_product, remaining
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_segment_length
    implicit none (type, external)
    private
    public :: mcdhf_block_plan,matrix_boundary,basis_boundary
contains
    function mcdhf_block_plan(block,roots,levels,options,read_capacity,parallel,owner,warm,checks,report,detail, &
            assess,shadow) result(plan)
        integer, intent(in) :: block,roots,levels,read_capacity
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm,checks,report,detail
        logical, optional, intent(in) :: assess
        type(solver_requirements), optional, intent(out) :: shadow
        logical :: checking,compare
        type(solver_requirements) :: plan,model
        type(reader_layout) :: layout
        integer(int64) :: structure,directory,segment,encoded,window,ends,decode,reader,live,old_segment,load
        integer :: n

        if (present(shadow)) shadow = solver_requirements(assembly=-1)
        compare = memory_report_mode() == 2
        checking = .false.
        if (present(assess)) checking = assess
        associate(b=>angular_input%file%blocks(block),h=>angular_input%file%header)
            n = int(b%csf_count)
            if (checking) then
                ! The saved coefficients are already resident. Only a sparse
                ! block and one Hc column are needed, with no Davidson basis.
                plan%stage = "assess"
                plan%roots = levels
                plan%matrix = checked_add(checked_product(12_int64,b%sparse_positions),8_int64*(n+1_int64))
            else
                plan = eigensolver_plan(n,roots,levels,mcdhf_sparse,b%sparse_positions,options,parallel,owner,checks,warm,report)
            end if
            if (plan%peak() < 0) return
            ! Preserve the former directory-before-payload preflight for
            ! comparison. Only the shadow below uses trailing directories.
            structure = b%directory_offset-b%sparse_offset
            directory = b%data_offset-b%directory_offset
            segment = min(b%contribution_count,int(h%segment_capacity,int64))
            encoded = sparse_segment_length(segment)
            window = 12_int64*min(read_capacity,h%segment_capacity)
            ends = merge(4*(b%local_columns+1),0_int64,parallel)
            ! Only MPI allocates its partners and end offsets before select_block.
            load = 0
            if (parallel) load = 4*b%sparse_positions+8_int64*(n+1_int64)+ends
        end associate
        live = 0
        if (angular_input%block > 0) live = angular_input%current%data_offset-angular_input%current%sparse_offset
        old_segment = 0
        if (allocated(angular_input%values)) old_segment = 12*size(angular_input%values,kind=int64)
        if (angular_input%file%header%order_kind/=1) then
            layout=measure_reader(block)
            decode=0
            if (angular_input%block/=block) decode=remaining(layout%decode,reader_arrays())
            reader=remaining(layout%arrays,reader_arrays())
            window=layout%assembly_work
            encoded=0
            call complete(plan,decode,reader)
            if (present(shadow)) shadow=plan
            return
        end if
        if (compare .or. present(shadow)) then
            layout = measure_reader(block)
            model = plan
            if (layout%decode >= 0) then
                decode = 0
                if (angular_input%block /= block) decode = remaining(layout%decode,reader_arrays())
                reader = remaining(layout%arrays+max(old_segment,layout%segment),reader_arrays()+old_segment)
                call complete(model,decode,reader)
            else
                model%assembly = -1
            end if
            if (present(shadow)) shadow = model
        end if
        decode = 0
        if (angular_input%block /= block) decode = remaining(max(2*structure,structure+2*directory),live)
        reader = remaining(structure+directory+max(old_segment,12*segment),live+old_segment)
        call complete(plan,decode,reader)
        if (compare) then
            write(error_unit,'(*(g0))') 'memory stage=solver_model rank=',angular_input%file%header%rank,' block=',block, &
                ' mode=',trim(plan%stage),' roots=',roots,' levels=',levels,' warm=',plan%warm,' limit=',plan%limit, &
                ' legacy_B=',trim(observation(plan%peak())),' modeled_B=',trim(observation(model%peak())), &
                ' assembly_B=',trim(observation(model%assembly)),' initial_B=',model%initial, &
                ' iteration_B=',model%iteration,' results_B=',model%results,' matrix_B=',plan%matrix,' ends_B=',ends, &
                ' reader_arrays_B=',reader_arrays(),' previous_segment_B=',old_segment, &
                ' sparse_B=',trim(observation(layout%sparse)),' directory_B=',trim(observation(layout%directory)), &
                ' window_B=',window,' encoded_B=',encoded
        end if
    contains
        subroutine complete(result,load_extra,retained)
            type(solver_requirements), intent(inout) :: result
            integer(int64), intent(in) :: load_extra,retained
            integer(int64) :: output
            result%assembly = max(load+load_extra,result%matrix+ends+retained+window+encoded)
            if (checking) then
                result%results = checked_add(result%matrix,retained+8_int64*n)
                return
            end if
            result%initial = checked_add(result%initial,retained)
            if (result%iteration > 0) result%iteration = checked_add(result%iteration,retained)
            output = merge(mixing_write_bytes(n,levels),0_int64,owner)
            if (detail) output = max(output,8_int64*n)
            result%results = result%matrix+retained+output
        end subroutine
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

    subroutine matrix_boundary(operation,block,iteration,columns,previous)
        use sparse_hamiltonian_storage, only: matrix_partner_indices,stored_segment_end_offsets,hamiltonian_values
        use eigenstate_expansions, only: csf_mixing_coefficients
        character(*), intent(in) :: operation
        integer, intent(in) :: block,iteration
        integer, optional, intent(in) :: columns(:)
        integer(int64), optional, intent(in) :: previous
        integer(int64) :: matrix,ends,segment,mixing,old_mixing

        if (memory_report_mode() /= 2) return
        matrix = 0
        ends = 0
        segment = 0
        mixing = 0
        old_mixing = 0
        if (present(previous)) old_mixing = previous
        if (allocated(matrix_partner_indices)) matrix = 4*size(matrix_partner_indices,kind=int64)
        if (allocated(stored_segment_end_offsets)) matrix = matrix+8*size(stored_segment_end_offsets,kind=int64)
        if (allocated(hamiltonian_values)) matrix = matrix+8*size(hamiltonian_values,kind=int64)
        if (present(columns)) ends = 4*size(columns,kind=int64)
        if (allocated(angular_input%values)) segment = 12*size(angular_input%values,kind=int64)
        if (allocated(csf_mixing_coefficients)) mixing = 8*size(csf_mixing_coefficients,kind=int64)
        write(error_unit,'(*(g0))') 'memory stage=matrix_objects operation=',operation,' rank=',angular_input%file%header%rank, &
            ' block=',block,' iteration=',iteration,' matrix_B=',matrix,' ends_B=',ends,' segment_B=',segment, &
            ' reader_arrays_B=',reader_arrays(),' mixing_B=',mixing,' previous_mixing_B=',old_mixing
        call report_memory_boundary(operation,angular_input%file%header%rank,block)
    end subroutine
end module mcdhf_solver_memory
