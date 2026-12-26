! The angular reader and the Hamiltonian own distinct row and column arrays.
module mcdhf_solver_memory
    use iso_fortran_env, only: int64
    use solver_dimensions, only: davidson_options
    use solver_memory, only: solver_requirements, eigensolver_plan, mcdhf_sparse, mixing_write_bytes
    use memory_budget, only: checked_add, checked_product, remaining
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_segment_length
    implicit none (type, external)
    private
    public :: mcdhf_block_plan
contains
    function mcdhf_block_plan(block,roots,levels,options,read_capacity,parallel,owner,warm,checks,report,detail, &
            assess) result(plan)
        integer, intent(in) :: block,roots,levels,read_capacity
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm,checks,report,detail
        logical, optional, intent(in) :: assess
        logical :: checking
        type(solver_requirements) :: plan
        integer(int64) :: structure,directory,segment,encoded,window,ends,decode,reader,live,old_segment,load,output
        integer :: n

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
        decode = 0
        if (angular_input%block /= block) decode = remaining(max(2*structure,structure+2*directory),live)
        reader = remaining(structure+directory+max(old_segment,12*segment),live+old_segment)
        plan%assembly = max(load+decode,plan%matrix+ends+reader+window+encoded)
        if (checking) then
            plan%results = checked_add(plan%matrix,reader+8_int64*n)
            return
        end if
        plan%initial = checked_add(plan%initial,reader)
        if (plan%iteration > 0) plan%iteration = checked_add(plan%iteration,reader)
        output = merge(mixing_write_bytes(n,levels),0_int64,owner)
        if (detail) output = max(output,8_int64*n)
        plan%results = plan%matrix+reader+output
    end function
end module mcdhf_solver_memory
