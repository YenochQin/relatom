module transfer_driver
    use iso_fortran_env, only: int64
    use biorthogonal_transfers, only: emit_transfer_row
    use biorthogonal_staging, only: begin_staging
    use biorthogonal_budget, only: transfer_budget
    use biorthogonal_budget_mpi, only: plan_transfers
    use biorthogonal_angular_cache, only: angular_cache_key,start_cache_block,cache_output,cache_offsets
    use open_biorthogonal_angular_cache_interface, only: open_biorthogonal_angular_cache
    use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
    use biorthogonal_profile, only: profile_enabled,start_profile,report_cache,report_generation
    use calculation_input_defaults, only: angular_output_dump_flag
    use mpi_state, only: mpi_rank
    implicit none (type, external)
    private
    public :: open_transfer_cache
    type, public :: generation
        integer(int64), allocatable :: counts(:)
        integer(int64) :: visited=0, calls=0
    contains
        procedure :: begin,emit,write
    end type
contains
    subroutine open_transfer_cache(name,side,key,hit,plan)
        character(*), intent(in) :: name
        integer, intent(in) :: side
        type(angular_cache_key), intent(out) :: key
        logical, intent(out) :: hit
        type(transfer_budget), intent(out) :: plan
        call start_profile(side,mpi_rank)
        call open_biorthogonal_angular_cache(name,side,key,hit)
        if (profile_enabled) call report_cache(hit,angular_output_dump_flag==1)
        call plan_transfers(plan,side,hit)
    end subroutine

    subroutine begin(self,groups,plan)
        class(generation), intent(out) :: self
        integer, intent(in) :: groups
        type(transfer_budget), intent(inout) :: plan
        call plan%begin_block()
        call begin_staging(groups,plan%limit)
        allocate(self%counts(groups),source=0_int64)
    end subroutine

    subroutine emit(self,side,first,last,bra,groups)
        class(generation), intent(inout) :: self
        integer, intent(in) :: side,first,last,bra,groups(:)
        call emit_transfer_row(side,first,last,bra,groups,self%counts,self%visited,self%calls)
    end subroutine

    subroutine write(self,block,rows,plan)
        class(generation), intent(in) :: self
        integer, intent(in) :: block,rows
        type(transfer_budget), intent(in) :: plan
        call start_cache_block(block,rows)
        call sort_biorthogonal_mcp(self%counts,block,cache_output,cache_offsets(1:,block),plan)
        if (profile_enabled) call report_generation(block,rows,self%visited,self%calls,self%counts)
    end subroutine
end module transfer_driver
