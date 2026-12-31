module contraction_requirements
    use iso_fortran_env, only: int64
    use memory_settings, only: memory_policy, auto_policy
    use memory_budget, only: checked_add,checked_product,remaining,mib,unlimited
    use angular_solver_input, only: angular_input
    use grasp_parameters, only: max_orbitals
    use fixed_orbital_flags, only: is_orbital_fixed
    use potential_group_index, only: index_mode,index_demand
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: cache_requirements_for
    type, public :: cache_requirements
        integer(int64) :: groups=0, table=0, workspace=0, peak=0, demand=0
    end type
contains
    subroutine cache_requirements_for(policy,density_policy,needs,required)
        type(memory_policy), intent(in) :: policy
        character(*), intent(in) :: density_policy
        type(cache_requirements), intent(out) :: needs
        logical, optional, intent(in) :: required(:)
        integer :: block,orbitals,columns
        integer(int64) :: channels,masks,optional_peak,extra
        type(reader_layout) :: layout
        associate(h=>angular_input%file%header)
            channels = h%max_multipole_rank+2
            masks = 2_int64*h%orbital_count*(storage_size(.true.)/8)
        end associate
        ! The reader model includes any resident blocks and the current scratch space.
        do block = 1,size(angular_input%file%blocks)
            associate(b=>angular_input%file%blocks(block))
                needs%groups = checked_add(needs%groups,b%group_count)
                layout = measure_reader(block)
                if (density_policy == "direct") layout%contraction_work = layout%assembly_work+8*b%group_count
                needs%peak = max(needs%peak,layout%decode,layout%arrays+layout%contraction_work)
            end associate
        end do
        needs%workspace = checked_add(remaining(needs%peak,reader_arrays()),masks)
        needs%peak = checked_add(needs%peak,masks)
        optional_peak = 0
        needs%table = checked_add(checked_product(12_int64,needs%groups), &
            checked_product(16*channels,size(angular_input%file%blocks,kind=int64)))
        ! Indexes are built after the last block's temporary density has been released.
        ! Serial requests know the exact coverage. MPI plans before individual requests.
        if (index_mode/="scan" .and. needs%groups>0) then
            if (angular_input%file%header%orbital_count<1 .or. angular_input%file%header%orbital_count>max_orbitals) &
                call fail_file_io("Contraction budget",0,"Invalid orbital count for potential index")
            orbitals=int(angular_input%file%header%orbital_count)
            if (present(required)) then
                columns = count(required)
            else
                columns = max(1,count(.not.is_orbital_fixed(:orbitals)))
            end if
            extra=index_demand(needs%groups,orbitals,columns)
            if (extra>=0) optional_peak=max(optional_peak,extra)
        end if
        needs%demand = checked_add(needs%table,optional_peak)
        if (min(needs%demand,needs%workspace) < 0) call fail_file_io('Contraction budget',0,'Byte count overflow')
        if (policy%cap /= unlimited) needs%demand = min(needs%demand,policy%cap)
        if (policy%mode /= auto_policy .and. policy%cap == unlimited) needs%demand = min(needs%demand,64*mib)
    end subroutine
end module contraction_requirements
