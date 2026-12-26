! Synthetic sorted records only. Exercise the production writer without atomic kernels.
module budget_observations
    use iso_fortran_env, only: int64
    implicit none (type, external)
    integer :: samples = 0
contains
    integer(int64) function simulated_room(pressure)
        logical, optional, intent(in) :: pressure
        if (.not. present(pressure)) error stop "missing pressure check"
        if (.not. pressure) error stop "pressure disabled"
        samples = samples+1
        simulated_room = huge(0_int64)
        if (samples == 3) simulated_room = 0
    end function
end module

program angular_budget_probe
    use iso_fortran_env, only: int64,real64
    use iso_c_binding, only: c_size_t
    use budget_observations, only: samples, simulated_room
    use angular_output, only: angular_writer,angular_parent
    use angular_group_sort, only: sort_angular_channel,check_sort_storage
    use angular_reader, only: angular_dataset
    use angular_sort_budget, only: sort_policy,sort_limits,auto_policy,channel_capacity
    use angular_columns, only: sparse_columns
    use coefficient_staging, only: coefficient_channel,initialize_channels,seal_channels
    use memory_budget, only: mib
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    type(angular_writer), target :: output
    type(angular_dataset) :: published
    type(angular_parent) :: parent
    type(sparse_columns) :: structure
    type(coefficient_channel) :: channels(31:39)
    type(sort_limits) :: limits
    type(sort_policy) :: policy
    integer :: i,key,channel,groups,scenario
    integer(int64) :: grant
    character(32) :: name

#ifdef CACHE_WRAP_MALLOC
    interface
        subroutine fail_allocation(initial,bytes) bind(c)
            import c_size_t
            integer(c_size_t), value :: initial,bytes
        end subroutine
    end interface
    integer, parameter :: scenarios = 4
#else
    integer, parameter :: scenarios = 3
#endif
    do scenario = 1,scenarios
        write(name,'("case",i0,".spin-angular")') scenario
        call output%open(trim(name),0,1,77_int64,0,7,2,40,[2],0,repeat('a',64))
        call output%begin_block(1,2,1,0)
        policy = sort_policy(mode=auto_policy)
        grant = merge(64_int64,128_int64,scenario == 1)*mib
        output%sort_capacity = channel_capacity(9,1,0,1,policy,limits,grant,'host')
        output%adaptive = .true.
        call initialize_channels(channels,output%staging_path,0,1,4096,output%sort_capacity,.true.)
        channels(31)%sample_room => simulated_room
        samples = merge(0,10,scenario == 3)
        call structure%initialize(1,0,1,2,3,output%stream,output%next_position+4_int64)
        call structure%append(1,1,1)
        call structure%append(2,1,2)
        call structure%append(2,2,3)
        call structure%finish(3)
        call output%set_columns(structure%ends,structure%count)
        do i = 1,300000
#ifdef CACHE_WRAP_MALLOC
            if (scenario == 4 .and. i == 16385) call fail_allocation(0_c_size_t,131072_c_size_t)
#endif
            key = 1+mod(i,16)
            key = key*orbital_index_radix+17+mod(i/16,20)
            call channels(31)%append(2,2,key,real(i,real64))
        end do
        call seal_channels(channels)
        select case(scenario)
        case(1)
            if (channels(31)%batches /= 2) error stop "64 MiB spill"
        case(2)
            if (channels(31)%batches /= 0) error stop "128 MiB resident"
        case(3)
            if (samples /= 3 .or. channels(31)%capacity /= 16384 .or. channels(31)%batches /= 19) &
                error stop "pressure must freeze the first spilled frame width"
        case(4)
            if (channels(31)%capacity /= 16384 .or. channels(31)%batches /= 19) error stop "growth failure fallback"
        end select
        call check_sort_storage(output,parent,channels)
        do channel = 31,39
            call sort_angular_channel(output,parent,channels(channel),groups)
            if (channel == 31 .and. groups /= 320) error stop "directory growth"
        end do
        call output%end_block()
        call output%prepare_completion()
        call output%finish()
        call output%publish()
        call published%open(output%path,0,1,1)
        call published%select_block(1)
        if (published%current%contribution_count /= 300000) error stop "bad block"
        call output%verify_publication(published)
    end do
end program
