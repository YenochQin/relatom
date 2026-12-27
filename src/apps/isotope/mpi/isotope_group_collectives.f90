module isotope_group_collectives
    use iso_fortran_env, only: real64
    use mpi_f08
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory, open_memory_domain, close_memory_domain
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_settings, only: auto_policy
    use isotope_fixed_groups, only: group_elements, groups_on_rank, group_offset, &
        slot_count, group_bytes, report_group_layout, &
        group_values, allocate_groups, merge_groups
    implicit none (type, external)
    private
    public :: start_mpi_groups, gather_groups
contains
    subroutine start_mpi_groups(levels,points,root_only)
        integer, intent(in) :: levels,points
        logical, intent(in) :: root_only
        integer :: slots,ranks,status,mode,elements
        type(mpi_comm) :: domain
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: data
        type(group_identity) :: identity

        ranks = merge(1,mpi_process_count,root_only)
        slots = slot_count(mpi_rank,mpi_process_count,root_only)
        elements = group_elements(levels,points)
        if (elements == 0) call fail_input_io_mpi(0,-1,"Isotope group size exceeds MPI count capacity")
        request%mandatory = group_bytes(elements,slots)
        call open_memory_domain(domain,mode,auto_policy)
        call sample_memory(data,detail=mode == 2,identity=identity)
        call coordinate_memory(domain,data,identity,request,grant,"isotope-groups",0)
        call close_memory_domain(domain)
        if (grant%deficit > 0) call fail_input_io_mpi(0,-1,"Insufficient memory for 384 isotope groups")
        if (.not. root_only .or. mpi_rank == 0) then
            call allocate_groups(levels,points,mpi_rank,ranks,status)
            if (status /= 0) call fail_input_io_mpi(status,-1,"Cannot allocate 384 isotope groups")
        end if
        if (mode == 2) call report_group_layout(mpi_rank,mpi_process_count,root_only,elements,slots)
    end subroutine

    subroutine gather_groups()
        integer :: counts(0:mpi_process_count-1), offsets(0:mpi_process_count-1)
        integer :: rank, elements, status
        real(real64) :: unused(1)

        elements = size(group_values,1)*size(group_values,2)
        do rank = 0,mpi_process_count-1
            counts(rank) = elements*groups_on_rank(rank,mpi_process_count)
            offsets(rank) = elements*group_offset(rank,mpi_process_count)
        end do
        if (mpi_rank == 0) then
            call mpi_gatherv(mpi_in_place,0,mpi_double_precision,group_values,counts,offsets, &
                mpi_double_precision,0,mpi_comm_world,status)
        else
            call mpi_gatherv(group_values,counts(mpi_rank),mpi_double_precision,unused,counts,offsets, &
                mpi_double_precision,0,mpi_comm_world,status)
        end if
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Cannot gather isotope groups")
        if (mpi_rank == 0) call merge_groups()
    end subroutine
end module isotope_group_collectives
