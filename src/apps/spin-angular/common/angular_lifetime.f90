! Detail-only observations. Report array capacities separately from OS
! observations and the generation grant. No allocation advice or collectives.
module angular_lifetime
    use iso_fortran_env, only: int64,error_unit
    use angular_coefficient_buffer_state, only: angular_coefficient_labels,angular_coefficients
    use iso_c_binding, only: c_int64_t
    use memory_snapshot, only: observation
    use csf_coupling_data, only: csf_subshell_quantum_codes,csf_angular_codes
    use orbital_csf_basis, only: csf_subshell_occupations
    use angular_columns, only: sparse_columns
    use angular_output, only: angular_writer,angular_parent
    use angular_sparse_storage, only: angular_sparse_block
    use coefficient_staging, only: coefficient_channel
    use memory_settings, only: memory_report_mode,report_memory_boundary
    implicit none (type,external)
    private
    public :: angular_boundary,angular_snapshot
    interface
        subroutine heap_observation(vmas,used,idle,mapped) bind(c,name="angular_heap_observation")
            import c_int64_t
            implicit none (type,external)
            integer(c_int64_t), intent(out) :: vmas,used,idle,mapped
        end subroutine
    end interface
contains
    subroutine angular_snapshot(operation,rank,block,shared_bytes)
        character(*), intent(in) :: operation
        integer, intent(in) :: rank,block
        integer(int64), optional, intent(in) :: shared_bytes
        integer(int64) :: vmas,used,idle,mapped,private_csf,shared_csf

        if (memory_report_mode() /= 2) return
        call heap_observation(vmas,used,idle,mapped)
        call report_memory_boundary(operation,rank,block)
        private_csf = 0
        shared_csf = 0
        if (present(shared_bytes)) shared_csf = shared_bytes
        if (allocated(csf_subshell_occupations)) private_csf = size(csf_subshell_occupations,kind=int64)
        if (allocated(csf_subshell_quantum_codes)) private_csf = private_csf+size(csf_subshell_quantum_codes,kind=int64)
        if (allocated(csf_angular_codes)) private_csf = private_csf+size(csf_angular_codes,kind=int64)
        write(error_unit,'(*(g0))') 'memory stage=angular_heap operation=',operation,' rank=',rank,' block=',block, &
            ' vmas=',trim(observation(vmas)),' heap_used_B=',trim(observation(used)), &
            ' heap_free_B=',trim(observation(idle)),' heap_mmap_B=',trim(observation(mapped)), &
            ' private_csf_B=',private_csf,' shared_csf_mapping_B=',shared_csf
    end subroutine

    pure integer(int64) function directory_bytes(b) result(bytes)
        type(angular_sparse_block), intent(in) :: b
        bytes = 0
        if (allocated(b%labels)) bytes = bytes+4*size(b%labels,kind=int64)
        if (allocated(b%group_offsets)) bytes = bytes+8*size(b%group_offsets,kind=int64)
        if (allocated(b%channel_offsets)) bytes = bytes+8*size(b%channel_offsets,kind=int64)
    end function

    subroutine angular_boundary(operation,output,parent,channels,structure,channel,shared_bytes)
        character(*), intent(in) :: operation
        type(angular_writer), intent(in) :: output
        type(angular_parent), intent(in) :: parent
        type(coefficient_channel), intent(in) :: channels(:)
        type(sparse_columns), intent(in) :: structure
        integer, optional, intent(in) :: channel
        integer(int64), optional, intent(in) :: shared_bytes
        integer :: i,current
        integer(int64) :: frames,intervals,arrays,segment,sparse,reader,kernel
        character(48) :: label

        if (memory_report_mode() /= 2) return
        current = 0
        if (present(channel)) current = channel
        label = operation
        if (present(channel)) write(label,'(a,i0)') trim(operation)//'_',channel
        call angular_snapshot(trim(label),output%header%rank,output%block,shared_bytes)
        frames = 0
        intervals = 0
        arrays = 0
        do i = 1,size(channels)
            associate(ch=>channels(i))
                frames = frames+ch%runs%directory_bytes()
                intervals = intervals+ch%runs%resident_bytes()
                if (allocated(ch%labels)) arrays = arrays+20*size(ch%labels,kind=int64)
            end associate
        end do
        kernel = 0
        if (allocated(angular_coefficients)) kernel = 8*size(angular_coefficients,kind=int64)
        if (allocated(angular_coefficient_labels)) kernel = kernel+4*size(angular_coefficient_labels,kind=int64)
        segment = 0
        sparse = 0
        if (allocated(structure%rows)) sparse = 4*size(structure%rows,kind=int64)
        if (allocated(structure%ends)) sparse = sparse+4*size(structure%ends,kind=int64)
        associate(b=>output%current)
            if (allocated(b%positions)) segment = 12*size(b%positions,kind=int64)
            if (allocated(b%column_ends)) sparse = sparse+4*size(b%column_ends,kind=int64)
        end associate
        associate(b=>parent%dataset%current)
            reader = directory_bytes(b)
            if (allocated(b%column_ends)) reader = reader+4*size(b%column_ends,kind=int64)
            if (allocated(b%row_indices)) reader = reader+4*size(b%row_indices,kind=int64)
            if (allocated(parent%dataset%values)) reader = reader+12*size(parent%dataset%values,kind=int64)
        end associate
        write(error_unit,'(*(g0))') 'memory stage=angular_objects operation=',operation,' rank=',output%header%rank, &
            ' block=',output%block,' channel=',current,' frames_B=',frames,' intervals_B=',intervals, &
            ' arrays_B=',arrays,' segment_B=',segment,' sparse_B=',sparse,' kernel_B=',kernel, &
            ' parent_B=',reader,' groups_B=',directory_bytes(output%current)
    end subroutine
end module angular_lifetime
