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
    use angular_output, only: angular_writer
    use angular_window_writer, only: window_builder
    use memory_ledger, only: memory_object
    use memory_settings, only: memory_report_mode,report_memory_boundary
    implicit none (type,external)
    private
    public :: angular_boundary,angular_snapshot
    type(memory_object), public :: serial_descriptors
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

    subroutine angular_boundary(operation,output,tiles,structure,shared_bytes)
        character(*), intent(in) :: operation
        type(angular_writer), intent(in) :: output
        type(window_builder), intent(in) :: tiles
        type(sparse_columns), intent(in) :: structure
        integer(int64), optional, intent(in) :: shared_bytes
        integer(int64) :: arrays,sparse,groups,kernel

        if (memory_report_mode() /= 2) return
        call angular_snapshot(operation,output%header%rank,output%block,shared_bytes)
        ! Prefix temporaries are gone, but the writer retains its reusable workspace.
        arrays = tiles%scratch_bytes()
        if (allocated(tiles%input%key)) arrays = arrays+20*size(tiles%input%key,kind=int64)
        groups = 0
        if (allocated(tiles%keys)) groups = 12*size(tiles%keys,kind=int64)
        if (allocated(output%current%channel_offsets)) &
            groups = groups+8*size(output%current%channel_offsets,kind=int64)
        kernel = 0
        if (allocated(angular_coefficients)) kernel = 8*size(angular_coefficients,kind=int64)
        if (allocated(angular_coefficient_labels)) kernel = kernel+4*size(angular_coefficient_labels,kind=int64)
        sparse = 0
        if (allocated(structure%rows)) sparse = 4*size(structure%rows,kind=int64)
        if (allocated(structure%ends)) sparse = sparse+4*size(structure%ends,kind=int64)
        write(error_unit,'(*(g0))') 'memory stage=angular_objects operation=',operation,' rank=',output%header%rank, &
            ' block=',output%block,' channel=0 frames_B=0 intervals_B=0 arrays_B=',arrays, &
            ' segment_B=0 sparse_B=',sparse,' kernel_B=',kernel,' parent_B=0 groups_B=',groups
    end subroutine
end module angular_lifetime
