! Own the active CSF descriptor arrays, with one copy per MPI shared-memory domain.
module mpi_csf_storage
    use iso_c_binding, only: c_f_pointer, c_loc, c_ptr
    use iso_fortran_env, only: int8, int64
    use mpi_f08
    use mpi_element_counts, only: max_mpi_count
    use mpi_io_errors, only: fail_input_io_mpi
    use csf_quantum_queries, only: bind_shared_csf_descriptors, clear_shared_csf_descriptors, shared_csf_occupations
    use grasp_parameters, only: max_orbitals, csf_angular_code_count
    implicit none (type, external)

    private
    public :: prepare_pool, allocate_bytes, map_pool, publish_pool, release_pool, select_default

    type, public :: csf_storage
        integer :: csf_count = 0
        character(len=64) :: basis_ids(2) = ""
        integer, allocatable :: block_ends(:)
        integer(int8), pointer, contiguous :: occupations(:,:) => null()
        integer(int8), pointer, contiguous :: subshell_codes(:,:,:) => null()
        integer(int8), pointer, contiguous :: angular_codes(:,:) => null()
        type(mpi_comm), private :: shared_comm = mpi_comm_null, leader_comm = mpi_comm_null
        type(mpi_win), private :: descriptor_window = mpi_win_null
        integer(int8), pointer, contiguous, private :: descriptor_bytes(:) => null()
    contains
        procedure :: bind => bind_pool
        procedure :: publish => publish_pool
        procedure :: release => release_pool
        procedure :: bytes => pool_bytes
    end type csf_storage

    type, public :: csf_layout
        integer :: world_rank, shared_domain_rank, shared_domain_process_count, csf_count
        integer(mpi_address_kind) :: occupation_bytes, subshell_bytes, total_bytes
        logical :: with_coupling
    end type

    integer, public, protected :: local_csf_ranks = 1
contains
    integer(int64) function pool_bytes(pool) result(bytes)
        class(csf_storage), intent(in) :: pool
        bytes = 0
        if (associated(pool%descriptor_bytes)) bytes = size(pool%descriptor_bytes,kind=int64)
    end function

    subroutine select_default(pool,layout)
        class(csf_storage), intent(in) :: pool
        type(csf_layout), intent(in) :: layout
        call pool%bind()
        local_csf_ranks = layout%shared_domain_process_count
    end subroutine

    ! All world ranks participate. Rank zero fills the pool before publication.
    subroutine prepare_pool(pool,csf_count,occupation_only,layout)
        class(csf_storage), asynchronous, intent(inout) :: pool
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only
        type(csf_layout), intent(out) :: layout
        integer :: leader_communicator_color, mpi_return_code

        layout%csf_count = csf_count
        if (associated(pool%descriptor_bytes) .or. layout%csf_count < 1) &
            call fail_input_io_mpi(0, 0, "Invalid shared CSF allocation")
        layout%with_coupling = .true.
        if (present(occupation_only)) layout%with_coupling = .not. occupation_only
        layout%occupation_bytes = int(max_orbitals,mpi_address_kind)*layout%csf_count
        layout%subshell_bytes = 3*layout%occupation_bytes
        layout%total_bytes = layout%occupation_bytes
        if (layout%with_coupling) layout%total_bytes = layout%occupation_bytes + layout%subshell_bytes &
            + int(csf_angular_code_count,mpi_address_kind)*layout%csf_count

        call MPI_Comm_rank(mpi_comm_world, layout%world_rank, mpi_return_code)
        call check_status(mpi_return_code, "get world rank")
        call MPI_Comm_split_type(mpi_comm_world, mpi_comm_type_shared, layout%world_rank, &
            mpi_info_null, pool%shared_comm, mpi_return_code)
        call check_status(mpi_return_code, "split shared-memory domains")
        call MPI_Comm_rank(pool%shared_comm, layout%shared_domain_rank, mpi_return_code)
        call check_status(mpi_return_code, "get shared-memory rank")
        call MPI_Comm_size(pool%shared_comm, layout%shared_domain_process_count, mpi_return_code)
        call check_status(mpi_return_code, "get shared-memory rank count")
        leader_communicator_color = merge(0, mpi_undefined, layout%shared_domain_rank == 0)
        call MPI_Comm_split(mpi_comm_world, leader_communicator_color, layout%world_rank, &
            pool%leader_comm, mpi_return_code)
        call check_status(mpi_return_code, "split shared-memory leaders")

    end subroutine

    subroutine allocate_bytes(pool,layout,status)
        class(csf_storage), asynchronous, intent(inout) :: pool
        type(csf_layout), intent(in) :: layout
        integer, intent(out) :: status
        integer(mpi_address_kind) :: locally_allocated_bytes
        type(c_ptr) :: local_address
        if (layout%shared_domain_process_count == 1) then
            allocate(pool%descriptor_bytes(layout%total_bytes),stat=status)
        else
            locally_allocated_bytes = merge(layout%total_bytes,0_mpi_address_kind,layout%shared_domain_rank == 0)
            call MPI_Win_allocate_shared(locally_allocated_bytes,1,mpi_info_null,pool%shared_comm, &
                local_address,pool%descriptor_window,status)
        end if
    end subroutine

    subroutine map_pool(pool,layout,status)
        class(csf_storage), asynchronous, intent(inout) :: pool
        type(csf_layout), intent(in) :: layout
        integer, intent(in) :: status
        integer :: mpi_return_code, displacement_unit
        integer(mpi_address_kind) :: mapped_window_bytes, memory_model
        logical :: memory_model_present
        type(c_ptr) :: pool_address
        if (layout%shared_domain_process_count == 1) then
            call check_status(status, "allocate local CSF arrays")
        else
            call check_status(status, "allocate shared CSF window")
            call MPI_Win_get_attr(pool%descriptor_window, mpi_win_model, memory_model, memory_model_present, mpi_return_code)
            call check_status(mpi_return_code, "check shared CSF window memory model")
            if (.not. memory_model_present) call fail_input_io_mpi(0, 0, "Missing shared CSF window memory model")
            if (memory_model /= mpi_win_unified) call fail_input_io_mpi(0, 0, "Shared CSF window requires unified memory")
            call MPI_Win_shared_query(pool%descriptor_window, 0, mapped_window_bytes, displacement_unit, pool_address, &
                mpi_return_code)
            call check_status(mpi_return_code, "map shared CSF window")
            if (mapped_window_bytes < layout%total_bytes) call fail_input_io_mpi(0, 0, "Shared CSF window is too small")
            call c_f_pointer(pool_address, pool%descriptor_bytes, [layout%total_bytes])
            call MPI_Win_lock_all(0, pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "open shared CSF window epoch")
        end if

        call c_f_pointer(c_loc(pool%descriptor_bytes(1)), pool%occupations, [max_orbitals,layout%csf_count])
        if (layout%with_coupling) then
            call c_f_pointer(c_loc(pool%descriptor_bytes(layout%occupation_bytes+1)), pool%subshell_codes, &
                [max_orbitals,3,layout%csf_count])
            call c_f_pointer(c_loc(pool%descriptor_bytes(layout%occupation_bytes+layout%subshell_bytes+1)), &
                pool%angular_codes, &
                [csf_angular_code_count,layout%csf_count])
        end if
        pool%csf_count = layout%csf_count
    end subroutine

    subroutine bind_pool(pool)
        class(csf_storage), intent(in) :: pool

        if (.not. associated(pool%occupations)) call fail_input_io_mpi(0, 0, "Cannot bind an empty CSF pool")
        call bind_shared_csf_descriptors(pool%occupations, pool%subshell_codes, pool%angular_codes)
    end subroutine bind_pool

    ! Broadcast only between domain leaders, then publish the bytes to local readers.
    subroutine publish_pool(pool)
        class(csf_storage), asynchronous, intent(inout) :: pool
        integer :: mpi_return_code
        integer(mpi_address_kind) :: first_byte, last_byte, total_bytes

        if (pool%leader_comm /= mpi_comm_null) then
            total_bytes = int(pool%bytes(),mpi_address_kind)
            first_byte = 1
            do while (first_byte <= total_bytes)
                last_byte = min(total_bytes, first_byte+int(max_mpi_count,mpi_address_kind)-1)
                call MPI_Bcast(pool%descriptor_bytes(first_byte:last_byte), int(last_byte-first_byte+1), mpi_integer1, &
                    0, pool%leader_comm, mpi_return_code)
                call check_status(mpi_return_code, "broadcast shared CSF data between domains")
                first_byte = last_byte+1
            end do
        end if
        if (pool%descriptor_window /= mpi_win_null) then
            call MPI_F_sync_reg(pool%descriptor_bytes)
            call MPI_Win_sync(pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "publish shared CSF stores")
            call MPI_Barrier(pool%shared_comm, mpi_return_code)
            call check_status(mpi_return_code, "wait for shared CSF publication")
            call MPI_Win_sync(pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "refresh shared CSF loads")
            call MPI_F_sync_reg(pool%descriptor_bytes)
        end if
    end subroutine publish_pool

    subroutine release_pool(pool)
        class(csf_storage), asynchronous, intent(inout) :: pool
        integer :: mpi_return_code

        if (.not. associated(pool%descriptor_bytes)) return
        if (associated(shared_csf_occupations, pool%occupations)) call clear_shared_csf_descriptors()
        nullify(pool%occupations, pool%subshell_codes, pool%angular_codes)
        if (pool%descriptor_window /= mpi_win_null) then
            call MPI_F_sync_reg(pool%descriptor_bytes)
            call MPI_Win_sync(pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "finish shared CSF loads")
            call MPI_Barrier(pool%shared_comm, mpi_return_code)
            call check_status(mpi_return_code, "wait for shared CSF readers")
            call MPI_Win_unlock_all(pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "close shared CSF window epoch")
            call MPI_Win_free(pool%descriptor_window, mpi_return_code)
            call check_status(mpi_return_code, "free shared CSF window")
            nullify(pool%descriptor_bytes)
        else
            deallocate(pool%descriptor_bytes)
        end if
        if (pool%leader_comm /= mpi_comm_null) then
            call MPI_Comm_free(pool%leader_comm, mpi_return_code)
            call check_status(mpi_return_code, "free shared CSF leader communicator")
        end if
        call MPI_Comm_free(pool%shared_comm, mpi_return_code)
        call check_status(mpi_return_code, "free shared CSF domain communicator")
        if (allocated(pool%block_ends)) deallocate(pool%block_ends)
        pool%csf_count = 0
        pool%basis_ids = ""
    end subroutine release_pool

    subroutine check_status(status, operation)
        integer, intent(in) :: status
        character(*), intent(in) :: operation

        if (status /= mpi_success) call fail_input_io_mpi(status, 0, operation)
    end subroutine check_status
end module mpi_csf_storage
