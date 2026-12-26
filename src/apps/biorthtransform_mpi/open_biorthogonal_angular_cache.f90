! Open the saved angular coefficients for the biorthogonal transformation when they can be reused.
module open_biorthogonal_angular_cache_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_biorthogonal_angular_cache
contains

    subroutine open_biorthogonal_angular_cache(state_name, state_side, cache_key, cache_available)
        use biorthogonal_state_files, only: biorthogonal_cache_path
        use biorthogonal_angular_cache, only: angular_cache_key, current_cache_key, probe_cache_file, open_cache_file
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use calculation_input_defaults, only: angular_output_dump_flag
        use mpi_state, only: mpi_process_count, mpi_rank
        character(:), allocatable :: path
        character(*), intent(in) :: state_name
        integer, intent(in) :: state_side
        type(angular_cache_key), intent(out) :: cache_key
        logical, intent(out) :: cache_available

        path = biorthogonal_cache_path(state_name)
        cache_key = current_cache_key(state_side, mpi_process_count, mpi_rank)
        call probe_cache_file(path, cache_key, biorthogonal_angular_unit, cache_available)
        if (mpi_process_count > 1) call agree_generation(cache_key, cache_available)
        call open_cache_file(path, cache_key, angular_output_dump_flag == 1, &
            biorthogonal_angular_unit, cache_available)
    end subroutine open_biorthogonal_angular_cache

    subroutine agree_generation(key, hit)
        use iso_fortran_env, only: int64, error_unit
        use biorthogonal_angular_cache, only: angular_cache_key
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use calculation_input_defaults, only: angular_output_dump_flag
        use mpi_state, only: mpi_process_count, mpi_rank
        use mpi_f08, only: mpi_allgather, mpi_integer8, mpi_bcast, mpi_success, mpi_comm_world
        use mpi_io_errors, only: fail_input_io_mpi
        use posix_services, only: read_random_identity
        type(angular_cache_key), intent(inout) :: key
        logical, intent(inout) :: hit
        integer(int64) :: generations(2,mpi_process_count), common(2)
        integer :: i, status
        character(512) :: message

        ! A missing shard may join a consistent set. Two surviving generations require a full rebuild.
        call mpi_allgather(key%generation,2,mpi_integer8,generations,2,mpi_integer8,mpi_comm_world,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Gathering biorthogonal cache generations")
        common = 0_int64
        do i = 1,mpi_process_count
            if (all(generations(:,i) == 0_int64)) cycle
            if (all(common == 0_int64)) common = generations(:,i)
            if (any(common /= generations(:,i))) then
                if (hit) close(biorthogonal_angular_unit)
                if (mpi_rank == 0) write(error_unit,'(a)') "Rebuilding mixed biorthogonal cache generations"
                hit = .false.
                common = 0_int64
                exit
            end if
        end do
        if (all(common == 0_int64) .and. angular_output_dump_flag == 1) then
            if (mpi_rank == 0) then
                call read_random_identity(common,status,message)
                if (status /= 0) call fail_input_io_mpi(status,-1,"Creating biorthogonal generation: "//trim(message))
                if (all(common == 0_int64)) call fail_input_io_mpi(1,-1,"Empty biorthogonal generation")
            end if
            call mpi_bcast(common,2,mpi_integer8,0,mpi_comm_world,status)
            if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Broadcasting biorthogonal generation")
        end if
        key%generation = common
    end subroutine
end module open_biorthogonal_angular_cache_interface
