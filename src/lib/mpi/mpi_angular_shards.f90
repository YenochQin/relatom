module mpi_angular_shards
    use iso_fortran_env, only: int64
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_comm_world
    use mpi_f08, only: mpi_bcast, mpi_integer8, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_work_paths, only: mpi_scratch_directory
    use calculation_state_files, only: mpi_rank_label
    use angular_dataset_files, only: angular_file
    implicit none (type, external)
    private
    public :: open_angular_shards, angular_shard_path
contains
    function angular_shard_path(startup,root) result(path)
        character(*), intent(in) :: startup,root
        character(:), allocatable :: path
        path = mpi_scratch_directory(startup,root)//"/mpi_"//mpi_rank_label(mpi_rank)//".spin-angular"
    end function

    subroutine open_angular_shards(dataset,path,maximum_blocks)
        class(angular_file), intent(inout) :: dataset
        character(*), intent(in) :: path
        integer, intent(in) :: maximum_blocks
        integer(int64) :: identity(19+4*maximum_blocks), reference(19+4*maximum_blocks)
        integer :: status, i, j
        call dataset%open(path,mpi_rank,mpi_process_count,maximum_blocks)
        identity = 0
        associate(h=>dataset%file%header,b=>dataset%file%blocks)
            identity(:10) = [h%generation,h%block_count,h%csf_count,h%orbital_count,h%electron_count, &
                h%core_subshell_count,int(h%max_multipole_rank,int64),int(h%interaction_flags,int64), &
                int(h%segment_capacity,int64),transfer(h%cutoff,0_int64)]
            identity(19) = h%order_kind
            identity(11:18) = transfer(h%basis_sha256,[0_int64],8)
            do i = 1, size(b)
                j = 19+4*(i-1)
                identity(j+1:j+4) = [int(b(i)%two_j,int64),int(b(i)%parity,int64),b(i)%csf_count,b(i)%cutoff]
            end do
        end associate
        reference = identity
        call mpi_bcast(reference,size(reference),mpi_integer8,0,mpi_comm_world,status)
        if (status /= mpi_success .or. any(reference /= identity)) &
            call fail_input_io_mpi(status,dataset%file%unit,"inconsistent spin-angular shard generation, order or basis")
    end subroutine

end module mpi_angular_shards
