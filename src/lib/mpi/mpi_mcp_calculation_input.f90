module mpi_mcp_calculation_input
    use iso_fortran_env, only: int64
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_comm_world
    use mpi_f08, only: mpi_bcast, mpi_integer8, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_work_paths, only: mpi_scratch_directory
    use calculation_state_files, only: mpi_rank_label
    use angular_reader, only: angular_dataset
    use angular_solver_input, only: angular_input, install_angular_metadata
    implicit none (type, external)
    private
    public :: open_calculation_mcp, open_angular_shards, angular_shard_path
contains
    function angular_shard_path(startup,root) result(path)
        character(*), intent(in) :: startup,root
        character(:), allocatable :: path
        path = mpi_scratch_directory(startup,root)//"/mpi_"//mpi_rank_label(mpi_rank)//".spin-angular"
    end function

    subroutine open_angular_shards(dataset,path,maximum_blocks)
        type(angular_dataset), intent(inout) :: dataset
        character(*), intent(in) :: path
        integer, intent(in) :: maximum_blocks
        integer(int64) :: identity(15+4*maximum_blocks), reference(15+4*maximum_blocks)
        integer :: status, i, j
        call dataset%open(path,mpi_rank,mpi_process_count,maximum_blocks)
        identity = 0
        associate(h=>dataset%file%header,b=>dataset%file%blocks)
            identity(:10) = [h%generation,h%block_count,h%csf_count,h%orbital_count,h%electron_count, &
                h%core_subshell_count,int(h%max_multipole_rank,int64),int(h%interaction_flags,int64), &
                int(h%segment_capacity,int64),transfer(h%cutoff,0_int64)]
            identity(15) = h%order_kind
            identity(11:14) = transfer(h%basis_sha256,[0_int64],4)
            do i = 1, size(b)
                j = 15+4*(i-1)
                identity(j+1:j+4) = [int(b(i)%two_j,int64),int(b(i)%parity,int64),b(i)%csf_count,b(i)%cutoff]
            end do
        end associate
        reference = identity
        call mpi_bcast(reference,size(reference),mpi_integer8,0,mpi_comm_world,status)
        if (status /= mpi_success .or. any(reference /= identity)) &
            call fail_input_io_mpi(status,dataset%file%unit,"inconsistent spin-angular shard generation, order or basis")
    end subroutine

    subroutine open_calculation_mcp(core,maximum_blocks,labels,path)
        integer, intent(out) :: core
        integer, intent(in) :: maximum_blocks
        character(8), intent(out) :: labels(maximum_blocks)
        character(*), intent(in) :: path
        call open_angular_shards(angular_input,path,maximum_blocks)
        call install_angular_metadata(core,labels)
    end subroutine
end module mpi_mcp_calculation_input
