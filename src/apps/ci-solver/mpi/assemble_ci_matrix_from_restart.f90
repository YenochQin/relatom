! Compute the block energy shift and report the stored Hamiltonian statistics.
module assemble_ci_matrix_from_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix_from_restart
contains

    subroutine assemble_ci_matrix_from_restart(restart_header_status, max_rank_stored_element_count, closed_shell_breit_shift)
        ! Module dependencies
        use ci_report, only: report_ci_counts
        use calculation_file_units, only: summary_output_unit
        use mpi_davidson_exchange, only: check_mpi
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: block_matrix_element_cutoff, block_assembly_csf_count, block_stored_element_count
        use ci_assembly_counts, only: local_counts, n_counts, stored, combine_counts
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use mpi_state, only: mpi_allreduce, mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, &
            mpi_integer8, mpi_rank, mpi_gather, mpi_sum, mpi_process_count
        implicit none (type, external)

        ! Arguments
        integer, intent(in)        :: restart_header_status
        integer(int64), intent(out) :: max_rank_stored_element_count
        real(real64), intent(inout) :: closed_shell_breit_shift

        ! Local declarations
        integer(int64), allocatable :: parts(:,:)
        integer(int64) :: total(n_counts)
        real(real64) :: global_diagonal_sum

        ! A restart may have no newly assembled rows. Never reuse old angular counts.
        if (restart_header_status == 0) local_counts = 0
        local_counts(stored) = block_stored_element_count
        allocate(parts(n_counts,merge(mpi_process_count,1,mpi_rank==0)))
        call mpi_gather(local_counts,n_counts,mpi_integer8,parts,n_counts,mpi_integer8,0,mpi_comm_world,mpi_error_code)
        call check_mpi(mpi_error_code,"CI count gathering")
        if (mpi_rank==0) then
            call combine_counts(parts,total,max_rank_stored_element_count)
            if (restart_header_status /= 0) then
                call report_ci_counts(total,block_matrix_element_cutoff)
            else
                write(summary_output_unit,*) "Restart mode --- no report on radial integrals"
            end if
            write(summary_output_unit,'(a,i0)') "Global stored lower-triangle element count: ",total(stored)
        end if
        call mpi_bcast(max_rank_stored_element_count,1,mpi_integer8,0,mpi_comm_world,mpi_error_code)
        call check_mpi(mpi_error_code,"CI storage selection")

        ! Combine the diagonal sum with the closed-shell Breit shift from rank 0.
        call mpi_bcast (closed_shell_breit_shift, 1, mpi_double_precision, 0,         &
            mpi_comm_world, mpi_error_code)
        call check_mpi(mpi_error_code,"CI Breit shift")
        call mpi_allreduce (hamiltonian_energy_shift, global_diagonal_sum, 1, mpi_double_precision, &
            mpi_sum, mpi_comm_world, mpi_error_code)
        call check_mpi(mpi_error_code,"CI diagonal sum")
        hamiltonian_energy_shift = global_diagonal_sum / real(block_assembly_csf_count, kind=real64) + closed_shell_breit_shift

        if (mpi_rank == 0) then
            write (summary_output_unit,'("Maximum stored lower-triangle element count per rank: ",i0)') &
                & max_rank_stored_element_count
            write (summary_output_unit, *)
            write (summary_output_unit, '("Average energy = ",es20.12e3," Hartrees.")') hamiltonian_energy_shift
            write(summary_output_unit,'("CI_SHIFT_BITS ",i0,1x,z16.16)') block_assembly_csf_count, &
                transfer(hamiltonian_energy_shift,0_int64)
        end if


        return
    end subroutine assemble_ci_matrix_from_restart
end module assemble_ci_matrix_from_restart_interface
