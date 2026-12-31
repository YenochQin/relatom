module solve_hamiltonian_blocks_mpi_interface
    use iso_fortran_env, only: int64,real64
    use solver_memory, only: solver_requirements
    use scf_hamiltonian, only: scf_block, previous_mixing, allocate_values, local_diagonal_sum, shift_matrix
    use mcdhf_solver_memory, only: mcdhf_block_plan, release_block_matrix
    use solver_dimensions, only: davidson_options
    use scf_iteration_state, only: first_hamiltonian_solve
    use angular_solver_input, only: angular_input
    use orbital_csf_basis, only: csf_count
    use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size
    use block_mean_energies, only: mean_energy_by_block
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
    use diagonalize_hamiltonian_block_mpi_interface, only: diagonalize_hamiltonian_block_mpi
    use mpi_davidson_exchange, only: broadcast_values, check_mpi
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_rank,mpi_process_count,mpi_bcast,mpi_logical,mpi_comm_world,mpi_error_code, &
        mpi_allreduce,mpi_sum,mpi_double_precision,mpi_barrier
    use eigenstate_expansions, only: shifted_eigenvalues,csf_mixing_coefficients
    use scf_detail, only: detailed_scf
    use scf_diagnostics, only: report_block_residuals,local_hamiltonian_square
    use sparse_hamiltonian_storage, only: hamiltonian_values,stored_matrix_element_count
    use memory_ledger, only: memory_object
    use mcdhf_solver_memory, only: matrix_boundary
    use angular_verification, only: log_matrix
    use mpi_davidson_checks, only: diagnostics_enabled
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use rmcdhf_mcp_io, only: read_batch_records, select_sparse, profile_indexed_matrix_skip, mcp_now, profile_stage
    use mcp_density_contractions, only: record_solver_workspace
    use debug_output_settings, only: general_debug_flags
    implicit none (type, external)
    private
    public :: solve_hamiltonian_blocks_mpi
contains
    subroutine solve_hamiltonian_blocks_mpi(first_davidson_solve,options,iteration,assess)
        logical, intent(in) :: first_davidson_solve
        type(davidson_options), intent(in) :: options
        type(solver_requirements) :: plan
        type(scf_block) :: b
        real(real64), allocatable :: previous(:)
        real(real64) :: local
        integer :: block
        real(real64) :: total
        integer, intent(in) :: iteration
        logical, optional, intent(in) :: assess
        logical :: checking
        real(real64) :: square,started
        integer(int64) :: previous_bytes,index_bytes
        type(memory_object) :: previous_mix,indices,values
        logical :: checks
        type(memory_object) :: ends

        previous_bytes=0
        checking=.false.
        if (present(assess)) checking=assess
        if (checking.and..not.first_hamiltonian_solve) error stop "Assessment requires fresh Hamiltonian workspace"
        checks=diagnostics_enabled()

        if (.not.first_hamiltonian_solve) then
            plan=solver_requirements(stage="previous_mixing")
            if (mpi_rank==0) plan%assembly=8_int64*mixing_coefficient_storage_size
            call check_mpi_solver(plan,0)
            if (mpi_rank==0) then
                previous_bytes=8_int64*mixing_coefficient_storage_size
                call previous_mix%request("mixing_copy",mpi_rank,0,previous_bytes)
                call previous_mixing(previous,abort_input_mpi)
                call previous_mix%acquire(0,promised=previous_bytes)
                call previous_mix%touch()
            end if
        end if
        do block=1,symmetry_block_count
            started=mcp_now()
            call b%select_block(block,options,mpi_rank==0.and..not.first_davidson_solve)
            if (b%levels==0) then
                call profile_indexed_matrix_skip(block)
                call profile_stage("matrix_skipped",0,block,started)
                cycle
            end if
            call mpi_bcast(b%warm,1,mpi_logical,0,mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF preflight basis selection")
            call matrix_boundary("matrix_before",block,iteration,previous=previous_bytes)
            plan=mcdhf_block_plan(block,b%roots,b%levels,options, &
                read_batch_records,.true.,mpi_rank==0,b%warm,checks,general_debug_flags(3),detailed_scf,assess=checking)
            call check_mpi_solver(plan,block)
            call record_solver_workspace(plan%peak())
            call select_sparse(block,"matrix")
            index_bytes=8_int64*(csf_count+1_int64)
            call indices%request("matrix_indices",mpi_rank,block,index_bytes)
            call ends%request("matrix_columns",mpi_rank,block,4*(angular_input%file%blocks(block)%local_columns+1))
            call b%allocate_offsets(mpi_rank,mpi_process_count,.true.,abort_input_mpi)
            call indices%acquire(0,promised=index_bytes)
            call ends%acquire(0)
            call matrix_boundary("matrix_indices",block,iteration,b%columns,previous_bytes)
            call ends%touch()
            call indices%touch()
            call values%request("matrix_values",mpi_rank,block,8_int64*stored_matrix_element_count)
            call allocate_values(abort_input_mpi)
            call values%acquire(0,promised=8_int64*stored_matrix_element_count)
            call values%touch()
            call assemble_hamiltonian_block(block,mpi_rank,mpi_process_count,b%columns)
            call matrix_boundary("matrix_assembled",block,iteration,b%columns,previous_bytes)
            deallocate(b%columns)
            call ends%release()
            call matrix_boundary("columns_released",block,iteration,previous=previous_bytes)
            call profile_stage("matrix_assembly",0,block,started)
            call log_matrix("H",block,hamiltonian_values)
            local=local_diagonal_sum(mpi_rank,mpi_process_count)
            started=mcp_now()
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF assembly barrier")
            call profile_stage("matrix_barrier",0,block,started)
            started=mcp_now()
            call mpi_allreduce(local,total,1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF average energy")
            call profile_stage("matrix_reduction",0,block,started)
            if (checking) then
                square=local_hamiltonian_square(csf_count,mpi_rank,mpi_process_count)
                call mpi_allreduce(square,total,1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_error_code)
                call check_mpi(mpi_error_code,"Saved Hamiltonian Frobenius norm")
                square=total
            else
                mean_energy_by_block(block)=total/csf_count
            end if
            call shift_matrix(block,mpi_rank,mpi_process_count,mean_energy_by_block(block))
            call log_matrix("H_shifted",block,hamiltonian_values)
            if (checking) then
                call report_block_residuals(multiply_mpi_sparse_matrix,iteration,block,csf_count, &
                    b%offset,b%first,b%levels,mpi_rank==0,sqrt(square))
                call release_block_matrix(block,iteration,previous_bytes,b%rows,values,indices)
                cycle
            end if
            call diagonalize_hamiltonian_block_mpi(first_davidson_solve,block,b%csf_offset,b%first,b%offset, &
                total_csf_count,options,b%warm)
            if (allocated(previous)) call b%damp(previous,abort_input_mpi)
            call broadcast_values(shifted_eigenvalues(b%first+1),int(b%levels,int64))
            call broadcast_values(csf_mixing_coefficients(b%offset+1),int(csf_count,int64)*b%levels)
            if (mpi_rank==0) call b%write_results(abort_input_mpi)
            if (detailed_scf) call report_block_residuals(multiply_mpi_sparse_matrix,iteration,block,csf_count, &
                b%offset,b%first,b%levels,mpi_rank==0)
            call release_block_matrix(block,iteration,previous_bytes,b%rows,values,indices)
        end do
        if (checking) return
        call previous_mix%release()
        first_hamiltonian_solve=.false.
    end subroutine
end module solve_hamiltonian_blocks_mpi_interface
