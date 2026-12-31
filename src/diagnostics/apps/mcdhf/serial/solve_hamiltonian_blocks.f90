module solve_hamiltonian_blocks_interface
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
    use diagonalize_hamiltonian_block_interface, only: diagonalize_hamiltonian_block
    use solver_memory, only: check_serial_solver
    use scf_detail, only: detailed_scf
    use scf_diagnostics, only: report_block_residuals,local_hamiltonian_square
    use sparse_hamiltonian_storage, only: hamiltonian_values,stored_matrix_element_count
    use memory_ledger, only: memory_object
    use mcdhf_solver_memory, only: matrix_boundary
    use angular_verification, only: log_matrix
    use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix
    use solver_profile, only: solver_now,solver_profile_enabled,record_solver_stage
    implicit none (type, external)
    private
    public :: solve_hamiltonian_blocks
contains
    subroutine solve_hamiltonian_blocks(first_davidson_solve,options,iteration,assess)
        logical, intent(in) :: first_davidson_solve
        type(davidson_options), intent(in) :: options
        type(solver_requirements) :: plan
        type(scf_block) :: b
        real(real64), allocatable :: previous(:)
        real(real64) :: local
        integer :: block
        integer, parameter :: mpi_rank=0,mpi_process_count=1
        integer, intent(in) :: iteration
        logical, optional, intent(in) :: assess
        logical :: checking
        real(real64) :: square,started
        integer(int64) :: previous_bytes,index_bytes
        type(memory_object) :: previous_mix,indices,values

        previous_bytes=0
        checking=.false.
        if (present(assess)) checking=assess
        if (checking.and..not.first_hamiltonian_solve) error stop "Assessment requires fresh Hamiltonian workspace"

        if (.not.first_hamiltonian_solve) then
            plan=solver_requirements(stage="previous_mixing")
            if (mpi_rank==0) plan%assembly=8_int64*mixing_coefficient_storage_size
            call check_serial_solver(plan,0)
            if (mpi_rank==0) then
                previous_bytes=8_int64*mixing_coefficient_storage_size
                call previous_mix%request("mixing_copy",mpi_rank,0,previous_bytes)
                call previous_mixing(previous)
                call previous_mix%acquire(0,promised=previous_bytes)
                call previous_mix%touch()
            end if
        end if
        do block=1,symmetry_block_count
            started=solver_now()
            call b%select_block(block,options,mpi_rank==0.and..not.first_davidson_solve)
            if (b%levels==0) then
                if (solver_profile_enabled()) call record_solver_stage("skipped_block_read",block,0,0, &
                    solver_now()-started,angular_input%file%blocks(block)%contribution_count,0_int64,source="matrix")
                cycle
            end if
            call matrix_boundary("matrix_before",block,iteration,previous=previous_bytes)
            plan=mcdhf_block_plan(block,b%roots,b%levels,options, &
                angular_input%file%header%segment_capacity,.false.,.true.,b%warm,.false.,.false.,detailed_scf,assess=checking)
            call check_serial_solver(plan,block)
            call angular_input%select_block(block)
            index_bytes=8_int64*(csf_count+1_int64)
            call indices%request("matrix_indices",mpi_rank,block,index_bytes)
            call b%allocate_offsets(mpi_rank,mpi_process_count,.false.)
            call indices%acquire(0,promised=index_bytes)
            call matrix_boundary("matrix_indices",block,iteration,previous=previous_bytes)
            if (solver_profile_enabled()) call record_solver_stage("sparse_structure_read",block,0,30, &
                solver_now()-started,stored_matrix_element_count,0_int64,source="matrix")
            call indices%touch()
            call values%request("matrix_values",mpi_rank,block,8_int64*stored_matrix_element_count)
            call allocate_values()
            call values%acquire(0,promised=8_int64*stored_matrix_element_count)
            call values%touch()
            started=solver_now()
            call assemble_hamiltonian_block(block,mpi_rank,mpi_process_count)
            call matrix_boundary("matrix_assembled",block,iteration,previous=previous_bytes)
            if (solver_profile_enabled()) call record_solver_stage("matrix_assembly",block,0,0,solver_now()-started, &
                source="matrix")
            call log_matrix("H",block,hamiltonian_values)
            local=local_diagonal_sum(mpi_rank,mpi_process_count)
            if (checking) then
                square=local_hamiltonian_square(csf_count,mpi_rank,mpi_process_count)
            else
                mean_energy_by_block(block)=local/csf_count
            end if
            call shift_matrix(block,mpi_rank,mpi_process_count,mean_energy_by_block(block))
            call log_matrix("H_shifted",block,hamiltonian_values)
            if (checking) then
                call report_block_residuals(multiply_sparse_symmetric_matrix,iteration,block,csf_count, &
                    b%offset,b%first,b%levels,mpi_rank==0,sqrt(square))
                call release_block_matrix(block,iteration,previous_bytes,b%rows,values,indices)
                cycle
            end if
            started=solver_now()
            call diagonalize_hamiltonian_block(first_davidson_solve,block,b%csf_offset,b%first,b%offset, &
                total_csf_count,options,b%warm)
            if (solver_profile_enabled()) call record_solver_stage("diagonalization",block,0,0,solver_now()-started, &
                source="matrix")
            if (allocated(previous)) call b%damp(previous)
            if (mpi_rank==0) call b%write_results()
            if (detailed_scf) call report_block_residuals(multiply_sparse_symmetric_matrix,iteration,block,csf_count, &
                b%offset,b%first,b%levels,mpi_rank==0)
            call release_block_matrix(block,iteration,previous_bytes,b%rows,values,indices)
        end do
        if (checking) return
        call previous_mix%release()
        first_hamiltonian_solve=.false.
    end subroutine
end module solve_hamiltonian_blocks_interface
