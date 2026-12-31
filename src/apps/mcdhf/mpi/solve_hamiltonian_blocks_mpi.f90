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
    implicit none (type, external)
    private
    public :: solve_hamiltonian_blocks_mpi
contains
    subroutine solve_hamiltonian_blocks_mpi(first_davidson_solve,options)
        logical, intent(in) :: first_davidson_solve
        type(davidson_options), intent(in) :: options
        type(solver_requirements) :: plan
        type(scf_block) :: b
        real(real64), allocatable :: previous(:)
        real(real64) :: local
        integer :: block
        real(real64) :: total

        if (.not.first_hamiltonian_solve) then
            plan=solver_requirements(stage="previous_mixing")
            if (mpi_rank==0) plan%assembly=8_int64*mixing_coefficient_storage_size
            call check_mpi_solver(plan,0)
            if (mpi_rank==0) then
                call previous_mixing(previous,abort_input_mpi)
            end if
        end if
        do block=1,symmetry_block_count
            call b%select_block(block,options,mpi_rank==0.and..not.first_davidson_solve)
            if (b%levels==0) cycle
            call mpi_bcast(b%warm,1,mpi_logical,0,mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF preflight basis selection")
            plan=mcdhf_block_plan(block,b%roots,b%levels,options,.true.,mpi_rank==0,b%warm)
            call check_mpi_solver(plan,block)
            call angular_input%select_block(block)
            call b%allocate_offsets(mpi_rank,mpi_process_count,.true.,abort_input_mpi)
            call allocate_values(abort_input_mpi)
            call assemble_hamiltonian_block(block,mpi_rank,mpi_process_count,b%columns)
            deallocate(b%columns)
            local=local_diagonal_sum(mpi_rank,mpi_process_count)
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF assembly barrier")
            call mpi_allreduce(local,total,1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF average energy")
            mean_energy_by_block(block)=total/csf_count
            call shift_matrix(block,mpi_rank,mpi_process_count,mean_energy_by_block(block))
            call diagonalize_hamiltonian_block_mpi(first_davidson_solve,block,b%csf_offset,b%first,b%offset, &
                total_csf_count,options,b%warm)
            if (allocated(previous)) call b%damp(previous,abort_input_mpi)
            call broadcast_values(shifted_eigenvalues(b%first+1),int(b%levels,int64))
            call broadcast_values(csf_mixing_coefficients(b%offset+1),int(csf_count,int64)*b%levels)
            if (mpi_rank==0) call b%write_results(abort_input_mpi)
            call release_block_matrix(block,b%rows)
        end do
        first_hamiltonian_solve=.false.
    end subroutine
end module solve_hamiltonian_blocks_mpi_interface
