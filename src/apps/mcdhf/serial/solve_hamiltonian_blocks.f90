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
    implicit none (type, external)
    private
    public :: solve_hamiltonian_blocks
contains
    subroutine solve_hamiltonian_blocks(first_davidson_solve,options)
        logical, intent(in) :: first_davidson_solve
        type(davidson_options), intent(in) :: options
        type(solver_requirements) :: plan
        type(scf_block) :: b
        real(real64), allocatable :: previous(:)
        real(real64) :: local
        integer :: block
        integer, parameter :: mpi_rank=0,mpi_process_count=1

        if (.not.first_hamiltonian_solve) then
            plan=solver_requirements(stage="previous_mixing")
            if (mpi_rank==0) plan%assembly=8_int64*mixing_coefficient_storage_size
            call check_serial_solver(plan,0)
            if (mpi_rank==0) then
                call previous_mixing(previous)
            end if
        end if
        do block=1,symmetry_block_count
            call b%select_block(block,options,mpi_rank==0.and..not.first_davidson_solve)
            if (b%levels==0) cycle
            plan=mcdhf_block_plan(block,b%roots,b%levels,options,.false.,mpi_rank==0,b%warm)
            call check_serial_solver(plan,block)
            call angular_input%select_block(block)
            call b%allocate_offsets(mpi_rank,mpi_process_count,.false.)
            call allocate_values()
            call assemble_hamiltonian_block(block,mpi_rank,mpi_process_count)
            local=local_diagonal_sum(mpi_rank,mpi_process_count)
            mean_energy_by_block(block)=local/csf_count
            call shift_matrix(block,mpi_rank,mpi_process_count,mean_energy_by_block(block))
            call diagonalize_hamiltonian_block(first_davidson_solve,block,b%csf_offset,b%first,b%offset, &
                total_csf_count,options,b%warm)
            if (allocated(previous)) call b%damp(previous)
            if (mpi_rank==0) call b%write_results()
            call release_block_matrix(block,b%rows)
        end do
        first_hamiltonian_solve=.false.
    end subroutine
end module solve_hamiltonian_blocks_interface
