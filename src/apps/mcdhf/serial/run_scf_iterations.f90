module run_scf_iterations_interface
    use iso_fortran_env, only: real64,int64
    use scf_sweeps
    use scf_iteration_output, only: write_orbital_heading,write_iteration_heading
    use scf_report, only: report_result,report_details,report_stop,report_failure,report_radial_issue
    use radial_status, only: radial_issue
    use scf_occupations, only: check_occupations
    use scf_stopping, only: valid_scf_tolerance,scf_continue,energy_disabled
    use scf_policy, only: damping_policy
    use solver_memory, only: solver_requirements
    use solver_dimensions, only: davidson_options
    use mixing_file_format, only: close_mixing_stream
    use calculation_file_units, only: mixing_output_unit
    use atomic_calculation_state, only: working_tolerance
    use scf_iteration_state, only: maximum_scf_iterations,orbital_updates_per_scf_iteration,release_scf_workspace
    use angular_contractions, only: release_contractions,begin_density_epoch,reset_density_epochs
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
    use write_scf_radial_wavefunctions_interface, only: write_scf_radial_wavefunctions
    use finish_summary_interface, only: finish_summary
    use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
    use update_scf_mixing_interface, only: update_scf_mixing
    use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers
    use improve_orbital_interface, only: improve_orbital
    use orbital_csf_basis, only: csf_subshell_occupations
    use solver_memory, only: check_serial_solver
    implicit none (type, external)
    private
    public :: run_scf_iterations
contains
    subroutine run_scf_iterations(eol,path,options,sort_by_error)
        logical, intent(in) :: eol,sort_by_error
        character(*) :: path
        type(davidson_options), intent(in) :: options
        type(scf_sweep) :: sweep
        type(radial_issue) :: issue
        integer :: iteration,i,orbital,extra,limit
        integer :: update
        integer, parameter :: mpi_rank=0

        if (merge(0,-1,valid_scf_tolerance(working_tolerance))<0) then
            call report_failure("Invalid tolerance")
            error stop "SCF stop reason=invalid-tolerance"
        end if
        call reset_density_epochs()
        call initialize_sweeps(sweep,eol)
        if (eol) then
            call check_serial_solver(solver_requirements(stage="mixing", &
                assembly=mixing_bytes()),0)
            call allocate_mixing(.false.)
        end if
        call initialize_potentials(0)
        if (eol) then
            call solve_hamiltonian_blocks(.true.,options)
            call update_scf_mixing(sweep%energy)
            call sweep%evaluate_energy()
            if (sweep%energy_status<0) then
                call report_failure("Invalid energy")
                error stop "SCF stop reason=invalid-energy"
            end if
        else
            call begin_density_epoch()
        end if

        do iteration=1,maximum_scf_iterations
            sweep%iteration=iteration
            update=0
            call check_occupations(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                error stop "Invalid varied orbital occupation"
            end if
            if (mpi_rank==0) call write_iteration_heading(iteration)
            call calculate_lagrange_multipliers(eol)
            if (mpi_rank==0.and..not.sweep%frozen) call write_orbital_heading()
            do i=1,size(sweep%varied)
                orbital=sweep%varied(i)
                call improve_orbital(eol,orbital,sort_by_error,iteration,update,sweep%control)
            end do
            limit=max(0,orbital_updates_per_scf_iteration)
            do extra=0,limit
                orbital=next_extra()
                if (orbital<0) then
                    call report_failure("Invalid orbital")
                    error stop "SCF stop reason=invalid-orbital"
                end if
                sweep%orbital_passed=orbital==0
                if (sweep%orbital_passed.or.extra==limit) exit
                call improve_orbital(eol,orbital,sort_by_error,iteration,update,sweep%control)
            end do
            if (.not.enforce_orbital_orthogonality) then
                call orthogonalize_radial_orbitals()
            end if
            if (mpi_rank==0) then
                call write_scf_radial_wavefunctions(path)
            end if
            if (eol) then
                call release_contractions()
                call solve_hamiltonian_blocks(.false.,options)
                call update_scf_mixing(sweep%energy)
                call sweep%evaluate_energy()
                if (sweep%energy_status<0) then
                    call report_failure("Invalid energy")
                    error stop "SCF stop reason=invalid-energy"
                end if
            end if
            call sweep%decide()
            if (sweep%action<0) then
                call report_failure("Invalid decision")
                error stop "SCF stop reason=invalid-decision"
            end if
            if (sweep%action==scf_continue.and.damping_policy=="adaptive") then
                if (mpi_rank==0) call sweep%control%finish_sweep(iteration,working_tolerance)
            end if
            if (sweep%action==scf_continue) cycle
            if (mpi_rank==0) then
                call report_result(sweep%action,iteration,sweep%orbital_passed,sweep%energy_status,sweep%change)
                if (sweep%energy_status/=energy_disabled) call report_details()
                call report_stop(iteration,sweep%orbital_passed,sweep%energy_status,sweep%action)
            end if
            exit
        end do
        call release_contractions()
        call close_mixing_stream(mixing_output_unit)
        call finish_summary()
        call release_scf_workspace(eol)
        if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
    end subroutine
end module run_scf_iterations_interface
