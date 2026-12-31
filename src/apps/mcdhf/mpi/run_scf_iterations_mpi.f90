module run_scf_iterations_mpi_interface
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
    use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
    use update_scf_mixing_mpi_interface, only: update_scf_mixing_mpi
    use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
    use improve_orbital_mpi_interface, only: improve_orbital_mpi,sync_issue,abort_radial_update
    use mpi_state, only: mpi_comm,mpi_rank,mpi_bcast,mpi_integer,mpi_comm_world,mpi_success
    use scf_agreement, only: agree_scf_action
    use atomic_calculation_state, only: selected_level_count
    use level_symmetry_metadata, only: level_two_j_plus_one,level_parity_signs
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_io_errors, only: abort_input_mpi
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use contraction_budget, only: policy,density_policy
    use mcp_density_contractions, only: plan_density_epoch
    use mpi_memory_budget, only: open_cache_domain,close_memory_domain
    implicit none (type, external)
    private
    public :: run_scf_iterations_mpi
contains
    subroutine run_scf_iterations_mpi(eol,path,options,sort_by_error)
        logical, intent(in) :: eol,sort_by_error
        character(*) :: path
        type(davidson_options), intent(in) :: options
        type(scf_sweep) :: sweep
        type(radial_issue) :: issue
        integer :: iteration,i,orbital,extra,limit
        integer :: update
        type(mpi_comm) :: domain
        integer :: status

        call agree_scf_action(merge(0,-1,valid_scf_tolerance(working_tolerance)),sweep%iteration,"tolerance")
        call reset_density_epochs(parallel=.true.)
        call open_cache_domain(domain,policy%mode,policy%cap,merge(1,0,density_policy=="direct"))
        call initialize_sweeps(sweep,eol,abort_input_mpi)
        if (eol) then
            call check_mpi_solver(solver_requirements(stage="mixing", &
                assembly=mixing_bytes()+8_int64*selected_level_count),0)
            call allocate_mixing(.true.,abort_input_mpi)
        end if
        call initialize_potentials(64,abort_input_mpi)
        if (eol) then
            call solve_hamiltonian_blocks_mpi(.true.,options)
            call update_scf_mixing_mpi(sweep%energy)
            call sweep%evaluate_energy()
            call agree_scf_action(sweep%energy_status,sweep%iteration,"energy")
        else
            call begin_density_epoch()
        end if

        do iteration=1,maximum_scf_iterations
            sweep%iteration=iteration
            if (iteration==1.or.eol) call plan_density_epoch(domain)
            update=0
            call check_occupations(issue)
            call sync_issue(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                call abort_radial_update()
            end if
            if (mpi_rank==0) call write_iteration_heading(iteration)
            call calculate_lagrange_multipliers_mpi(eol)
            if (mpi_rank==0.and..not.sweep%frozen) call write_orbital_heading()
            do i=1,size(sweep%varied)
                orbital=sweep%varied(i)
                call improve_orbital_mpi(eol,orbital,sort_by_error,iteration,update,sweep%control)
            end do
            limit=max(0,orbital_updates_per_scf_iteration)
            call agree_scf_action(limit,sweep%iteration,"update-count")
            do extra=0,limit
                orbital=next_extra()
                if (extra==limit) orbital=min(1,orbital)
                call agree_scf_action(orbital,sweep%iteration,"orbital")
                sweep%orbital_passed=orbital==0
                if (sweep%orbital_passed.or.extra==limit) exit
                call improve_orbital_mpi(eol,orbital,sort_by_error,iteration,update,sweep%control)
            end do
            if (.not.enforce_orbital_orthogonality) then
                call orthogonalize_radial_orbitals()
            end if
            if (mpi_rank==0) then
                call write_scf_radial_wavefunctions(path)
            end if
            if (eol) then
                call release_contractions()
                call solve_hamiltonian_blocks_mpi(.false.,options)
                call update_scf_mixing_mpi(sweep%energy)
                call sweep%evaluate_energy()
                call agree_scf_action(sweep%energy_status,sweep%iteration,"energy")
            end if
            call sweep%decide()
            call agree_scf_action(sweep%action,sweep%iteration,"decision")
            if (sweep%action==scf_continue.and.damping_policy=="adaptive") then
                if (mpi_rank==0) call sweep%control%finish_sweep(iteration,working_tolerance)
                call mpi_bcast(sweep%control%mode,1,mpi_integer,0,mpi_comm_world,status)
                if (status/=mpi_success) call abort_input_mpi()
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
        call close_memory_domain(domain)
        if (mpi_rank==0) then
            call close_mixing_stream(mixing_output_unit,abort_input_mpi)
            call finish_summary()
        end if
        call release_scf_workspace(eol)
        if (eol) deallocate(level_two_j_plus_one,level_parity_signs)
        call release_shared_csf()
    end subroutine
end module run_scf_iterations_mpi_interface
