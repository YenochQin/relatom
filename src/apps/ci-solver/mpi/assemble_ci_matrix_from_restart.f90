! Compute the block energy shift and report the stored Hamiltonian statistics.
module assemble_ci_matrix_from_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix_from_restart
contains

    subroutine assemble_ci_matrix_from_restart(restart_header_status, max_rank_stored_element_count, closed_shell_breit_shift)
        ! Module dependencies
        use ci_report, only: report_ci_integrals
        use calculation_file_units, only: summary_output_unit
        use mpi_davidson_exchange, only: check_mpi
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: block_matrix_element_cutoff, block_assembly_csf_count, &
            block_coulomb_one_body_coefficient_count, block_coulomb_one_body_integral_count, &
            block_breit_core_coefficient_count, block_coulomb_two_body_coefficient_count, block_slater_integral_count, &
            block_stored_element_count, block_kinetic_integral_count, block_breit_coefficient_count, &
            block_breit_integral_counts, block_vinti_integral_count, block_vacuum_polarization_integral_count
        use hamiltonian_correction_flags, only: include_normal_mass_shift, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use mpi_state, only: mpi_allreduce, mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, &
            mpi_integer8, mpi_max, mpi_rank, mpi_reduce, mpi_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in)        :: restart_header_status
        integer(int64), intent(out) :: max_rank_stored_element_count
        real(real64), intent(inout) :: closed_shell_breit_shift

        ! Local declarations
        integer :: total_breit_integral_counts(6)
        integer               :: total_coulomb_one_body_integral_count, total_slater_integral_count, &
            & total_coulomb_two_body_coefficient_count, total_breit_coefficient_count, &
            total_breit_core_coefficient_count, total_vacuum_polarization_integral_count, total_kinetic_integral_count, &
                & total_vinti_integral_count, &
            total_coulomb_one_body_coefficient_count
        real(real64)          :: global_diagonal_sum
        ! Report integral counts only when the block was assembled in this run.
        if (restart_header_status /= 0) then

            call mpi_reduce (block_coulomb_one_body_integral_count, total_coulomb_one_body_integral_count, 1, mpi_integer, &
                & mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)
            call mpi_reduce (block_coulomb_one_body_coefficient_count, total_coulomb_one_body_coefficient_count, 1, &
                & mpi_integer, mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)
            call mpi_reduce (block_slater_integral_count, total_slater_integral_count, 1, mpi_integer, mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)
            call mpi_reduce (block_coulomb_two_body_coefficient_count, total_coulomb_two_body_coefficient_count, 1, &
                & mpi_integer, mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)

            if (include_transverse_interaction) then
                call mpi_reduce (block_breit_integral_counts, total_breit_integral_counts, 6, mpi_integer, mpi_sum, 0, &
                    mpi_comm_world, mpi_error_code)
                call mpi_reduce (block_breit_coefficient_count, total_breit_coefficient_count, 1, mpi_integer, mpi_sum,0,&
                    mpi_comm_world, mpi_error_code)
                call mpi_reduce (block_breit_core_coefficient_count, total_breit_core_coefficient_count, 1, mpi_integer,mpi_sum,0, &
                    mpi_comm_world, mpi_error_code)
            end if

            if (include_vacuum_polarization)                                                         &
                call mpi_reduce (block_vacuum_polarization_integral_count, total_vacuum_polarization_integral_count, 1, &
                    & mpi_integer, mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)

            if (include_normal_mass_shift)                                                        &
                call mpi_reduce (block_kinetic_integral_count, total_kinetic_integral_count, 1, mpi_integer, mpi_sum, 0, &
                mpi_comm_world, mpi_error_code)

            if (include_specific_mass_shift)                                                        &
                call mpi_reduce (block_vinti_integral_count, total_vinti_integral_count, 1, mpi_integer, mpi_sum,&
                0, mpi_comm_world, mpi_error_code)

            if (mpi_rank == 0) then
                call report_ci_integrals(total_coulomb_one_body_integral_count, total_slater_integral_count)
                write (summary_output_unit,'("block_matrix_element_cutoff = ",es18.10e3)') block_matrix_element_cutoff
                write (summary_output_unit,'("Dirac-Coulomb one-electron radial integrals:",1i8)') &
                    total_coulomb_one_body_integral_count
                write (summary_output_unit,'("One-electron angular coefficients above the cutoff: ",1i8)') &
                    & total_coulomb_one_body_coefficient_count
                write (summary_output_unit,'("Coulomb two-electron radial integrals: ",1i8)') total_slater_integral_count
                write (summary_output_unit,'("Two-electron angular coefficients above the cutoff: ",1i11)') &
                    & total_coulomb_two_body_coefficient_count
                if (include_transverse_interaction) then
                    write (summary_output_unit,'("Transverse two-electron radial integrals by type: "/,6i8)') &
                        total_breit_integral_counts
                    write (summary_output_unit,'("Breit coefficients above the cutoff: ",1i16)') total_breit_coefficient_count
                    write (summary_output_unit,'("Closed-shell Breit coefficients above the cutoff: ",1i8)') &
                        total_breit_core_coefficient_count
                end if
                if (include_vacuum_polarization) write (summary_output_unit,'("Vacuum polarisation integrals: ",1i8)') &
                    & total_vacuum_polarization_integral_count
                if (include_normal_mass_shift) write (summary_output_unit,'("Kinetic energy integrals: ",1i8)') &
                    & total_kinetic_integral_count
                if (include_specific_mass_shift) write (summary_output_unit,'("Vinti integrals: ",1i8)') total_vinti_integral_count
            end if
        else
            if (mpi_rank == 0) then
                write (summary_output_unit,*) "Restart mode --- no report on radial integrals"
            end if
        end if

        ! Use the largest per-rank element count to select Davidson storage.

        call mpi_allreduce (block_stored_element_count, max_rank_stored_element_count, 1, mpi_integer8, &
            &    mpi_max, mpi_comm_world, mpi_error_code)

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
            write (summary_output_unit,'("Maximum stored lower-triangle element count per rank: ",1i11)') &
                & max_rank_stored_element_count
            write (summary_output_unit, *)
            write (summary_output_unit, '("Average energy = ",es20.12e3," Hartrees.")') hamiltonian_energy_shift
        end if


        return
    end subroutine assemble_ci_matrix_from_restart
end module assemble_ci_matrix_from_restart_interface
