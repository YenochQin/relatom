! Build one symmetry block of the CI Hamiltonian from angular and radial integrals.
module assemble_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_hamiltonian_block
contains

    subroutine assemble_hamiltonian_block (mpi_rank, mpi_process_count, symmetry_block_index, block_cutoff, &
        & closed_shell_breit_shift,first_local_csf_column, initial_stored_element_count, &
        inverse_nuclear_mass,csf_self_energies)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
        use breit_core_occupations, only: breit_core_orbital_occupations
        use breit_integral_tables, only: breit_integral_counts
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use coulomb_integral_table, only: coulomb_integral_count
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use atomic_calculation_state, only: nuclear_mass_in_electron_masses
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, matrix_partner_indices, &
            block_breit_integral_counts, block_stored_element_count, block_coulomb_one_body_integral_count, &
            block_coulomb_one_body_coefficient_count, block_slater_integral_count, block_coulomb_two_body_coefficient_count, &
            block_breit_coefficient_count, block_breit_core_coefficient_count, block_vacuum_polarization_integral_count, &
            block_kinetic_integral_count, block_vinti_integral_count, block_assembly_csf_count, block_matrix_element_cutoff
        use kinetic_energy_integral_table, only: kinetic_integral_count
        use orbital_csf_basis, only: csf_count, orbital_count
        use selected_level_indices, only: active_level_count
        use vinti_integral_table, only: vinti_integral_count
        use vacuum_polarization_integral_table, only: vacuum_polarization_integral_count
        use radial_wavefunctions, only: max_orbitals
        use distributed_slater_integrals, only: local_slater_integral_values, rk_local_count
        use rci_prerun_settings, only: prerun_one_body_weight_cutoff, prerun_two_body_weight_cutoff, prerun_stage, prerun_csf_count
        use angular_screening, only: hamiltonian_element_cutoff, ci_angular_cutoff, require_finite
        use rci_matrix_reuse, only: reuse_block, open_reuse_block, load_reuse_row, &
            take_reused_element, finish_reuse_block
        use ci_restart_units, only: restart_matrix_unit
        use rci_restart_records, only: write_matrix_row
        use scf_previous_eigenvectors, only: previous_csf_mixing_coefficients
        use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer

        ! Procedure interfaces
        use one_electron_integral_interface, only: one_electron_integral
        use breit_radial_integral_1_interface, only: breit_radial_integral_1
        use breit_radial_integral_2_interface, only: breit_radial_integral_2
        use breit_radial_integral_3_interface, only: breit_radial_integral_3
        use breit_radial_integral_4_interface, only: breit_radial_integral_4
        use breit_radial_integral_5_interface, only: breit_radial_integral_5
        use breit_radial_integral_6_interface, only: breit_radial_integral_6

        ! Module dependencies
        use subshell_occupation_class, only: classify_subshell_occupation

        ! Procedure interfaces
        use kinetic_energy_integral_interface, only: kinetic_energy_integral
        use lookup_slater_integral_interface, only: lookup_slater_integral
        use calculate_vinti_integral_interface, only: calculate_vinti_integral
        use calculate_vacuum_polarization_integral_interface, only: calculate_vacuum_polarization_integral

        ! Module dependencies
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        use accumulate_closed_shell_breit_interface, only: accumulate_closed_shell_breit
        implicit none (type, external)

        ! Arguments
        ! Arguments and local declarations
        integer(int64)       :: initial_stored_element_count
        integer, intent(in) :: block_cutoff
        integer             :: symmetry_block_index, first_local_csf_column
        integer, intent(in) :: mpi_rank, mpi_process_count
        real(real64)        :: closed_shell_breit_shift, inverse_nuclear_mass
        real(real64) :: csf_self_energies(*)

        ! Local declarations
        real(real64) :: shell_coefficients(max_orbitals)
        real(real64) :: first_vinti_radial_integral, second_vinti_radial_integral, radial_integral_value

        ! Local declarations
        integer :: prerun_level_index, csf_index, include_coulomb_terms, include_breit_terms, kt, ipt, &
            & include_closed_shell_terms, coulomb_one_body_coefficient_count, &
            & coulomb_two_body_coefficient_count, &
            angular_coefficient_index, occupation_csf_index, breit_coefficient_count, closed_shell_contribution_count, &
                & bra_csf_index, stored_row_element_count, first_ket_csf_index, ket_csf_index, bra_orbital_index, &
                & ket_orbital_index, &
            breit_integral_type, diagonal_integral_orbital_index
        integer :: core_orbital_index
        type(reuse_block) :: cache
        logical :: reuse_row
        real(real64) :: matrix_element, prerun_weight_product, one_body_angular_coefficient, coulomb_angular_coefficient, &
            & breit_contribution
        write (output_unit, "(a,i0)") "Assembling Hamiltonian block ", symmetry_block_index

        stored_matrix_element_count = initial_stored_element_count

        inverse_nuclear_mass = 1.0_real64/nuclear_mass_in_electron_masses

        if (prerun_stage == 2 .and. mpi_rank == 0) then
            write (output_unit, "(a)") "Prerun level  CSF  Mixing coefficient"
            do prerun_level_index = 1,active_level_count
                do csf_index = 1,csf_count
                    write (output_unit, '(1x,i0,1x,i0,1x,es0.16e3)') prerun_level_index,csf_index, &
                        & previous_csf_mixing_coefficients(csf_index+(prerun_level_index-1)*csf_count)
                end do
            end do
        end if
        ! Allocate the Coulomb and Breit angular coefficient buffer.
        call allocate_angular_buffer()

        allocate(hamiltonian_values(csf_count))
        allocate(matrix_partner_indices(csf_count))
        include_coulomb_terms = 1
        include_breit_terms = 1
        ! Initialize counters and options for the Dirac-Coulomb terms.
        kt  = 0
        ipt = 1
        include_closed_shell_terms = 1

        coulomb_one_body_coefficient_count = 0
        coulomb_two_body_coefficient_count   = 0

        if (include_transverse_interaction) then

            ! Identify orbitals eligible for the core Breit term.
            do core_orbital_index = 1, orbital_count
                breit_core_orbital_occupations(core_orbital_index) = 0
                do occupation_csf_index = 1, csf_count
                    if (classify_subshell_occupation(core_orbital_index,occupation_csf_index) <= 0) exit
                end do
                if (occupation_csf_index > csf_count) breit_core_orbital_occupations(core_orbital_index) = 1
            end do

            breit_coefficient_count = 0
            closed_shell_contribution_count = 0
        end if

        ! Process the lower-triangular rows assigned to this rank.

        call open_reuse_block(symmetry_block_index, csf_count, cache)
        do bra_csf_index = first_local_csf_column, csf_count, mpi_process_count

            stored_row_element_count = 0    ! counter - Number of non-zeros of this row

            ! Check whether the angular data for this row can be reused.

            reuse_row = load_reuse_row(cache, bra_csf_index)
            first_ket_csf_index = 1
            do ket_csf_index = first_ket_csf_index, bra_csf_index

                if (use_first_order_csf_perturbation .and. (ket_csf_index > block_cutoff)) then
                    if (ket_csf_index/=bra_csf_index) cycle
                end if

                if (reuse_row) then
                    if (take_reused_element(cache, ket_csf_index, stored_row_element_count, matrix_partner_indices, &
                        & hamiltonian_values)) cycle
                end if
                if (cache%report) cache%calculated = cache%calculated + 1
                matrix_element = 0.0_real64     ! accumulates various contributions to H

                ! Generate the integral list for the matrix element of the
                ! one-body operators
                if (prerun_stage == 1) then
                    include_coulomb_terms = 0
                    include_breit_terms = 0
                    if (bra_csf_index<=prerun_csf_count .or. bra_csf_index==ket_csf_index) then
                        include_coulomb_terms = 1
                    end if
                end if

                if (prerun_stage == 2) then
                    ! Diagonal elements are always included
                    ! Off diagonal elements are included only if the
                    ! products of the weights from the prerun are larger
                    ! than the cutoff.
                    if (bra_csf_index == ket_csf_index) then
                        include_coulomb_terms = 1
                        include_breit_terms = 1
                    else
                        include_coulomb_terms = 0
                        include_breit_terms = 0
                    end if
                    do prerun_level_index = 1,active_level_count
                        prerun_weight_product = &
                            abs(previous_csf_mixing_coefficients(bra_csf_index+(prerun_level_index-1)*csf_count)* &
                                previous_csf_mixing_coefficients(ket_csf_index+(prerun_level_index-1)*csf_count))
                        if (prerun_weight_product > prerun_one_body_weight_cutoff) include_coulomb_terms = 1
                        if (prerun_weight_product > prerun_two_body_weight_cutoff) include_breit_terms = 1
                    end do
                end if

                if (include_coulomb_terms == 1) then
                    call calculate_one_electron_scalar_coefficients(bra_csf_index,ket_csf_index,bra_orbital_index, &
                        & ket_orbital_index, &
                        & shell_coefficients)
                    ! Accumulate the contribution from the one-body operators:
                    ! kinetic energy, electron-nucleus interaction; update the
                    ! angular integral counter
                    if (bra_orbital_index /= 0) then
                        if (bra_orbital_index == ket_orbital_index) then
                            do bra_orbital_index = 1,orbital_count
                                diagonal_integral_orbital_index = bra_orbital_index
                                one_body_angular_coefficient = shell_coefficients(bra_orbital_index)
                                call require_finite(one_body_angular_coefficient, "CI T", &
                                    symmetry_block_index, bra_csf_index, ket_csf_index)
                                if (abs (one_body_angular_coefficient) > ci_angular_cutoff) then
                                    coulomb_one_body_coefficient_count = coulomb_one_body_coefficient_count + 1
                                    call one_electron_integral (diagonal_integral_orbital_index, &
                                        & diagonal_integral_orbital_index, radial_integral_value)
                                    matrix_element = matrix_element + radial_integral_value*one_body_angular_coefficient
                                    if (include_normal_mass_shift) then
                                        call kinetic_energy_integral (diagonal_integral_orbital_index, &
                                            & diagonal_integral_orbital_index,radial_integral_value)
                                        matrix_element = matrix_element + &
                                            & radial_integral_value*inverse_nuclear_mass*one_body_angular_coefficient
                                    end if
                                    if (include_vacuum_polarization) then
                                        call calculate_vacuum_polarization_integral (diagonal_integral_orbital_index, &
                                            & diagonal_integral_orbital_index, radial_integral_value)
                                        matrix_element = matrix_element + radial_integral_value*one_body_angular_coefficient
                                    end if
                                end if
                            end do
                        else
                            one_body_angular_coefficient = shell_coefficients(1)
                            call require_finite(one_body_angular_coefficient, "CI T", &
                                symmetry_block_index, bra_csf_index, ket_csf_index)
                            if (abs (one_body_angular_coefficient) > ci_angular_cutoff) then
                                coulomb_one_body_coefficient_count = coulomb_one_body_coefficient_count + 1
                                call one_electron_integral (bra_orbital_index, ket_orbital_index, radial_integral_value)
                                matrix_element = matrix_element + radial_integral_value*one_body_angular_coefficient
                                if (include_normal_mass_shift) then
                                    call kinetic_energy_integral (bra_orbital_index, ket_orbital_index, radial_integral_value)
                                    matrix_element = matrix_element + &
                                        & radial_integral_value*inverse_nuclear_mass*one_body_angular_coefficient
                                end if
                                if (include_vacuum_polarization) then
                                    call calculate_vacuum_polarization_integral (bra_orbital_index, ket_orbital_index, &
                                & radial_integral_value)
                                    matrix_element = matrix_element + radial_integral_value*one_body_angular_coefficient
                                end if
                            end if
                        end if
                    end if
                    ! Accumulate the contributions from the two-electron
                    ! Coulomb operator and the mass polarisation; the latter
                    ! is computed first because the orbital indices may be
                    ! permuted by RKINTC
                    angular_coefficient_count = 0
                    call calculate_two_electron_angular_coefficients (bra_csf_index, ket_csf_index, calculate_closed_shell_mcp, &
                        & include_closed_shell_terms, 1)
                    do angular_coefficient_index = 1, angular_coefficient_count
                        coulomb_angular_coefficient = angular_coefficients(angular_coefficient_index)
                        call require_finite(coulomb_angular_coefficient, "CI V", &
                            symmetry_block_index, bra_csf_index, ket_csf_index)
                        if (abs (coulomb_angular_coefficient) > ci_angular_cutoff) then
                            coulomb_two_body_coefficient_count = coulomb_two_body_coefficient_count + 1
                            if (include_specific_mass_shift) then
                                if (angular_coefficient_labels(5,angular_coefficient_index) == 1) then
                                    call calculate_vinti_integral (angular_coefficient_labels(1,angular_coefficient_index), &
                                        & angular_coefficient_labels(3, &
                                        & angular_coefficient_index), first_vinti_radial_integral)
                                    call calculate_vinti_integral (angular_coefficient_labels(2,angular_coefficient_index), &
                                        & angular_coefficient_labels(4, &
                                        & angular_coefficient_index), second_vinti_radial_integral)
                                    matrix_element = matrix_element - first_vinti_radial_integral*second_vinti_radial_integral* &
                                        & inverse_nuclear_mass*coulomb_angular_coefficient
                                end if
                            end if
                            call lookup_slater_integral (angular_coefficient_labels(1,angular_coefficient_index), &
                                & angular_coefficient_labels(2,angular_coefficient_index), &
                                angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                    & angular_coefficient_index), &
                                angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            matrix_element = matrix_element + radial_integral_value*coulomb_angular_coefficient
                        end if
                    end do

                end if
                ! Include the Breit term when enabled and selected by the prerun cutoff.
                if (include_transverse_interaction .and. (include_breit_terms==1)) then
                    !    Accumulate the contribution from the two-electron
                    !    transverse interaction operator
                    angular_coefficient_count = 0
                    call calculate_two_electron_angular_coefficients (bra_csf_index, ket_csf_index, &
                        & accumulate_closed_shell_breit, 1, 2)
                    do angular_coefficient_index = 1, angular_coefficient_count
                        call require_finite(angular_coefficients(angular_coefficient_index), "CI Breit", &
                            symmetry_block_index, bra_csf_index, ket_csf_index)
                        if (abs(angular_coefficients(angular_coefficient_index)) > ci_angular_cutoff) then
                            breit_coefficient_count = breit_coefficient_count + 1
                            breit_integral_type = abs (angular_coefficient_labels(6,angular_coefficient_index))
                            if (breit_integral_type == 1) then
                                call breit_radial_integral_1 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            else if (breit_integral_type == 2) then
                                call breit_radial_integral_2 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            else if (breit_integral_type == 3) then
                                call breit_radial_integral_3 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            else if (breit_integral_type == 4) then
                                call breit_radial_integral_4 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            else if (breit_integral_type == 5) then
                                call breit_radial_integral_5 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            else if (breit_integral_type == 6) then
                                call breit_radial_integral_6 (angular_coefficient_labels(1,angular_coefficient_index), &
                                    & angular_coefficient_labels(2,angular_coefficient_index), &
                                    angular_coefficient_labels(3,angular_coefficient_index), angular_coefficient_labels(4, &
                                        & angular_coefficient_index), &
                                    angular_coefficient_labels(5,angular_coefficient_index), radial_integral_value)
                            end if
                            breit_contribution = angular_coefficients(angular_coefficient_index)*radial_integral_value
                            if (angular_coefficient_labels(6,angular_coefficient_index) > 0) then
                                matrix_element = matrix_element + breit_contribution
                            else
                                !    A negative type label marks a closed-shell Breit contribution.
                                closed_shell_contribution_count = closed_shell_contribution_count + 1
                                closed_shell_breit_shift = closed_shell_breit_shift + breit_contribution
                                call require_finite(closed_shell_breit_shift, "CI closed-shell Breit", &
                                    symmetry_block_index, bra_csf_index, ket_csf_index)
                            end if
                        end if
                    end do
                    ! The closed-shell Breit shift is common to all diagonal entries.
                end if
                ! Store the diagonal and off-diagonal elements above the magnitude cutoff.
                call require_finite(matrix_element, "CI matrix", symmetry_block_index, bra_csf_index, ket_csf_index)
                if (ket_csf_index == bra_csf_index .or. abs(matrix_element) > hamiltonian_element_cutoff) then
                    stored_row_element_count       = stored_row_element_count + 1
                    hamiltonian_values(stored_row_element_count)  = matrix_element
                    matrix_partner_indices(stored_row_element_count) = ket_csf_index
                end if
            end do

            ! A replayed diagonal already contains its verified one-electron self-energy.
            if (estimate_self_energy .and. .not. reuse_row) hamiltonian_values(stored_row_element_count) = &
                & hamiltonian_values(stored_row_element_count) + csf_self_energies(bra_csf_index)
            ! Write the completed sparse row to the restart file.
            call require_finite(hamiltonian_values(stored_row_element_count), "CI diagonal", &
                symmetry_block_index, bra_csf_index, bra_csf_index)
            call write_matrix_row(restart_matrix_unit, symmetry_block_index, bra_csf_index, stored_row_element_count, &
                closed_shell_breit_shift, hamiltonian_values, matrix_partner_indices)
            ! Accumulate the diagonal before adding the closed-shell Breit shift.
            hamiltonian_energy_shift = hamiltonian_energy_shift + hamiltonian_values(stored_row_element_count)

            if (mod (bra_csf_index, 100) == 0 .or. &
                bra_csf_index < mpi_process_count*2 .or. bra_csf_index > (csf_count-mpi_process_count*2)) then
                write (output_unit, "(a,i0,a,i0,a,i0,a)") "Block ", symmetry_block_index, ", row ", bra_csf_index, &
                    ": ", stored_row_element_count, " nonzero elements"
            end if
            ! Update the counter for the total number of elements
            stored_matrix_element_count = stored_matrix_element_count + stored_row_element_count
        end do
        ! Release the angular coefficient buffer.
        call finish_reuse_block(cache, symmetry_block_index, mpi_rank)
        call release_angular_buffer()

        deallocate(hamiltonian_values)
        deallocate(matrix_partner_indices)

        ! Save the per-block integral and coefficient counts for the CI summary.

        block_matrix_element_cutoff = hamiltonian_element_cutoff
        block_coulomb_one_body_integral_count = coulomb_integral_count
        block_coulomb_one_body_coefficient_count = coulomb_one_body_coefficient_count
        block_slater_integral_count = rk_local_count(size(local_slater_integral_values), mpi_rank, mpi_process_count)
        block_coulomb_two_body_coefficient_count = coulomb_two_body_coefficient_count
        block_breit_integral_counts = breit_integral_counts
        block_breit_coefficient_count = breit_coefficient_count
        block_breit_core_coefficient_count = closed_shell_contribution_count
        block_vacuum_polarization_integral_count = vacuum_polarization_integral_count
        block_kinetic_integral_count = kinetic_integral_count
        block_vinti_integral_count = vinti_integral_count
        block_stored_element_count = stored_matrix_element_count
        block_assembly_csf_count = csf_count

        return
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
