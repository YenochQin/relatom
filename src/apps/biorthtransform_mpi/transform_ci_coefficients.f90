! Counter-transform configuration mixing coefficients after the orbital transformation.
module transform_ci_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: transform_ci_coefficients
contains

    ! Apply each active subshell's diagonal factor followed by the exponential of its transfer operator.
    ! Update input_mixing_coefficients in place as each subshell is processed.
    subroutine transform_ci_coefficients(input_mixing_coefficients,csf_count,level_count,kappa_group_index,subshell_count, &
                & transformation_matrix,inactive_subshell_count,global_trace_level, &
        & transformed_mixing_coefficients,transfer_power_coefficients, occupations, block_index)
        use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, reduction
        use biorthogonal_profile, only: trace_enabled, trace_vector
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use biorthogonal_subshell_mapping, only: active_orbitals_by_group
        use orbital_csf_basis, only: orbital_kappa
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_sum

        ! Procedure interfaces
        use write_matrix_interface, only: write_matrix
        use biorthogonal_occupations, only: apply_occupation_factor, occupation_table
        use apply_subshell_transfer_interface, only: apply_subshell_transfer
        use combine_vectors_interface, only: combine_vectors
        implicit none (type, external)

        ! Arguments
        type(occupation_table), intent(in) :: occupations
        integer, intent(in) :: block_index
        integer, intent(in) :: csf_count
        integer, intent(in) :: level_count
        integer, intent(in) :: kappa_group_index
        integer, intent(in) :: subshell_count
        integer, intent(in) :: inactive_subshell_count
        integer, intent(in) :: global_trace_level
        real(real64)  :: input_mixing_coefficients(csf_count,level_count)
        real(real64), intent(in) :: transformation_matrix(subshell_count,subshell_count)
        real(real64)  :: transformed_mixing_coefficients(csf_count,level_count)
        real(real64)  :: transfer_power_coefficients(csf_count,level_count)

        ! Local declarations
        integer :: coefficient_payload_count
        integer :: local_trace_level, trace_level, inactive_subshell_index, subshell_capacity, subshell_index, transfer_order
        real(real64) :: inactive_shell_factor, diagonal_element, inverse_factorial
        real(real64)  :: local_transfer_power_coefficients(csf_count,level_count)

        coefficient_payload_count = checked_mpi_count(size(input_mixing_coefficients,kind=mpi_count_kind), &
            "transform_ci_coefficients")
        local_trace_level = 0
        trace_level = max(global_trace_level,local_trace_level)
        trace_level = 0

        if (trace_level >= 10) then
            write (output_unit, *)
            write (output_unit, *) " ***************"
            write (output_unit, *) " Transforming configuration interaction coefficients"
            write (output_unit, *) " ***************"
            write (output_unit, *)
        end if
        if (trace_level >= 100) then
            write (output_unit, *) " Initial configuration interaction vectors "
            call write_matrix (input_mixing_coefficients, csf_count, level_count, csf_count, level_count)
            write (output_unit, *) " Subshell transformation matrix"
            call write_matrix (transformation_matrix, subshell_count, subshell_count, subshell_count, subshell_count)
        end if
        ! Each inactive subshell is filled to its capacity of 2*j + 1 electrons.
        if (inactive_subshell_count /= 0) then
            inactive_shell_factor = 1.0_real64
            do inactive_subshell_index = 1, inactive_subshell_count
                inactive_shell_factor = inactive_shell_factor*transformation_matrix(inactive_subshell_index,inactive_subshell_index)
            end do
            subshell_capacity = 2*iabs(orbital_kappa(active_orbitals_by_group(kappa_group_index,inactive_subshell_index)))
            inactive_shell_factor = inactive_shell_factor**subshell_capacity
            input_mixing_coefficients = input_mixing_coefficients*inactive_shell_factor
        end if
        if (inactive_subshell_count == subshell_count) then
            transformed_mixing_coefficients = input_mixing_coefficients
        end if
        do subshell_index = inactive_subshell_count + 1, subshell_count
            if (trace_level >= 100) write (output_unit, "(a,t19,a,i0)") &
                "subshell_index", "= ", subshell_index, "kappa_group_index", "= ", kappa_group_index
            ! Apply the diagonal factor for this subshell.
            diagonal_element = transformation_matrix(subshell_index,subshell_index)
            call apply_occupation_factor(input_mixing_coefficients, local_transfer_power_coefficients, occupations, &
                block_index, kappa_group_index, subshell_index, diagonal_element)
            if (trace_enabled) call trace_vector("local", subshell_index, 0, local_transfer_power_coefficients)
            if (profile_enabled) call profile_start(reduction)
            call mpi_allreduce(local_transfer_power_coefficients, transformed_mixing_coefficients, coefficient_payload_count, &
                mpi_double_precision, mpi_sum, mpi_comm_world, mpi_error_code)
            if (profile_enabled) call profile_stop(reduction)
            if (trace_enabled) call trace_vector("occupied", subshell_index, 0, transformed_mixing_coefficients)
            transfer_power_coefficients = transformed_mixing_coefficients
            ! Sum transfer powers through the subshell capacity, weighted by inverse factorials.
            inverse_factorial = 1.0_real64
            do transfer_order = 1, 2*iabs(orbital_kappa(active_orbitals_by_group(kappa_group_index,subshell_index)))
                if (trace_level >= 100) write (output_unit, "(a,t19,a,i0)") "transfer_order", "= ", transfer_order
                ! Apply one more transfer to the previous power.
                input_mixing_coefficients = transfer_power_coefficients
                call apply_subshell_transfer (input_mixing_coefficients,csf_count,level_count,subshell_index,kappa_group_index, &
                & transformation_matrix(1,subshell_index),subshell_count, &
                    & local_transfer_power_coefficients,global_trace_level)
                if (trace_enabled) call trace_vector("local", subshell_index, transfer_order, local_transfer_power_coefficients)
                if (profile_enabled) call profile_start(reduction)
                call mpi_allreduce(local_transfer_power_coefficients,transfer_power_coefficients,coefficient_payload_count, &
                    mpi_double_precision, mpi_sum, mpi_comm_world, mpi_error_code)
                if (profile_enabled) call profile_stop(reduction)
                if (trace_enabled) call trace_vector("power", subshell_index, transfer_order, transfer_power_coefficients)
                inverse_factorial = inverse_factorial/real(transfer_order, kind=real64)
                call combine_vectors (transformed_mixing_coefficients, transformed_mixing_coefficients, &
                & transfer_power_coefficients, 1.0_real64, inverse_factorial, &
                    & coefficient_payload_count)
                if (trace_enabled) call trace_vector("combined", subshell_index, transfer_order, transformed_mixing_coefficients)
            end do
            input_mixing_coefficients = transformed_mixing_coefficients
        end do
        if (trace_level >= 100) then
            write (output_unit, "(a,i0)") "Transformed CI vectors for kappa_group_index = ", kappa_group_index
            call write_matrix (transformed_mixing_coefficients, csf_count, level_count, csf_count, level_count)
        end if
        return
    end subroutine transform_ci_coefficients
end module transform_ci_coefficients_interface
