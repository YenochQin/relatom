! Weight the contribution by the occupation of the active subshell.
module apply_occupation_factor_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: apply_occupation_factor
contains

    ! Raise the diagonal factor to the subshell occupation of each CSF.
    subroutine apply_occupation_factor(input_mixing_coefficients, csf_count, level_count, subshell_index, kappa_group_index, &
                & diagonal_factor, &
        & transformed_mixing_coefficients, global_trace_level)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use mcp_coefficient_storage, only: mcp_coefficient_values, mcp_packed_orbital_pairs, mcp_coefficient_end_offsets, &
            mcp_bra_csf_indices, mcp_coefficient_count, mcp_integral_count
        use biorthogonal_subshell_mapping, only: active_orbitals_by_group
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_sum

        ! Procedure interfaces
        use write_matrix_interface, only: write_matrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: csf_count
        integer, intent(in) :: level_count
        integer, intent(in) :: subshell_index
        integer, intent(in) :: kappa_group_index
        integer, intent(in) :: global_trace_level
        real(real64), intent(in) :: diagonal_factor
        real(real64), intent(in)    :: input_mixing_coefficients(csf_count, level_count)
        real(real64), intent(inout) :: transformed_mixing_coefficients(csf_count, level_count)

        ! Local declarations
        integer :: coefficient_payload_count
        integer :: local_trace_level, trace_level, coefficient_count, packed_pair_index, first_orbital_index, &
            second_orbital_index, first_coefficient_index, coefficient_index, occupation_number, bra_csf_index
        real(real64) :: local_mixing_coefficients(csf_count, level_count)
        real(real64) :: occupation_factor

        coefficient_payload_count = checked_mpi_count(size(input_mixing_coefficients,kind=mpi_count_kind), &
            "apply_occupation_factor")
        local_trace_level = 0
        trace_level = max(local_trace_level,global_trace_level)

        if (trace_level >= 10) write (output_unit, *) " Applying the occupation factor"

        transformed_mixing_coefficients = 0.0_real64
        if (mcp_coefficient_count /= 0) then
            ! Find the diagonal angular coefficients for this subshell.
            coefficient_count = 0
            do packed_pair_index = 1, mcp_integral_count
                first_orbital_index = mcp_packed_orbital_pairs(packed_pair_index)/orbital_index_radix
                second_orbital_index = mod(mcp_packed_orbital_pairs(packed_pair_index),orbital_index_radix)
                if (active_orbitals_by_group(kappa_group_index,subshell_index)/=first_orbital_index .or. &
                    first_orbital_index/=second_orbital_index) cycle
                if (packed_pair_index == 1) then
                    first_coefficient_index = 1
                else
                    first_coefficient_index = mcp_coefficient_end_offsets(packed_pair_index - 1) + 1
                end if
                coefficient_count = mcp_coefficient_end_offsets(packed_pair_index) - first_coefficient_index + 1
                exit
            end do

            do coefficient_index = 1, coefficient_count
                occupation_number = mcp_coefficient_values(first_coefficient_index-1+coefficient_index)
                occupation_factor = diagonal_factor**occupation_number
                bra_csf_index = mcp_bra_csf_indices(first_coefficient_index - 1 + coefficient_index)
                transformed_mixing_coefficients(bra_csf_index,:level_count) = occupation_factor* &
                & input_mixing_coefficients(bra_csf_index,:level_count)
            end do
        end if
        local_mixing_coefficients = transformed_mixing_coefficients
        call mpi_allreduce(local_mixing_coefficients, transformed_mixing_coefficients, coefficient_payload_count, &
            mpi_double_precision, mpi_sum, mpi_comm_world, mpi_error_code)
        ! The diagonal factor is unity for CSFs with zero occupation in this subshell.
        where (transformed_mixing_coefficients(:csf_count,:level_count) == 0.0_real64)
            transformed_mixing_coefficients(:csf_count,:level_count) = input_mixing_coefficients(:csf_count,:level_count)
        end where
        if (trace_level >= 100) then
            write (output_unit, *)
            write (output_unit, "(a,/,2(a,i0,:,/))") "Input and output vectors", &
                "subshell_index    = ", subshell_index, "kappa_group_index = ", kappa_group_index
            call write_matrix (input_mixing_coefficients, csf_count, level_count, csf_count, level_count)
            write (output_unit, *)
            call write_matrix (transformed_mixing_coefficients, csf_count, level_count, csf_count, level_count)
            write (output_unit, *)
        end if
        if (trace_level >= 10) write (output_unit, *) " Finished applying the occupation factor"

        return
    end subroutine apply_occupation_factor
end module apply_occupation_factor_interface
