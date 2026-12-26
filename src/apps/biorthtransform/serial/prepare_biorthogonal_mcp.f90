! Prepare the angular coefficients used to transform mixing coefficients between orbital bases.
module prepare_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_biorthogonal_mcp
contains

    subroutine prepare_biorthogonal_mcp(state_name, state_side, global_trace_level, mixing_file_kind, output_path, written)
        ! Module dependencies
        use biorthogonal_occupations, only: occupation_table, prepare_occupations
        use orbital_csf_basis, only: csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
        use terminal_output, only: write_line
        use, intrinsic :: iso_fortran_env, only: output_unit

        ! Procedure interfaces
        use load_merged_csf_basis_interface, only: load_merged_csf_basis

        ! Module dependencies
        use log_factorial_table, only: initialize_log_factorial_table

        ! Procedure interfaces
        use write_biorthogonal_mcp_interface, only: write_biorthogonal_mcp
        use read_biorthogonal_mcp_interface, only: read_biorthogonal_mcp
        implicit none (type, external)

        ! Arguments
        integer  :: state_side
        integer  :: global_trace_level
        integer  :: mixing_file_kind
        character(*), intent(in) :: state_name
        character(*), intent(in) :: output_path
        integer, intent(out) :: written

        ! Local declarations
        type(occupation_table) :: occupations
        integer :: unused_core_subshell_count

        write (output_unit, *)
        call write_line(output_unit, "Preparing angular coefficients for "//state_name)
        ! Load the state's descriptor basis before processing its angular coefficients.
        call load_merged_csf_basis (state_name, unused_core_subshell_count,3)
        ! Set up the table of logarithms of factorials for use by
        ! angular modules
        call initialize_log_factorial_table
        call write_biorthogonal_mcp(state_name, state_side, written)
        call prepare_occupations(occupations, state_side, 0, 1)
        deallocate(csf_subshell_occupations, csf_subshell_quantum_codes, csf_angular_codes)
        call read_biorthogonal_mcp(state_name, state_side, global_trace_level, mixing_file_kind, output_path, occupations)

        write (output_unit, *)
        return
    end subroutine prepare_biorthogonal_mcp
end module prepare_biorthogonal_mcp_interface
