! Read the settings that select CSF interactions for angular-coefficient generation.
module read_calculation_options_interface
    use application_config, only: cfg_flag, config_error
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    ! Read the requested interaction partition from the bound descriptor header.
    subroutine read_calculation_options(descriptors, interaction_input_status)
        ! Module dependencies
        use csf_descriptor_reader, only: descriptor_source, read_descriptor_zero_order_counts
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: use_first_order_restriction
        implicit none (type, external)

        ! Arguments
        type(descriptor_source), intent(in) :: descriptors
        integer, intent(out) :: interaction_input_status

        interaction_input_status = 0
        use_first_order_restriction = cfg_flag("zero_first")
        active_csf_cutoffs = 0
        if (use_first_order_restriction) then
            call read_descriptor_zero_order_counts(descriptors, active_csf_cutoffs(:symmetry_block_count), interaction_input_status)
            if (interaction_input_status/=0) call config_error("zero_first","invalid descriptor partition")
        end if
    end subroutine read_calculation_options
end module read_calculation_options_interface
