! Read the settings that select CSF interactions for angular-coefficient generation.
module read_calculation_options_interface
    use application_config, only: cfg_flag, config_error
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    subroutine read_calculation_options(descriptors)
        use csf_descriptor_reader, only: descriptor_source, read_descriptor_zero_order_counts
        ! Module dependencies
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: use_first_order_restriction
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        implicit none (type, external)

        ! Local declarations
        type(descriptor_source), intent(in) :: descriptors
        integer :: status

        active_csf_cutoffs = 0
        use_first_order_restriction = cfg_flag("zero_first")
        if (.not. use_first_order_restriction) return
        call read_descriptor_zero_order_counts(descriptors,active_csf_cutoffs(:symmetry_block_count),status)
        if (status/=0) call config_error("zero_first","missing or invalid partition")
    end subroutine read_calculation_options
end module read_calculation_options_interface
