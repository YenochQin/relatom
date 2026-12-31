! The serial reader owns the descriptor stream until publication is verified.
module rangular_input
    use angular_arguments, only: angular_input_options
    use csf_descriptor_reader, only: open_descriptor_source, close_descriptor_source, install_descriptor_header, &
        read_descriptor_block
    implicit none (type, external)
    private
    public :: angular_input_options, load_angular_header, load_angular_block, close_angular_input
contains
    subroutine load_angular_header(options, core_subshell_count, maximum_symmetry_blocks, block_labels)
        ! Arguments
        type(angular_input_options), intent(inout) :: options
        integer, intent(out) :: core_subshell_count
        integer, intent(in) :: maximum_symmetry_blocks
        character(len=8), intent(out) :: block_labels(:)
        call open_descriptor_source(options%descriptors, options%input_filename, maximum_symmetry_blocks,options%header_filename, &
            spin_angular=.true.)
        call install_descriptor_header(options%descriptors, core_subshell_count, block_labels)
    end subroutine load_angular_header

    subroutine load_angular_block(options, symmetry_block_index)
        ! Module dependencies
        use orbital_csf_basis, only: csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes

        ! Arguments
        type(angular_input_options), intent(inout) :: options
        integer, intent(in) :: symmetry_block_index
        call read_descriptor_block(options%descriptors, symmetry_block_index, csf_subshell_occupations, &
            & csf_subshell_quantum_codes, &
            & csf_angular_codes)
    end subroutine load_angular_block

    subroutine close_angular_input(options)
        ! Arguments
        type(angular_input_options), intent(inout) :: options
        call close_descriptor_source(options%descriptors)
    end subroutine close_angular_input
end module rangular_input
