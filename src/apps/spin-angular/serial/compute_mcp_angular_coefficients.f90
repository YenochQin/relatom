module mcp_angular_coefficients
    use iso_fortran_env, only: int64
    use angular_generation, only: angular_block, report_generated
    use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use angular_serial_block, only: prepare_serial, generate_serial, release_serial_descriptors, finish_serial
    use angular_output, only: angular_writer
    use rangular_reuse, only: reuse_requested, begin_reuse_block, end_reuse_block
    use terminal_output, only: report_sorted_coefficients
    implicit none (type, external)
    private
    public :: compute_spin_angular_coefficients
contains
    subroutine compute_spin_angular_coefficients(symmetry_block_index,output)
        integer, intent(in) :: symmetry_block_index
        type(angular_writer), intent(inout) :: output
        type(angular_block) :: work
        integer(int64) :: generated(31:32+max_coulomb_multipole_rank)

        call prepare_serial(work,output,symmetry_block_index)
        call allocate_angular_buffer()
        if (reuse_requested) call begin_reuse_block()
        call generate_serial(work,output,generated)
        if (reuse_requested) call end_reuse_block(symmetry_block_index)
        call release_serial_descriptors()
        call release_angular_buffer()
        call report_generated(generated,0)
        call finish_serial(work,output,generated)
        call report_sorted_coefficients(symmetry_block_index,generated(31),sum(generated(32:)),work%sorted_groups)
    end subroutine
end module mcp_angular_coefficients
