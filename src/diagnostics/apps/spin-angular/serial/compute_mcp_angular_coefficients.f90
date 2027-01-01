module mcp_angular_coefficients
    use iso_fortran_env, only: int64
    use angular_generation, only: angular_block, report_generated
    use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use angular_serial_block, only: prepare_serial, generate_serial, release_serial_descriptors, finish_serial
    use angular_output, only: angular_writer
    use rangular_reuse, only: reuse_requested, begin_reuse_block, end_reuse_block
    use terminal_output, only: report_sorted_coefficients
    use angular_block_profile, only: begin_pairs, end_pairs, released, block_done
    use rangular_profile, only: stage_clock
    use angular_lifetime, only: serial_descriptors
    implicit none (type, external)
    private
    public :: compute_spin_angular_coefficients
contains
    subroutine compute_spin_angular_coefficients(symmetry_block_index,output)
        integer, intent(in) :: symmetry_block_index
        type(angular_writer), intent(inout) :: output
        type(angular_block) :: work
        integer(int64) :: generated(31:32+max_coulomb_multipole_rank)
        integer(int64) :: started

        started = stage_clock()
        call prepare_serial(work,output,symmetry_block_index)
        call allocate_angular_buffer(rank=0,block=symmetry_block_index)
        if (reuse_requested) call begin_reuse_block()
        call begin_pairs(work,output,0_int64,started)
        call generate_serial(work,output,generated)
        call end_pairs(work,output,generated,started)
        if (reuse_requested) call end_reuse_block(symmetry_block_index)
        started = stage_clock()
        call release_serial_descriptors()
        call serial_descriptors%release()
        call release_angular_buffer()
        call released(work,output,started)
        call report_generated(generated,0)
        started = stage_clock()
        call finish_serial(work,output,generated)
        call block_done(work,output,started)
        call report_sorted_coefficients(symmetry_block_index,generated(31),sum(generated(32:)),work%sorted_groups)
    end subroutine
end module mcp_angular_coefficients
