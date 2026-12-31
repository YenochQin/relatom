module angular_block_profile
    use iso_fortran_env, only: int64
    use angular_pair_operations, only: timing
    use angular_record_trace, only: write_angular_record_block
    use angular_lifetime, only: angular_boundary
    use rangular_profile, only: record_stage, stage_clock, pair_loop_profile
    use angular_generation, only: angular_block
    use angular_output, only: angular_writer
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count, csf_count
    implicit none (type, external)
    private
    public :: begin_pairs, end_pairs, released, block_done
contains
    subroutine begin_pairs(work,output,retained,started)
        type(angular_block), intent(in) :: work
        type(angular_writer), intent(in) :: output
        integer(int64), intent(in) :: retained
        integer(int64), intent(inout) :: started
        timing = pair_loop_profile()
        call write_angular_record_block(output%block,csf_count,output%header%rank,output%header%rank_count, &
            orbital_count,orbital_index_radix,retained,int(work%position,int64))
        call record_stage("coefficient_buffer_allocation",output%block,started)
        started = stage_clock()
    end subroutine

    subroutine end_pairs(work,output,generated,started,shared_bytes)
        type(angular_block), intent(in) :: work
        type(angular_writer), intent(in) :: output
        integer(int64), intent(in) :: generated(31:),started
        integer(int64), optional, intent(in) :: shared_bytes
        call record_stage("pair_generation_and_buffering",output%block,started,sum(generated),storage="window")
        call angular_boundary("pairs_done",output,work%tiles,work%structure,shared_bytes)
        call timing%report(output%block,include_cache=.not.present(shared_bytes))
    end subroutine

    subroutine released(work,output,started)
        type(angular_block), intent(in) :: work
        type(angular_writer), intent(in) :: output
        integer(int64), intent(in) :: started
        call record_stage("csf_and_pair_buffer_release",output%block,started)
        call angular_boundary("csf_released",output,work%tiles,work%structure)
    end subroutine

    subroutine block_done(work,output,started)
        type(angular_block), intent(in) :: work
        type(angular_writer), intent(in) :: output
        integer(int64), intent(in) :: started
        call record_stage("write_angular_block",output%block,started,storage="ANG-CSFS")
        call angular_boundary("block_done",output,work%tiles,work%structure)
    end subroutine
end module angular_block_profile
