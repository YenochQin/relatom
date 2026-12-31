! Adapt the common channel counters to the serial solver CSV schema.
module serial_angular_profile
    use iso_fortran_env, only: int64, real64
    use solver_profile, only: solver_profile_enabled, record_solver_stage
    use angular_group_operations, only: channel_scan
    implicit none (type, external)
    private
    public :: profile_channel
contains
    subroutine profile_channel(source,orbital,cursor)
        character(*), intent(in) :: source
        integer, intent(in) :: orbital
        type(channel_scan), intent(in) :: cursor
        integer(int64) :: payload_bytes

        if (.not. solver_profile_enabled()) return
        associate(c=>cursor)
            payload_bytes = c%bytes_read-c%directory_bytes
            if (c%sparse_bytes > 0) call record_solver_stage("sparse_structure_read",c%block,orbital,30, &
                c%directory_seconds,bytes=c%sparse_bytes+c%directory_bytes,source=source)
            if (source == "matrix") then
                call record_solver_stage("matrix_decode",c%block,orbital,c%channel,c%decode_seconds,c%groups_read,0_int64,source)
                call record_solver_stage("matrix_radial_integral",c%block,orbital,c%channel,c%radial_seconds, &
                    c%groups_read,0_int64,source)
                call record_solver_stage("matrix_payload_read",c%block,orbital,c%channel,c%payload_seconds, &
                    c%contributions,payload_bytes,source)
                call record_solver_stage("matrix_accumulation",c%block,orbital,c%channel,c%accumulate_seconds, &
                    c%contributions,0_int64,source)
            else
                call record_solver_stage("density_prepare",c%block,orbital,c%channel,c%precompute_seconds, &
                    c%evaluations,c%density_bytes,c%density_mode)
                call record_solver_stage("density_hits",c%block,orbital,c%channel,0.0_real64,c%hits,0_int64,c%density_mode)
                call record_solver_stage("potential_decode",c%block,orbital,c%channel,c%decode_seconds, &
                    c%groups_read+c%groups_skipped,0_int64,source)
                call record_solver_stage("potential_payload_read",c%block,orbital,c%channel,c%payload_seconds, &
                    c%contributions,payload_bytes,source)
                call record_solver_stage("contraction",c%block,orbital,c%channel,c%accumulate_seconds, &
                    c%contributions,0_int64,source)
                call record_solver_stage("potential_skipped",c%block,orbital,c%channel,c%skip_seconds, &
                    c%groups_skipped,c%bytes_skipped,source)
            end if
        end associate
    end subroutine
end module serial_angular_profile
