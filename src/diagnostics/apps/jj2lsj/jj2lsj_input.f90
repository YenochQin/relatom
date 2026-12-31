module jj2lsj_input
    use csf_full_basis_reader, only: load_csf_basis
    use csf_pair_angular_state, only: core_orbital_count
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use jj2lsj_profile, only: profile_open, profile_emit, profile_time
    use iso_fortran_env, only: real64
    use calculation_state_files, only: lsj_output_stem
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    implicit none (type, external)
    private
    public :: read_conversion_basis
contains
    subroutine read_conversion_basis(name,kind)
        character(*), intent(in) :: name
        integer, intent(in) :: kind
        integer :: status
        real(real64) :: started, elapsed

        started = profile_time()
        call load_csf_basis(name,core_orbital_count,status)
        if (status/=0) error stop "JJ2LSJ descriptor basis load failed"
        elapsed = profile_time()-started
        call profile_open(lsj_output_stem(name,kind==0)//".profile.csv")
        call profile_emit("csf_read_parse",started,items=csf_count,elapsed=elapsed)
        started = profile_time()
        call read_mixing_blocks(name,kind)
        call profile_emit("mix_read",started,items=active_level_count)
    end subroutine
end module jj2lsj_input
