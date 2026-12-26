! Open the saved angular coefficients for the biorthogonal transformation when they can be reused.
module open_biorthogonal_angular_cache_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_biorthogonal_angular_cache
contains

    subroutine open_biorthogonal_angular_cache(state_name, state_side, cache_key, cache_available)
        use biorthogonal_state_files, only: biorthogonal_cache_path
        use biorthogonal_angular_cache, only: angular_cache_key, current_cache_key, probe_cache_file, open_cache_file
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use calculation_input_defaults, only: angular_output_dump_flag
        character(:), allocatable :: path
        character(*), intent(in) :: state_name
        integer, intent(in) :: state_side
        type(angular_cache_key), intent(out) :: cache_key
        logical, intent(out) :: cache_available

        path = biorthogonal_cache_path(state_name)
        cache_key = current_cache_key(state_side, 1, 0)
        call probe_cache_file(path, cache_key, biorthogonal_angular_unit, cache_available)
        call open_cache_file(path, cache_key, angular_output_dump_flag == 1, &
            biorthogonal_angular_unit, cache_available)
    end subroutine open_biorthogonal_angular_cache
end module open_biorthogonal_angular_cache_interface
