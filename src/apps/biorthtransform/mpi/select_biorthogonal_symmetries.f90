! Select which J symmetries to transform for the validated state pair.
module select_biorthogonal_symmetries_interface
    use application_config, only: cfg_int, cfg_item, cfg_has, config_error
    implicit none (type, external)

    ! Module interface
    private
    public :: select_biorthogonal_symmetries
contains

    subroutine select_biorthogonal_symmetries()
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use biorthogonal_transition_selection, only: selected_initial_two_j_plus_one, selected_final_two_j_plus_one, &
            selected_initial_j_count, selected_final_j_count, restrict_j_symmetries_flag
        implicit none (type, external)

        ! Local declarations
        integer :: selected_symmetry_index
        restrict_j_symmetries_flag = merge(1,0,cfg_has("initial_two_j"))
        if (restrict_j_symmetries_flag==0) return
        selected_initial_j_count = cfg_int("initial_two_j")
        selected_final_j_count = cfg_int("final_two_j")
        if (selected_initial_j_count>size(selected_initial_two_j_plus_one)) &
            call config_error("initial_two_j","too many symmetries")
        if (selected_final_j_count>size(selected_final_two_j_plus_one)) &
            call config_error("final_two_j","too many symmetries")
        do selected_symmetry_index=1,selected_initial_j_count
            selected_initial_two_j_plus_one(selected_symmetry_index) = &
                cfg_int(cfg_item("initial_two_j",selected_symmetry_index))+1
        end do
        do selected_symmetry_index=1,selected_final_j_count
            selected_final_two_j_plus_one(selected_symmetry_index) = cfg_int(cfg_item("final_two_j",selected_symmetry_index))+1
        end do
        return
    end subroutine select_biorthogonal_symmetries
end module select_biorthogonal_symmetries_interface
