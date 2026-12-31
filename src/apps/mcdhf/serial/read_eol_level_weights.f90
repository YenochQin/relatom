module read_eol_level_weights_interface
    use application_config, only: cfg_reals
    use scf_config, only: scf_weight_mode
    implicit none (type, external)

    ! Module interface
    private
    public :: read_eol_level_weights
contains

    ! Select and normalize the weights for the requested EOL states.
    subroutine read_eol_level_weights(selected_level_count, level_weights)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: selected_level_count
        real(real64), intent(inout) :: level_weights(selected_level_count)

        ! Local declarations
        integer :: level_index, weighting_mode
        real(real64) :: weight_sum

        ! A single selected level has unit weight.

        if (selected_level_count == 1) then
            level_weights(1) = -1.0_real64
            return
        end if

        weighting_mode = scf_weight_mode()

        select case (weighting_mode)
        case (1)
            level_weights = -2.0_real64
        case (5)                                   ! Standard weight
            level_weights = -1.0_real64
        case (9)                                   ! User-input weight
            level_weights = cfg_reals("level_weights",selected_level_count)
            weight_sum = 0.0_real64
            do level_index = 1, selected_level_count
                weight_sum = weight_sum + level_weights(level_index)
            end do

            weight_sum = 1.0_real64/weight_sum
            level_weights = weight_sum*level_weights

        case default
            write (error_unit, *) "Impossible ! Because it was guarded"
            error stop
        end select

        return
    end subroutine read_eol_level_weights
end module read_eol_level_weights_interface
