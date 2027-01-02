! Vacuum polarization uses the reference speed, self-energy the configured speed.
module qed_scaling
    use, intrinsic :: iso_fortran_env, only: real64
    use mathematical_constants, only: pi
    use physical_constants, only: vacuum_speed_of_light_au
    use relativistic_parameters, only: relativistic_parameters_t
    implicit none (type, external)
    private
    real(real64), parameter, public :: twice_vacuum_speed = vacuum_speed_of_light_au + vacuum_speed_of_light_au
    public :: self_energy_integral
contains
    pure real(real64) function self_energy_integral(scaled_factor, effective_charge, parameters) result(value)
        real(real64), intent(in) :: scaled_factor, effective_charge
        type(relativistic_parameters_t), intent(in) :: parameters

        value = scaled_factor*effective_charge**4/(pi*parameters%speed_of_light_au**3)
    end function
end module qed_scaling
