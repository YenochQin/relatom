! Preserve the application module name for existing build and interface consumers.
module check_orbital_damping_interface
    use scf_policy, only: check_orbital_damping => update_damping
    implicit none (type, external)
    private
    public :: check_orbital_damping
end module check_orbital_damping_interface
