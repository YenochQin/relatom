module scf_damping_control
    use scf_damping_rules, only: damping_control => damping_state, weight_decision
    implicit none (type, external)
    private
    public :: damping_control, weight_decision
end module scf_damping_control
