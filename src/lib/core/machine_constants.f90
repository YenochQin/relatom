module machine_constants
    use machine_limits, only: initialize_machine_constants => set_machine_limits
    implicit none (type, external)
    private
    public :: initialize_machine_constants
end module machine_constants
