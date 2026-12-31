! Run the shared serial transition driver with signed matrix-element columns.
program rtransition_phase_main
    use application_config, only: load_config
    use transition_serial_driver, only: run_serial_transition
    implicit none (type, external)
    call load_config("transition")
    call run_serial_transition(signed_elements=.true.)
end program rtransition_phase_main
