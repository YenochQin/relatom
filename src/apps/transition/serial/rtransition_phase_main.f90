! Run the shared serial transition driver with signed matrix-element columns.
program rtransition_phase_main
    use transition_serial_driver, only: run_serial_transition
    implicit none (type, external)
    call run_serial_transition(signed_elements=.true.)
end program rtransition_phase_main
