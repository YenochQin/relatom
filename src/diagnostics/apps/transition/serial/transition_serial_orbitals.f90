module transition_serial_orbitals
    use transition_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use transition_final_wavefunction_input, only: read_final_radial_wavefunctions
    use calculate_biorthogonal_overlap_interface, only: calculate_biorthogonal_overlap
    implicit none (type, external)
    private
    public :: read_transition_orbitals
contains
    subroutine read_transition_orbitals(initial, final)
        character(*), intent(in) :: initial, final

        call read_initial_radial_wavefunctions(initial, report_progress=.true.)
        call read_final_radial_wavefunctions(final, report_progress=.true.)
        call calculate_biorthogonal_overlap()
    end subroutine
end module transition_serial_orbitals
