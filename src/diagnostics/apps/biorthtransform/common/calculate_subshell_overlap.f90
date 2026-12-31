module calculate_subshell_overlap_interface
    use subshell_overlap_integrals, only: integrate_overlap
    use iso_fortran_env, only: real64,output_unit
    use debug_output_settings, only: trace_rank
    use write_matrix_interface, only: write_matrix
    implicit none (type, external)
    private
    public :: calculate_subshell_overlap
contains
    subroutine calculate_subshell_overlap(overlap_matrix, initial_orbital_count, final_orbital_count)
        integer, intent(in) :: initial_orbital_count, final_orbital_count
        real(real64), intent(out) :: overlap_matrix(initial_orbital_count,final_orbital_count)
        call integrate_overlap(overlap_matrix,initial_orbital_count,final_orbital_count)
        if (trace_rank/=0) return
        write (output_unit, *) "********************"
        write (output_unit, *) " S matrix from calculate_subshell_overlap"
        write (output_unit, *) "********************"

        call write_matrix (overlap_matrix, initial_orbital_count, final_orbital_count, initial_orbital_count, final_orbital_count)
        return
    end subroutine calculate_subshell_overlap
end module calculate_subshell_overlap_interface
