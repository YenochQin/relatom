module biorthogonal_rotation
    use transform_orbital_sets_interface, only: transform_orbital_sets
    use grasp_parameters, only: max_radial_points
    use biorthogonal_subshell_layout, only: kappa_group_count,initial_orbital_counts_by_group,final_orbital_counts_by_group
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals
    use biorthogonal_orbital_rotations, only: initial_orbital_rotation_values, final_orbital_rotation_values
    use mpi_io_errors, only: abort_input_mpi
    use calculate_orbital_overlap_matrix_interface, only: calculate_orbital_overlap_matrix
    use debug_output_settings, only: trace_rank
    use mpi_state, only: mpi_rank
    implicit none (type, external)
    private
    public :: rotate_pair
contains
    subroutine rotate_pair()
        trace_rank = mpi_rank
        if (trace_rank==0) then
            write(*,"(a)") "Overlap matrix before orbital rotations"
            call calculate_orbital_overlap_matrix()
        end if
        call transform_orbital_sets(initial_radial_orbitals,initial_orbital_counts_by_group, &
            final_radial_orbitals,final_orbital_counts_by_group,max_radial_points,kappa_group_count, &
            initial_orbital_rotation_values,final_orbital_rotation_values,abort_input_mpi)
        if (trace_rank==0) then
            write(*,"(a)") "Overlap matrix after orbital rotations"
            call calculate_orbital_overlap_matrix()
        end if
    end subroutine
end module biorthogonal_rotation
