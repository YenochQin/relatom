module orbital_rotation
    use iso_fortran_env, only: real64
    use debug_output_settings, only: trace_rank
    use biorthogonal_subshell_layout, only: rotate => rotate_orbital_metadata
    use write_matrix_interface, only: write_matrix
    implicit none (type, external)
    private
    public :: rotate_orbital_metadata
contains
    subroutine rotate_orbital_metadata(origins,last_points,rotation)
        real(real64), intent(inout) :: origins(:)
        integer, intent(inout) :: last_points(:)
        real(real64), intent(in) :: rotation(size(origins),size(origins))
        integer :: n
        call rotate(origins,last_points,rotation)
        if (trace_rank/=0) return
        n = size(origins)
        write(*,"(a)") "Orbital transformation matrix"
        call write_matrix(rotation,n,n,n,n)
    end subroutine
end module orbital_rotation
