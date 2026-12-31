module radial_input_operations
    use iso_fortran_env, only: real64
    use radial_wavefunction_format, only: begin_basis=>read_wavefunction_header, &
        begin_projection=>read_wavefunction_header
    use radial_orbital_interpolation, only: interpolate_radial_orbital
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
    use radial_wavefunctions, only: current_radial_orbitals
    use input_error_handling, only: abort_input
    implicit none (type, external)
    private
    public :: begin_basis, project_record, finish_basis, begin_projection, end_projection
contains
    subroutine project_record(large,small,grid,index,abort_handler)
        real(real64), intent(in) :: large(:),small(:),grid(:)
        integer, intent(in) :: index
        procedure(abort_input), optional :: abort_handler
        real(real64) :: norm
        call interpolate_radial_orbital(large,small,grid,index,norm,abort_handler)
    end subroutine

    subroutine finish_basis(status)
        integer, intent(out) :: status
        if (any(current_radial_orbitals%last_grid_index == 0)) then
            deallocate(current_radial_orbitals)
            status = 1
            return
        end if
        call orthogonalize_radial_orbitals()
        status = 0
    end subroutine

    subroutine end_projection(unit)
        integer, intent(in) :: unit
        close(unit)
    end subroutine
end module radial_input_operations
