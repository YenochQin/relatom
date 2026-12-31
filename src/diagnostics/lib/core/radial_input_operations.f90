module radial_input_operations
    use iso_fortran_env, only: real64
    use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header
    use radial_orbital_interpolation, only: interpolate_radial_orbital
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
    use radial_wavefunctions, only: current_radial_orbitals
    use input_error_handling, only: abort_input
    use orbital_csf_basis, only: orbital_principal_n,orbital_symmetry_labels,orbital_energy_parameters
    use debug_output_settings, only: angular_debug_unit,ensure_debug_output,rmcdhf_debug_flags,trace_rank
    implicit none (type, external)
    private
    public :: begin_basis, project_record, finish_basis, begin_projection, end_projection
contains
    subroutine report_columns(norm)
        character(*), intent(in) :: norm
        if (.not.rmcdhf_debug_flags(3) .or. trace_rank/=0) return
        call ensure_debug_output()
        write(angular_debug_unit,'(/,A,1X,A25,1X,A25)') "Orbital","orbital_energy_parameters",norm
    end subroutine

    subroutine begin_basis(unit,layout,status)
        integer, intent(in) :: unit
        type(wavefunction_layout), intent(out) :: layout
        integer, intent(out) :: status
        call report_columns('original_norm_squared')
        call read_wavefunction_header(unit,layout,status)
    end subroutine

    subroutine begin_projection(unit,layout,status)
        integer, intent(in) :: unit
        type(wavefunction_layout), intent(out) :: layout
        integer, intent(out) :: status
        call read_wavefunction_header(unit,layout,status)
        if (status==0) call report_columns("interpolated_norm_squared")
    end subroutine

    subroutine project_record(large,small,grid,index,abort_handler)
        real(real64), intent(in) :: large(:),small(:),grid(:)
        integer, intent(in) :: index
        procedure(abort_input), optional :: abort_handler
        real(real64) :: norm
        call interpolate_radial_orbital(large,small,grid,index,norm,abort_handler)
        if (rmcdhf_debug_flags(3) .and. trace_rank==0) then
            call ensure_debug_output()
            write(angular_debug_unit,'(3x,i2,a2,1x,es25.15e3,1x,es25.15e3)') &
                orbital_principal_n(index),orbital_symmetry_labels(index),orbital_energy_parameters(index),norm
        end if
    end subroutine

    subroutine report_normalized()
        if (.not.rmcdhf_debug_flags(3) .or. trace_rank/=0) return
        call ensure_debug_output()
        write(angular_debug_unit,*) " orbitals renormalised;"
    end subroutine

    subroutine finish_basis(status)
        integer, intent(out) :: status
        call report_normalized()
        if (any(current_radial_orbitals%last_grid_index == 0)) then
            deallocate(current_radial_orbitals)
            status = 1
            return
        end if
        call orthogonalize_radial_orbitals()
        status = 0
        if (rmcdhf_debug_flags(3) .and. trace_rank==0) then
            call ensure_debug_output()
            write(angular_debug_unit,*) " orbitals orthogonalised and renormalised;"
        end if
    end subroutine

    subroutine end_projection(unit)
        integer, intent(in) :: unit
        call report_normalized()
        close(unit)
    end subroutine
end module radial_input_operations
