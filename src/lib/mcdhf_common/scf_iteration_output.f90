! Shared rank-zero report for the serial and MPI orbital updates.
module scf_iteration_output
    use, intrinsic :: iso_fortran_env, only: output_unit, real64
    implicit none (type, external)
    private
    public :: write_orbital_heading, write_orbital_update
    public :: write_iteration_heading, write_average_energy, write_level
contains
    subroutine write_iteration_heading(iteration)
        use terminal_output, only: terminal_columns
        integer, intent(in) :: iteration

        write (output_unit, "(/,a)") repeat("=", terminal_columns)
        if (iteration < 1000) then
            write (output_unit, "(a,i3)") " Iteration number ", iteration
        else
            write (output_unit, "(a,i0)") " Iteration number ", iteration
        end if
    end subroutine write_iteration_heading

    ! Keep the parsed energy prefixes and add block identity on the right.
    subroutine write_energy_row(text,block)
        use angular_symmetry_labels, only: format_j_label
        use level_symmetry_metadata, only: packed_block_symmetries
        use terminal_output, only: write_line
        character(*), intent(in) :: text
        integer, intent(in) :: block
        integer :: code
        character(16) :: number
        character(:), allocatable :: label

        code = packed_block_symmetries(block)
        label = trim(adjustl(format_j_label(abs(code))))//merge("+","-",code>0)
        write(number,'(i0)') block
        call write_line(output_unit,trim(text)//repeat(" ",max(1,71-len_trim(text)-len_trim(number)))// &
            trim(number)//repeat(" ",max(1,9-len(label)))//label)
    end subroutine

    subroutine write_average_energy(energy,block)
        real(real64), intent(in) :: energy
        integer, intent(in) :: block
        character(80) :: text

        if (block==1) write(output_unit,'(/,a,t67,a)') "    Blocks   Hamiltonian mean diagonal (Eh)", "Block J/parity"
        write(text, "(a,t32,a,es18.10e3,a)") "Average energy", "= ", energy, " Hartrees"
        call write_energy_row(text,block)
    end subroutine

    subroutine write_level(index,block,level,energy,weight)
        integer, intent(in) :: index,block,level
        real(real64), intent(in) :: energy,weight
        character(80) :: text

        if (index==1) write(output_unit,'(/,a,t67,a)') "    Levels   Energy (Eh) and optimization weight", "Block J/parity"
        write(text,'("Level ",i0,4x,"Energy = ",es20.12e3,4x,"Weight = ",es13.5e3)') level,energy,weight
        call write_energy_row(text,block)
    end subroutine

    subroutine write_orbital_heading()
        write(output_unit,'(/,a)') "    Orbital updates"
        write(output_unit,'(2x,a5,1x,a15,1x,a4,1x,a11,1x,a10,1x,a10,1x,a5,1x,a11)') &
            "Orb. ", "Energy (Eh)", "Meth", "Origin par", "SC error", "Norm error", "Damp", "Match/Last"
    end subroutine write_orbital_heading

    subroutine write_orbital_update(orbital, norm_error, damping, matching_grid)
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels, orbital_energy_parameters
        use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
        use radial_wavefunctions, only: current_radial_orbitals

        integer, intent(in) :: orbital, matching_grid
        real(real64), intent(in) :: norm_error, damping
        character(5) :: label
        character(24) :: points

        write (label, "(i0,a)") orbital_principal_n(orbital), trim(orbital_symmetry_labels(orbital))
        write(points,'(i0,a,i0)') matching_grid,"/",current_radial_orbitals%last_grid_index(orbital)
        if (len_trim(points)<=11) points = repeat(" ",11-len_trim(points))//trim(points)
        write (output_unit, "(2x,a5,1x,es15.7e3,1x,i4,1x,es11.3e3,2(1x,es10.2e3),1x,f5.3,1x,a)") &
            label, orbital_energy_parameters(orbital), radial_solution_methods(orbital), &
            current_radial_orbitals%origin_parameters(orbital), orbital_self_consistency_errors(orbital), norm_error, &
            damping, trim(points)
    end subroutine write_orbital_update
end module scf_iteration_output
