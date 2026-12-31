module scf_level_output
    use iso_fortran_env, only: real64
    use scf_iteration_output, only: level_line => write_level
    use debug_output_settings, only: general_debug_flags,angular_debug_unit,ensure_debug_output
    use eigenstate_expansions, only: csf_mixing_coefficients
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block
    use symmetry_block_offsets, only: mixing_offsets_by_block,eigenvalue_offsets_by_block
    implicit none (type, external)
    private
    public :: write_level
contains
    subroutine write_level(index,block,level,energy,weight)
        integer, intent(in) :: index,block,level
        real(real64), intent(in) :: energy,weight
        integer :: first,n
        call level_line(index,block,level,energy,weight)
        if (.not.general_debug_flags(5)) return
        n=csf_counts_by_block(block)
        first=mixing_offsets_by_block(block)+(index-eigenvalue_offsets_by_block(block)-1)*n+1
        call ensure_debug_output()
        write(angular_debug_unit,*) index,block,n,mixing_offsets_by_block(block)
        write(angular_debug_unit,'(/,"Configuration mixing coefficients:")')
        write(angular_debug_unit,'(1x,6es13.4e3)') csf_mixing_coefficients(first:first+n-1)
    end subroutine
end module scf_level_output
