module open_mcp_outputs_interface
    use iso_fortran_env, only: int64
    use angular_output, only: angular_writer, generation_busy
    use orbital_csf_basis, only: orbital_count, orbital_two_j
    use atomic_calculation_state, only: electron_count
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use mcp_generation_options, only: max_coulomb_multipole_rank, diagonal_only, use_first_order_restriction
    use read_calculation_options_interface, only: read_calculation_options
    implicit none (type, external)
    private
    public :: open_mcp_outputs
contains
    subroutine open_mcp_outputs(output,path,core,basis)
        type(angular_writer), intent(out) :: output
        character(*), intent(in) :: path,basis
        integer, intent(in) :: core
        integer(int64) :: generation

        max_coulomb_multipole_rank = maxval(orbital_two_j(:orbital_count))
        call read_calculation_options()
        call system_clock(generation)
        if (generation < 0) error stop "Angular generation clock unavailable"
        do while (generation_busy(path,generation))
            if (generation == huge(generation)) error stop "Angular generation overflow"
            generation = generation+1
        end do
        call output%open(path,0,1,generation,core,max_coulomb_multipole_rank,electron_count,orbital_count, &
            csf_counts_by_block(1:symmetry_block_count),merge(1,0,diagonal_only)+merge(2,0,use_first_order_restriction),basis)
    end subroutine
end module open_mcp_outputs_interface
