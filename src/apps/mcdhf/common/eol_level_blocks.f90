module eol_level_blocks
    implicit none (type, external)

    ! Map each selected EOL root to the Hamiltonian symmetry block that owns it.
    integer, pointer :: level_block_indices(:) => null()
end module eol_level_blocks
