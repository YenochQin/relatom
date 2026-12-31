module jj2lsj_input
    use csf_full_basis_reader, only: load_csf_basis
    use csf_pair_angular_state, only: core_orbital_count
    use read_mixing_blocks_interface, only: read_mixing_blocks
    implicit none (type, external)
    private
    public :: read_conversion_basis
contains
    subroutine read_conversion_basis(name,kind)
        character(*), intent(in) :: name
        integer, intent(in) :: kind
        integer :: status

        call load_csf_basis(name,core_orbital_count,status)
        if (status/=0) error stop "JJ2LSJ descriptor basis load failed"
        call read_mixing_blocks(name,kind)
    end subroutine
end module jj2lsj_input
