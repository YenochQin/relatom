! Defines shared array capacities, the orbital packing radix, and CSF encoding constants.
module cal_constants
    implicit none (type, external)

    ! Module interface
    private
    public :: orbital_index_radix, max_radial_points, radial_workspace_capacity, max_orbitals, max_orbitals_minus_one, &
        & max_orbitals_minus_two

    ! Module constants
    ! Orbital letters follow increasing l. The maximum 2j corresponds to the last letter and j = l + 1/2.
    character(len=*), parameter, public :: csf_orbital_letters = "spdfghiklmn"
    integer, parameter, public :: maximum_orbital_two_j = 2*len(csf_orbital_letters)-1
    ! External fixed-width paths, in bytes. C terminators and derived suffixes are extra.
    integer, parameter, public :: max_path_length = 1024
    ! Packed integral labels use orbital indices as digits in this radix.
    integer, parameter :: orbital_index_radix = 215
    integer, parameter :: max_radial_points = 590
    ! Grid construction fills ten extra workspace points after the active grid.
    integer, parameter :: radial_workspace_capacity = max_radial_points + 10
    integer, parameter :: max_orbitals = 127
    integer, parameter :: max_orbitals_minus_one = max_orbitals - 1
    integer, parameter :: max_orbitals_minus_two = max_orbitals - 2
    ! Reserve two slots beyond the orbital codes for total 2J+1 and parity in each CSF column.
    integer, parameter, public :: csf_total_j_slot = max_orbitals + 1
    integer, parameter, public :: csf_parity_slot = max_orbitals + 2
    integer, parameter, public :: csf_angular_code_count = csf_parity_slot
end module cal_constants
