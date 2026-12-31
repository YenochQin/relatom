module isotope_fixed_groups
    use isotope_group_storage
    use iso_fortran_env, only: int64
    use memory_settings, only: observed_room
    implicit none (type, external)
    private :: int64, observed_room
contains
    subroutine start_serial_groups(levels,points)
        integer, intent(in) :: levels,points
        integer :: status,elements
        integer(int64) :: room

        elements = group_elements(levels,points)
        if (elements == 0) error stop "Isotope group size exceeds count capacity"
        room = observed_room()
        if (room >= 0 .and. room < group_bytes(elements,group_count)) &
            error stop "Insufficient memory for 384 isotope groups"
        call allocate_groups(levels,points,0,1,status)
        if (status /= 0) error stop "Cannot allocate 384 isotope groups"
    end subroutine
end module isotope_fixed_groups
