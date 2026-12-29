! Ordered target orbitals only. A header cannot authenticate a descriptor or a WFN.
module radial_header_table
    use iso_c_binding, only: c_char, c_int32_t, c_null_char, c_size_t
    use csf_descriptor_c_bindings, only: rust_descriptor_read_radial_header
    use grasp_parameters, only: max_orbitals, csf_orbital_letters
    implicit none (type, external)
    private
    public :: radial_header, read_radial_header

    type :: radial_header
        integer :: count = 0, core_count = 0, electrons = 0
        integer, allocatable :: n(:), kappa(:), l(:)
    end type
contains
    subroutine read_radial_header(path, header, problem)
        character(*), intent(in) :: path
        type(radial_header), intent(out) :: header
        character(:), allocatable, intent(out) :: problem
        character(kind=c_char,len=1024) :: message
        integer(c_int32_t) :: status, counts(3), table(2,max_orbitals)

        status = rust_descriptor_read_radial_header(path//c_null_char, table, int(max_orbitals,c_size_t), &
            counts, message, len(message,kind=c_size_t))
        if (status /= 0) then
            problem = message(:index(message,c_null_char)-1)
            return
        end if
        header%count = counts(1)
        header%core_count = counts(2)
        header%electrons = counts(3)
        header%n = table(1,:header%count)
        header%kappa = table(2,:header%count)
        header%l = merge(header%kappa,-header%kappa-1,header%kappa > 0)
        if (any(header%l >= len(csf_orbital_letters))) then
            problem = "unsupported orbital letter for radial estimation"
        else if (header%electrons < sum(2*abs(header%kappa(:header%core_count)))) then
            problem = "electron_count is smaller than the closed-core population"
        else if (header%electrons > sum(2*abs(header%kappa))) then
            problem = "electron_count exceeds the orbital table capacity"
        end if
    end subroutine
end module radial_header_table
