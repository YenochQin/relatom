module radial_node_count
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    use radial_extrema, only: radial_peaks,find_extrema,count_signs
    implicit none (type, external)
    private
    public :: count_radial_nodes
contains
    subroutine count_radial_nodes(radial_values,last_radial_index,node_count,first_extremum_sign)
        real(real64), intent(in) :: radial_values(max_radial_points)
        integer, intent(in) :: last_radial_index
        integer, intent(out) :: node_count
        real(real64), intent(out) :: first_extremum_sign
        type(radial_peaks) :: peaks
        call find_extrema(radial_values,last_radial_index,peaks)
        call count_signs(radial_values,peaks,node_count,first_extremum_sign)
    end subroutine
end module radial_node_count
