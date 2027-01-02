! Factors shared by all level pairs of one multipole block.
module transition_radial_factors
    use iso_fortran_env, only: int64, real64
    use physical_constants, only: vacuum_speed_of_light_au
    use relativistic_parameters, only: relativity
    use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
    implicit none (type, external)
    private
    public :: multipole_factors, prepare_multipole_factors, odd_double_factorial, series_terms

    ! (2*l+1)!! for l=0..10. E9 uses j_10 and 21!! exceeds int32.
    real(real64), parameter :: odd_double_factorial(0:10) = real([1_int64,3_int64,15_int64,105_int64,945_int64, &
        10395_int64,135135_int64,2027025_int64,34459425_int64,654729075_int64,13749310575_int64],real64)
    integer, parameter :: series_terms = 4

    type :: multipole_factors
        integer :: rank, first_column, last_column
        real(real64) :: light_speed, speed_ratio_squared
        real(real64) :: upper_scale, gauge_scale, magnetic_denominator
        real(real64) :: column_scale(3), series_denominator(series_terms,3)
    end type
contains
    subroutine prepare_multipole_factors(factors)
        type(multipole_factors), intent(out) :: factors
        integer :: column, order, i
        real(real64) :: rank, next_rank, ratio

        factors%rank = transition_multipole_rank
        if (factors%rank < 1 .or. factors%rank+1 > ubound(odd_double_factorial,1)) &
            error stop "Unsupported transition multipole rank"
        rank = real(factors%rank,real64)
        next_rank = rank + 1.0_real64
        factors%light_speed = relativity%speed_of_light_au
        ratio = factors%light_speed/vacuum_speed_of_light_au
        if (transition_multipole_type == 0) then
            factors%first_column = 1
            factors%last_column = 3
            factors%speed_ratio_squared = ratio**2
            factors%upper_scale = sqrt(rank/next_rank)
            factors%gauge_scale = sqrt(next_rank/rank)
        else
            factors%first_column = 2
            factors%last_column = 2
            factors%magnetic_denominator = sqrt(rank*next_rank)
        end if
        do column = factors%first_column,factors%last_column
            order = factors%rank - 2 + column
            factors%column_scale(column) = ratio**order
            do i = 1,series_terms
                factors%series_denominator(i,column) = real(i*(2*(order+i)+1),real64)
            end do
        end do
    end subroutine
end module transition_radial_factors
