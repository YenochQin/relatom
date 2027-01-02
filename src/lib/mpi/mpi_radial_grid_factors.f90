module mpi_radial_grid_factors
    use mpi_state, only: mpi_allreduce, mpi_in_place, mpi_integer, mpi_min, mpi_comm_world
    use mpi_io_errors, only: check_mpi_status
    implicit none (type, external)
    private
    public :: agree_radial_capacity
contains
    ! Also reduces the 0/1 completion flag before any rank publishes.
    subroutine agree_radial_capacity(value)
        integer, intent(inout) :: value
        integer :: status

        call mpi_allreduce(mpi_in_place,value,1,mpi_integer,mpi_min,mpi_comm_world,status)
        call check_mpi_status(status,"Radial factor capacity agreement")
    end subroutine
end module mpi_radial_grid_factors
