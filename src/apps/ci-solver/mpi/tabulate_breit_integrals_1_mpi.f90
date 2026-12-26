! Precompute this rank's first group of Breit radial integrals.
module tabulate_breit_integrals_1_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: tabulate_breit_integrals_1_mpi
contains

    subroutine tabulate_breit_integrals_1_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)

        !  Module dependencies
        use breit_integral_tables, only: breit_integral_indices_1, breit_integral_values_1

        ! Procedure interfaces
        use tabulate_breit_integrals_1_interface, only: tabulate_breit_integrals_1

        ! Module dependencies
        use mpi_utilities, only: allreduce_mpi_real_sum
        use mpi_utilities, only: allreduce_mpi_integer_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank, mpi_process_count
        integer             :: max_orbital_two_j

        ! Local declarations
        integer :: breit_integral_count

        call tabulate_breit_integrals_1 ((mpi_rank), (mpi_process_count), breit_integral_count, max_orbital_two_j)

        ! Share the radial integrals and their indices across ranks.

        call allreduce_mpi_integer_sum (breit_integral_indices_1, breit_integral_count)
        call allreduce_mpi_real_sum (breit_integral_values_1, breit_integral_count)

        return
    end subroutine tabulate_breit_integrals_1_mpi
end module tabulate_breit_integrals_1_mpi_interface
