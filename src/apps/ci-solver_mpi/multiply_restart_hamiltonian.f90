! Apply the Hamiltonian represented by the CI restart records to trial vectors.
module multiply_restart_hamiltonian_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: multiply_restart_hamiltonian
contains

    ! Stream the stored lower triangle from the CI restart file.
    subroutine multiply_restart_hamiltonian(matrix_order, vector_count, input_vectors, output_vectors)
        use, intrinsic :: iso_fortran_env, only: real64
        use rci_disk_product, only: multiply_local_rows
        use mpi_state, only: mpi_rank, mpi_process_count
        use mpi_io_errors, only: abort_input_mpi
        integer, intent(in) :: matrix_order, vector_count
        real(real64), intent(in) :: input_vectors(matrix_order,vector_count)
        real(real64), intent(inout) :: output_vectors(matrix_order,vector_count)

        call multiply_local_rows(matrix_order,vector_count,input_vectors,output_vectors,mpi_rank,mpi_process_count, &
            reduce_products,abort_input_mpi)
    end subroutine multiply_restart_hamiltonian

    subroutine reduce_products(vectors)
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_utilities, only: allreduce_mpi_real_sum
        real(real64), contiguous, intent(inout) :: vectors(:,:)
        integer :: value_count

        value_count = checked_mpi_count(size(vectors,kind=mpi_count_kind),"multiply_restart_hamiltonian")
        call allreduce_mpi_real_sum(vectors,value_count)
    end subroutine
end module multiply_restart_hamiltonian_interface
