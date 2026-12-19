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
        integer, intent(in) :: matrix_order, vector_count
        real(real64), intent(in) :: input_vectors(matrix_order,vector_count)
        real(real64), intent(inout) :: output_vectors(matrix_order,vector_count)

        call multiply_local_rows(matrix_order,vector_count,input_vectors,output_vectors,0,1)
    end subroutine multiply_restart_hamiltonian
end module multiply_restart_hamiltonian_interface
