module mcp_angular_coefficients_mpi
    use iso_fortran_env, only: int64
    use angular_generation, only: angular_block, report_generated
    use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use mpi_f08, only: mpi_comm
    use mpi_state, only: mpi_rank
    use angular_mpi_block, only: prepare_mpi, generate_mpi, finish_mpi, report_mpi
    use angular_output, only: angular_writer, angular_parent
    use angular_sort_budget, only: sort_policy
    use mpi_shared_csf_descriptors, only: release_shared_csf
    implicit none (type, external)
    private
    public :: compute_spin_angular_coefficients_mpi
contains
    subroutine compute_spin_angular_coefficients_mpi(symmetry_block_index,output,reuse,memory_domain,policy)
        integer, intent(in) :: symmetry_block_index
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: reuse
        type(mpi_comm), intent(in) :: memory_domain
        type(sort_policy), intent(in) :: policy
        type(angular_block) :: work
        integer(int64) :: generated(31:32+max_coulomb_multipole_rank), retained_columns

        call prepare_mpi(work,output,symmetry_block_index,reuse,memory_domain,policy,retained_columns)
        call allocate_angular_buffer()
        call generate_mpi(work,output,retained_columns,generated)
        call release_shared_csf()
        call release_angular_buffer()
        call report_generated(generated,mpi_rank)
        call finish_mpi(work,output,generated)
        call report_mpi(work,output,reuse,retained_columns,generated)
    end subroutine
end module mcp_angular_coefficients_mpi
