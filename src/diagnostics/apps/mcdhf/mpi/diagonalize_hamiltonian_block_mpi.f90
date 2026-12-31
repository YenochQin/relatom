module diagonalize_hamiltonian_block_mpi_interface
    use scf_eigen_storage, only: eigen_space
    use solver_dimensions, only: davidson_options
    use atomic_calculation_state, only: requested_level_indices
    use mcdhf_initial_basis, only: reuse_complete_basis
    use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices
    use mpi_davidson, only: mpi_davidson_session,check_block_parameters
    use mpi_davidson_exchange, only: check_mpi
    use mpi_state, only: mpi_process_count,mpi_rank,mpi_bcast,mpi_logical,mpi_comm_world
    use mpi_io_errors, only: abort_input_mpi
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors
    use iso_fortran_env, only: int64,output_unit
    use mcdhf_solver_memory, only: basis_boundary
    use scf_detail, only: detailed_scf
    use debug_output_settings, only: general_debug_flags
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block_mpi
contains
    subroutine diagonalize_hamiltonian_block_mpi(first_davidson_solve,block,csf_offset,first,offset,total,options,validated_warm)
        logical, intent(in) :: first_davidson_solve
        integer, intent(in) :: block,csf_offset,first,offset,total
        type(davidson_options), intent(in) :: options
        logical, optional, intent(in) :: validated_warm
        type(eigen_space) :: space
        integer :: iterations,products,status
        type(mpi_davidson_session) :: session

        call space%configure(block,csf_offset,first,offset,total,options,mpi_rank==0,abort_input_mpi)
        associate(indices=>requested_level_indices(first+1:first+space%levels),n=>space%n, &
            roots=>space%roots,limit=>space%limit)
            call check_block_parameters([block,n,roots,space%levels,csf_offset,first,offset, &
                options%direct_diagonalization_limit,space%initial,options%extra_subspace_columns])
            call check_block_parameters(indices)
            if (n==1) then
                call space%publish()
                return
            end if
            call space%allocate_basis(abort_input_mpi)
            if (mpi_rank==0.and.limit>0.and..not.first_davidson_solve) &
                space%warm=reuse_complete_basis(indices,roots,n,offset,space%work,validated_warm)
            if (present(validated_warm)) then
                space%warm=validated_warm
            else
                call mpi_bcast(space%warm,1,mpi_logical,0,mpi_comm_world,status)
                call check_mpi(status,"MCDHF initial basis selection")
            end if
            if (.not.space%warm) call estimate_mpi_initial_eigenvectors(space%initial,n,roots,space%work, &
                hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices,block)
            if (mpi_rank==0) call space%basis%touch(8_int64*n*roots)
            call basis_boundary(block,roots,limit,space%warm,space%work)
            if (limit>0) then
                if (mpi_rank==0.and.detailed_scf) then
                    call options%report_block(n,roots,limit,space%width,space%budget)
                    write(output_unit,'(a,/,a,t32,a,i0,/,a,t32,a,i0,/,a,l1)') &
                        "Davidson eigensolver","iteration_limit","= ",space%budget, &
                        "requested_davidson_root_count","= ",roots,"Davidson warm start=",space%warm
                end if
                call space%build_diagonal(mpi_rank,mpi_process_count,abort_input_mpi)
                call allreduce_mpi_real_sum(space%diagonal,n)
                call basis_boundary(block,roots,limit,space%warm,space%work,space%diagonal)
                session%report=general_debug_flags(3).or.detailed_scf
                call session%solve(multiply_mpi_sparse_matrix,block,2,space%diagonal,roots,limit,space%width, &
                    space%budget,space%work,iterations,products,status,options=options)
                if (status/=0) call abort_input_mpi()
                if (mpi_rank==0.and.detailed_scf) write(output_unit,'(a,t32,a,i0)') &
                    "iteration_count","= ",iterations,"matrix_vector_product_count","= ",products
            end if
        end associate
        if (mpi_rank==0) call space%publish(abort_input_mpi)
    end subroutine
end module diagonalize_hamiltonian_block_mpi_interface
