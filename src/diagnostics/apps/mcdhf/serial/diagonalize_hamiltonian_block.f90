module diagonalize_hamiltonian_block_interface
    use iso_fortran_env, only: real64,error_unit
    use scf_eigen_storage, only: eigen_space
    use solver_dimensions, only: davidson_options
    use atomic_calculation_state, only: requested_level_indices
    use mcdhf_initial_basis, only: reuse_complete_basis
    use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices
    use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis
    use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix
    use davidson_eigensolver, only: solve_davidson_eigenpairs
    use iso_fortran_env, only: int64,output_unit
    use mcdhf_solver_memory, only: basis_boundary
    use scf_detail, only: detailed_scf
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block
contains
    subroutine diagonalize_hamiltonian_block(first_davidson_solve,block,csf_offset,first,offset,total,options,validated_warm)
        logical, intent(in) :: first_davidson_solve
        integer, intent(in) :: block,csf_offset,first,offset,total
        type(davidson_options), intent(in) :: options
        logical, optional, intent(in) :: validated_warm
        type(eigen_space) :: space
        integer :: iterations,products,status
        real(real64) :: energy_tol, coefficient_tol, residual_tol
        integer :: low,high,initial
        logical :: high_end

        call space%configure(block,csf_offset,first,offset,total,options,.true.)
        associate(indices=>requested_level_indices(first+1:first+space%levels),n=>space%n, &
            roots=>space%roots,limit=>space%limit)
            if (n==1) then
                call space%publish()
                return
            end if
            call space%allocate_basis()
            if (limit>0.and..not.first_davidson_solve) &
                space%warm=reuse_complete_basis(indices,roots,n,offset,space%work,validated_warm)
            initial=roots
            if (.not.space%warm) call estimate_sparse_initial_basis(space%initial,n,initial,space%work, &
                hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices)
            call space%basis%touch(8_int64*n*roots)
            call basis_boundary(block,roots,limit,space%warm,space%work)
            if (limit>0) then
                if (detailed_scf) then
                    call options%report_block(n,roots,limit,space%width,space%budget)
                    write(output_unit,'(a,/,a,t32,a,i0,/,a,t32,a,i0,/,a,l1)') &
                        "Davidson eigensolver","iteration_limit","= ",space%budget, &
                        "requested_davidson_root_count","= ",roots,"Davidson warm start=",space%warm
                end if
                call space%build_diagonal(0,1)
                call space%allocate_scratch()
                call basis_boundary(block,roots,limit,space%warm,space%work,space%diagonal,space%scratch,space%selected)
                low=1
                high=roots
                energy_tol=options%eigenvalue_tolerance
                coefficient_tol=options%coefficient_tolerance
                residual_tol=options%residual_tolerance
                call solve_davidson_eigenpairs(multiply_sparse_symmetric_matrix,n,limit,space%diagonal, &
                    low,high,space%selected,initial,space%width,energy_tol,coefficient_tol,residual_tol,space%budget, &
                    space%work,size(space%work),space%scratch,size(space%scratch),high_end,iterations,products,status)
                if (status/=0) then
                    write(error_unit,'(a,i0,a,i0)') "MCDHF Davidson failed, block=",block," status=",status
                    error stop 1
                end if
                if (detailed_scf) write(output_unit,'(a,t32,a,i0)') &
                    "iteration_count","= ",iterations,"matrix_vector_product_count","= ",products
            end if
        end associate
        call space%publish()
    end subroutine
end module diagonalize_hamiltonian_block_interface
