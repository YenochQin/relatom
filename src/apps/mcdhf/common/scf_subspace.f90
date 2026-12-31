! The full solve is local to the owner. Workers need the packed span
! for the eigenvectors and energies. Both paths share the root mapping.
module scf_subspace
    use iso_fortran_env, only: real64,int64
    use solver_dimensions, only: davidson_options,davidson_workspace_size
    use atomic_calculation_state, only: requested_level_indices
    use eigenstate_expansions, only: shifted_eigenvalues,csf_mixing_coefficients
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block,eigenvector_counts_by_block,highest_selected_level_by_block
    use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets
    use orbital_csf_basis, only: csf_count
    use ci_root_phase, only: orient_ci_root
    use input_error_handling, only: abort_input,fail_input_io
    implicit none (type,external)
    private
    type, public :: subspace
        integer :: n, roots, levels, initial, limit, block, offset, first, length
        integer :: width, budget
        logical :: warm=.false.
        real(real64), allocatable :: work(:), diagonal(:)
        integer, allocatable :: scratch(:), selected(:)
    contains
        procedure :: configure
        procedure :: diagonal_values
        procedure :: publish
    end type
contains
    subroutine configure(self,block,csf_offset,first,offset,total,options,owner,abort_handler)
        class(subspace), intent(out) :: self
        integer, intent(in) :: block,csf_offset,first,offset,total
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: owner
        procedure(abort_input), optional :: abort_handler

        self%block=block
        self%first=first
        self%offset=offset
        self%n=csf_count
        self%initial=options%initial_order(csf_count)
        self%roots=highest_selected_level_by_block(block)
        self%levels=eigenvector_counts_by_block(block)
        associate(n=>self%n,roots=>self%roots,levels=>self%levels)
            if (n/=csf_counts_by_block(block).or.csf_offset<0.or.csf_offset>total-n.or.first<0.or.offset<0.or. &
                levels<1.or.levels>roots.or.roots>min(self%initial,n).or. &
                first+int(levels,int64)>min(size(shifted_eigenvalues),size(requested_level_indices)).or. &
                offset+int(n,int64)*levels>size(csf_mixing_coefficients,kind=int64)) &
                call fail_input_io(0,-1,"Invalid MCDHF block or root offsets",abort_handler)
            associate(indices=>requested_level_indices(first+1:first+levels))
                if (minval(indices)<1.or.maxval(indices)/=roots) &
                    call fail_input_io(0,-1,"Invalid MCDHF root",abort_handler)
            end associate
            self%limit=options%subspace_limit(n,roots)
            self%length=davidson_workspace_size(n,roots,self%limit)
            if (self%length==0) call fail_input_io(0,-1,"MCDHF Davidson workspace offsets overflow",abort_handler)
            if (.not.owner) self%length=davidson_workspace_size(n,roots,0)
            if (self%limit>0) then
                self%width=options%expansion_width(roots,.false.)
                self%budget=options%mcdhf_iteration_limit(n,roots)
            end if
        end associate
    end subroutine

    subroutine diagonal_values(self,rank,ranks)
        class(subspace), intent(inout) :: self
        integer, intent(in) :: rank,ranks
        integer :: column
        if (ranks>1) self%diagonal=0
        do column=rank+1,self%n,ranks
            self%diagonal(column)=hamiltonian_values(stored_segment_end_offsets(column))
        end do
    end subroutine

    subroutine publish(self,abort_handler)
        class(subspace), intent(in) :: self
        procedure(abort_input), optional :: abort_handler
        integer :: level,root,source,destination
        if (self%n==1) then
            shifted_eigenvalues(self%first+1)=0.0_real64
            csf_mixing_coefficients(self%offset+1)=1.0_real64
            return
        end if
        do level=1,self%levels
            root=requested_level_indices(self%first+level)
            source=(root-1)*self%n
            destination=self%offset+(level-1)*self%n
            shifted_eigenvalues(self%first+level)=self%work(self%n*self%roots+root)
            csf_mixing_coefficients(destination+1:destination+self%n)=self%work(source+1:source+self%n)
            call orient_ci_root(csf_mixing_coefficients(destination+1:destination+self%n),self%block, &
                root,"diagonalization",normalize=.false.,abort_handler=abort_handler)
        end do
    end subroutine
end module scf_subspace
