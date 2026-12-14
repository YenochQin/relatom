program descriptor_collectives
   use iso_fortran_env, only: int8
   use csf_coupling_data, only: csf_angular_code_count, csf_total_j_slot, csf_parity_slot
   use grasp_parameters, only: max_orbitals
   use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_world, mpi_finalize
   use mpi_csf_collectives, only: require_collective_success
   use mpi_shared_csf_descriptors, only: allocate_shared_csf, publish_shared_csf, release_shared_csf, shared_csf_pool
   use csf_quantum_queries, only: shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes, &
       csf_occupation, csf_subshell_quantum_code, csf_cumulative_coupling
   implicit none (type, external)
   integer(int8), allocatable :: occupations(:,:),quantum(:,:,:),couplings(:,:)
   type(shared_csf_pool), asynchronous :: occupation_pool
   integer :: rank, status, i, j
   character(len=16) :: scenario
   call mpi_init(status)
   call mpi_comm_rank(mpi_comm_world,rank,status)
   call get_command_argument(1,scenario)
   status=0
   if (scenario == "error" .and. rank == 1) status=-1
   call require_collective_success(status)
   allocate(occupations(max_orbitals,3), quantum(max_orbitals,3,3), couplings(csf_angular_code_count,3))
   do j=1,3
      do i=1,max_orbitals
         occupations(i,j)=int(mod(i+j,127),int8)
      end do
   end do
   couplings(:max_orbitals,:)=-occupations
   couplings(csf_total_j_slot,:)=[1,2,127]
   couplings(csf_parity_slot,:)=[1,-1,-1]
   quantum(:,1,:)=occupations
   quantum(:,2,:)=couplings(:max_orbitals,:)
   quantum(:,3,:)=1_int8

   call allocate_shared_csf(3)
   associate(shared_occupations => shared_csf_occupations, subshell_codes => shared_csf_subshell_codes, &
             angular_codes => shared_csf_angular_codes)
      if (rank == 0) call fill_shared_arrays(shared_occupations, subshell_codes, angular_codes)
   end associate
   call publish_shared_csf()
   if (any(shared_csf_occupations /= occupations)) error stop "shared occupations"
   if (any(shared_csf_subshell_codes /= quantum)) error stop "shared quantum codes"
   if (any(shared_csf_angular_codes /= couplings)) error stop "shared angular codes"
   if (csf_occupation(2,3) /= occupations(2,3)) error stop "shared occupation query"
   if (csf_subshell_quantum_code(2,2,3) /= quantum(2,2,3)) error stop "shared subshell query"
   if (csf_cumulative_coupling(csf_parity_slot,3) /= couplings(csf_parity_slot,3)) error stop "shared coupling query"

   call occupation_pool%allocate(2, occupation_only=.true.)
   if (rank == 0) call fill_shared_arrays(occupation_pool%occupations)
   call occupation_pool%publish()
   if (any(shared_csf_occupations /= occupations)) error stop "allocating another pool changed the binding"
   call occupation_pool%bind()
   if (associated(shared_csf_subshell_codes) .or. associated(shared_csf_angular_codes)) error stop "occupation-only binding"
   call release_shared_csf()
   if (any(shared_csf_occupations /= occupations(:,2:3))) error stop "releasing another pool changed the binding"
   call occupation_pool%release()
   if (associated(shared_csf_occupations) .or. associated(shared_csf_subshell_codes) .or. &
       associated(shared_csf_angular_codes)) error stop "shared descriptor release"

   call allocate_shared_csf(2, occupation_only=.true.)
   if (associated(shared_csf_subshell_codes) .or. associated(shared_csf_angular_codes)) error stop "occupation-only allocation"
   associate(shared_occupations => shared_csf_occupations)
      if (rank == 0) call fill_shared_arrays(shared_occupations)
   end associate
   call publish_shared_csf()
   if (any(shared_csf_occupations /= occupations(:,2:3))) error stop "reopened shared occupations"
   call release_shared_csf()

   deallocate(occupations,quantum,couplings)
   call mpi_finalize(status)
   print *, "PASS shared descriptor storage"
contains
   subroutine fill_shared_arrays(occupation_buffer, subshell_buffer, angular_buffer)
      integer(int8), intent(out) :: occupation_buffer(:,:)
      integer(int8), optional, intent(out) :: subshell_buffer(:,:,:), angular_buffer(:,:)

      if (present(subshell_buffer) .and. present(angular_buffer)) then
         occupation_buffer = occupations
         subshell_buffer = quantum
         angular_buffer = couplings
      else
         occupation_buffer = occupations(:,2:3)
      end if
   end subroutine fill_shared_arrays
end program descriptor_collectives
