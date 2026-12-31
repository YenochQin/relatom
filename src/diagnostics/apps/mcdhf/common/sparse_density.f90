! Direct per-position evaluation and the phase convention shared by window scans.
module sparse_density
    use iso_fortran_env, only: int64, real64, error_unit
    use contraction_budget, only: density_policy, configure_density, cache_budget
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_position_column
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: direct_density, configure_density, cache_budget, density_policy, report_fallback

    type :: direct_density
        integer :: block = 0
        ! Nonzero only on an uncached diagnostic scan.
        integer :: phase_orbitals(2) = 0
        logical :: eol = .false.
        integer(int64) :: evaluations = 0
    contains
        procedure :: lookup, element
    end type
contains
    subroutine report_fallback(block,reason,needed,available)
        integer, intent(in) :: block
        character(*), intent(in) :: reason
        integer(int64), intent(in) :: needed,available
        write(error_unit,'(a,2(a,i0),2a,2(a,i0))') "Angular cache fallback", &
            " rank=",angular_input%file%header%rank," block=",block," ",trim(reason), &
            " requested_bytes=",needed," available_bytes=",available
    end subroutine

    ! C' = D C for all roots implies rho' = D rho D. The signs come from
    ! the actual two CSFs, independently of the radial integral labels.
    integer function density_phase(orbitals,block,row,column) result(factor)
        use csf_quantum_queries, only: csf_occupation
        use symmetry_block_offsets, only: csf_offsets_by_block
        integer, intent(in) :: orbitals(2),block,row,column
        integer :: offset,i,k

        factor = 1
        if (row==column) return
        offset = csf_offsets_by_block(block)
        do i=1,2
            k = orbitals(i)
            if (k==0) cycle
            if (mod(csf_occupation(k,row+offset)+csf_occupation(k,column+offset),2)==1) factor = -factor
        end do
    end function

    subroutine lookup(self,position,value,is_diagonal)
        class(direct_density), intent(inout) :: self
        integer, intent(in) :: position
        real(real64), intent(out) :: value
        logical, intent(out) :: is_diagonal
        integer :: column,row
        integer(int64) :: local

        local = sparse_position_column(angular_input%current,int(position,int64))
        if (local == 0) call fail_file_io("Density position",0,"Invalid local column",self%block)
        column = int(angular_input%file%header%rank+1+(local-1)*angular_input%file%header%rank_count)
        row = angular_input%current%row_indices(position)
        is_diagonal = row == column
        value = self%element(row,column)
        self%evaluations = self%evaluations+1
    end subroutine

    real(real64) function element(self,row,column) result(value)
        class(direct_density), intent(in) :: self
        integer, intent(in) :: row,column
        integer :: block
        block = self%block
        value = csf_density_matrix_element(self%eol,row,column,block)
        if (self%phase_orbitals(1)>0) value = value*density_phase(self%phase_orbitals,block,row,column)
    end function
end module sparse_density
