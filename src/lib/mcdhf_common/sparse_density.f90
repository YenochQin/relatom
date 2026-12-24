! One rank-local block at a time. Store D(i,j) without either the angular
! coefficient or the off-diagonal factor.
module sparse_density
    use iso_fortran_env, only: int64, real64, error_unit
    use contraction_budget, only: density_policy, configure_density, cache_budget, density_bytes
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_position_column
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: density_phase, block_density, configure_density, cache_budget, density_policy, report_fallback

    type :: block_density
        character(8) :: mode = "direct"
        integer :: block = 0
        ! Nonzero only on an uncached diagnostic scan.
        integer :: phase_orbitals(2) = 0
        logical :: eol = .false.
        integer(int64) :: bytes = 0, evaluations = 0, hits = 0
        real(real64), allocatable :: values(:)
        integer(int64), allocatable :: diagonal(:)
    contains
        procedure :: prepare
        procedure :: lookup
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

    subroutine prepare(self,block,eol,available)
        class(block_density), intent(out) :: self
        integer, intent(in) :: block
        logical, intent(in) :: eol
        integer(int64), intent(in) :: available
        integer(int64) :: count,words,needed
        integer :: status,local,column,position,row,last,block_index

        self%block = block
        self%eol = eol
        count = angular_input%current%sparse_positions
        if (count == 0 .or. angular_input%current%group_count == 0) then
            self%mode = "empty"
            return
        end if
        if (density_policy == "direct") return
        words = (count+63)/64
        needed = density_bytes(count)
        if (needed >= 0 .and. needed <= available) then
            allocate(self%values(count),self%diagonal(words),stat=status)
            if (status == 0) then
                self%mode = "block"
                self%bytes = needed
                self%diagonal = 0
                block_index = block
                associate(b=>angular_input%current,h=>angular_input%file%header)
                    do local = 1,int(b%local_columns)
                        column = h%rank+1+(local-1)*h%rank_count
                        last = b%column_ends(local+1)
                        self%diagonal(1+(last-1)/64) = ibset(self%diagonal(1+(last-1)/64),mod(last-1,64))
                        do position = b%column_ends(local)+1,last
                            row = b%row_indices(position)
                            self%values(position) = csf_density_matrix_element(eol,row,column,block_index)
                        end do
                    end do
                end associate
                self%evaluations = count
                return
            end if
        end if
        if (allocated(self%values)) deallocate(self%values)
        if (allocated(self%diagonal)) deallocate(self%diagonal)
        call report_fallback(block,trim(density_policy)//" to direct",needed,available)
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

    subroutine lookup(self,position,value,is_diagonal,column_hint)
        class(block_density), intent(inout) :: self
        integer, intent(in) :: position
        real(real64), intent(out) :: value
        logical, intent(out) :: is_diagonal
        integer, intent(in), optional :: column_hint
        integer :: column,row,block_index
        integer(int64) :: local

        if (allocated(self%diagonal)) then
            value = self%values(position)
            is_diagonal = btest(self%diagonal(1+(position-1)/64),mod(position-1,64))
            self%hits = self%hits+1
            return
        end if
        if (present(column_hint)) then
            column = column_hint
        else
            local = sparse_position_column(angular_input%current,int(position,int64))
            if (local == 0) call fail_file_io("Density position",0,"Invalid local column",self%block)
            column = int(angular_input%file%header%rank+1+(local-1)*angular_input%file%header%rank_count)
        end if
        row = angular_input%current%row_indices(position)
        is_diagonal = row == column
        block_index = self%block
        value = csf_density_matrix_element(self%eol,row,column,block_index)
        if (self%phase_orbitals(1)>0) value = value*density_phase(self%phase_orbitals,block_index,row,column)
        self%evaluations = self%evaluations+1
    end subroutine
end module sparse_density
