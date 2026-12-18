! One rank-local block at a time. Store D(i,j) without either the angular
! coefficient or the off-diagonal factor.
module sparse_density
    use iso_fortran_env, only: int64, real64, error_unit
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_position_column
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: block_density, configure_density, cache_budget, density_policy, report_fallback

    integer(int64), parameter :: mib = 1048576_int64
    integer(int64), protected :: cache_budget = 64*mib
    character(8), protected :: density_policy = "block"

    type :: block_density
        character(8) :: mode = "direct"
        integer :: block = 0
        logical :: eol = .false.
        integer(int64) :: bytes = 0, evaluations = 0, hits = 0
        real(real64), allocatable :: values(:)
        integer(int64), allocatable :: diagonal(:)
    contains
        procedure :: prepare
        procedure :: lookup
    end type
contains
    subroutine configure_density()
        character(32) :: value
        integer :: status
        integer(int64) :: amount

        call get_environment_variable("RELATOM_DENSITY_MODE",value,status=status)
        if (status == 1) value = "block"
        if (status /= 0 .and. status /= 1) call fail_file_io("RELATOM_DENSITY_MODE",status,"Invalid setting")
        select case (value)
        case ("direct","block")
            density_policy = value
        case default
            call fail_file_io("RELATOM_DENSITY_MODE",0,"Expected block or direct")
        end select
        call get_environment_variable("RELATOM_CONTRACTION_MIB",value,status=status)
        if (status == 1) value = "64"
        if (status /= 0 .and. status /= 1) call fail_file_io("RELATOM_CONTRACTION_MIB",status,"Invalid setting")
        if (len_trim(value) == 0 .or. verify(trim(value),"0123456789") /= 0) &
            call fail_file_io("RELATOM_CONTRACTION_MIB",0,"Expected nonnegative integer MiB per rank")
        read(value,*,iostat=status) amount
        if (status /= 0) call fail_file_io("RELATOM_CONTRACTION_MIB",status,"Invalid integer")
        if (amount > shiftr(huge(amount),20)) call fail_file_io("RELATOM_CONTRACTION_MIB",0,"Byte count overflow")
        cache_budget = amount*mib
    end subroutine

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
        needed = 8*(count+words)
        if (needed <= available) then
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
        self%evaluations = self%evaluations+1
    end subroutine
end module sparse_density
