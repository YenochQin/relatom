! Direct per-position evaluation shared by window scans.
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
        logical :: eol = .false.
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
    end subroutine

    real(real64) function element(self,row,column) result(value)
        class(direct_density), intent(in) :: self
        integer, intent(in) :: row,column
        integer :: block
        block = self%block
        value = csf_density_matrix_element(self%eol,row,column,block)
    end function
end module sparse_density
