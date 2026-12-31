module ci_disk_rows
    use iso_fortran_env, only: real64, int64
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use sparse_dot_and_scatter, only: sparse_dot_scatter
    implicit none (type, external)
    private
    public :: accumulate_row
contains
    subroutine accumulate_row(order,vectors,row,entries,values,partners,input,output)
        integer, intent(in) :: order,vectors,row,entries,partners(:)
        real(real64), intent(in) :: values(:),input(order,vectors)
        real(real64), intent(inout) :: output(order,vectors)
        integer :: rhs
        real(real64) :: with_diagonal,dot
        do rhs = 1,vectors
            with_diagonal = output(row,rhs) + (values(entries)-hamiltonian_energy_shift)*input(row,rhs)
            call sparse_dot_scatter(int(entries,int64)-1,input(:,rhs),output(:,rhs),partners,values,input(row,rhs),dot)
            output(row,rhs) = with_diagonal + dot
        end do
    end subroutine
end module ci_disk_rows
