! The serial and MPI disk paths traverse the same ordered lower triangle.
module rci_disk_product
    use, intrinsic :: iso_fortran_env, only: real64
    use ci_restart_units, only: restart_matrix_unit
    use input_error_handling, only: abort_input, fail_input_io
    use rci_restart_records, only: read_matrix_header, read_matrix_row
    use ci_disk_rows, only: accumulate_row
    implicit none (type, external)
    private
    public :: multiply_local_rows

    abstract interface
        subroutine sum_products(vectors)
            import :: real64
            implicit none (type, external)
            real(real64), contiguous, intent(inout) :: vectors(:,:)
        end subroutine
    end interface
contains
    subroutine multiply_local_rows(order, vectors, input, output, rank, ranks, reduce, abort_handler)
        integer, intent(in) :: order, vectors, rank, ranks
        real(real64), intent(in) :: input(order,vectors)
        real(real64), intent(out) :: output(order,vectors)
        procedure(sum_products), optional :: reduce
        procedure(abort_input), optional :: abort_handler
        integer, allocatable :: partners(:)
        real(real64), allocatable :: values(:)
        integer :: row, entries, status

        allocate(partners(order),values(order),stat=status)
        if (status /= 0) call fail_input_io(status,-1,"CI disk product allocation",abort_handler)
        output = 0.0_real64
        call read_matrix_header(restart_matrix_unit,order,rank,ranks,abort_handler)
        do row = rank+1,order,ranks
            call read_matrix_row(restart_matrix_unit,row,entries,values,partners,abort_handler)
            call accumulate_row(order,vectors,row,entries,values,partners,input,output)
        end do
        if (present(reduce)) call reduce(output)
    end subroutine
end module rci_disk_product
