! The serial and MPI disk paths traverse the same ordered lower triangle.
module rci_disk_product
    use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit
    use ci_restart_units, only: restart_matrix_unit
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use input_error_handling, only: abort_input, fail_input_io
    use memory_settings, only: memory_report_mode
    use rci_restart_records, only: read_matrix_header, read_matrix_row
    use sparse_dot_and_scatter, only: sparse_dot_scatter
    implicit none (type, external)
    private
    public :: multiply_local_rows, report_storage_choice

    abstract interface
        subroutine sum_products(vectors)
            import :: real64
            implicit none (type, external)
            real(real64), contiguous, intent(inout) :: vectors(:,:)
        end subroutine
    end interface
contains
    subroutine report_storage_choice(block, order, storage, entries, limit, parallel)
        use solver_memory, only: ci_direct, ci_disk, ci_sparse, ci_dense
        integer, intent(in) :: block, order, storage, limit
        integer(int64), intent(in) :: entries
        logical, intent(in) :: parallel
        character(8) :: mode

        if (memory_report_mode() /= 2) return
        select case (storage)
        case (ci_direct)
            mode = "direct"
        case (ci_disk)
            mode = "disk"
        case (ci_sparse)
            mode = "sparse"
        case (ci_dense)
            mode = "dense"
        case default
            return
        end select
        write(error_unit,'(*(g0))') "CI storage block=",block," order=",order," mode=",trim(mode), &
            " max_rank_entries=",entries," limit=",limit," unit=",trim(merge("entries","words  ",parallel))
    end subroutine

    subroutine multiply_local_rows(order, vectors, input, output, rank, ranks, reduce, abort_handler)
        integer, intent(in) :: order, vectors, rank, ranks
        real(real64), intent(in) :: input(order,vectors)
        real(real64), intent(out) :: output(order,vectors)
        procedure(sum_products), optional :: reduce
        procedure(abort_input), optional :: abort_handler
        integer, allocatable :: partners(:)
        real(real64), allocatable :: values(:)
        integer :: row, entries, rhs, status
        real(real64) :: with_diagonal, dot, seconds
        logical :: detail
        integer(int64) :: started, positioned, before_read, after_read, local_done, finished, rate
        integer(int64) :: read_ticks, rows, elements

        allocate(partners(order),values(order),stat=status)
        if (status /= 0) call fail_input_io(status,-1,"CI disk product allocation",abort_handler)
        output = 0.0_real64
        detail = memory_report_mode() == 2
        if (detail) then
            read_ticks = 0
            rows = 0
            elements = 0
            call system_clock(started,rate)
        end if
        call read_matrix_header(restart_matrix_unit,order,rank,ranks,abort_handler)
        if (detail) call system_clock(positioned)
        do row = rank+1,order,ranks
            if (detail) call system_clock(before_read)
            call read_matrix_row(restart_matrix_unit,row,entries,values,partners,abort_handler)
            if (detail) then
                call system_clock(after_read)
                read_ticks = read_ticks + (after_read-before_read)
                rows = rows+1
                elements = elements+int(entries,int64)
            end if
            do rhs = 1,vectors
                with_diagonal = output(row,rhs) + (values(entries)-hamiltonian_energy_shift)*input(row,rhs)
                call sparse_dot_scatter(int(entries,int64)-1,input(:,rhs),output(:,rhs),partners,values,input(row,rhs),dot)
                output(row,rhs) = with_diagonal + dot
            end do
        end do
        if (detail) call system_clock(local_done)
        if (present(reduce)) call reduce(output)
        if (detail) then
            call system_clock(finished)
            if (rate <= 0) return
            if (.not. present(reduce)) finished = local_done
            seconds = 1.0_real64/real(rate,real64)
            write(error_unit,'(*(g0))') "CI disk product rank=",rank," order=",order," vectors=",vectors, &
                " rows=",rows," backspaces=0 absolute_seeks=1"," entries=",elements, &
                " position_header_s=",real(positioned-started,real64)*seconds, &
                " read_check_s=",real(read_ticks,real64)*seconds, &
                " local_work_s=",real(local_done-positioned-read_ticks,real64)*seconds, &
                " reduction_s=",real(finished-local_done,real64)*seconds
        end if
    end subroutine
end module rci_disk_product
