! Exercise the production cache API without a solver or a CSF data set.
program cache_io
    use iso_fortran_env, only: real64, int64
    use open_isotope_shift_angular_cache_interface, only: create_angular_cache, finish_angular_cache, &
        write_one_body_pair, write_sms_term, open_isotope_shift_angular_cache, reopen_angular_cache, &
        next_one_body_pair, next_sms_term, set_cache_abort_handler
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use debug_output_settings, only: matrix_element_screening_cutoff
    use orbital_csf_basis, only: csf_count, orbital_count
    use grasp_parameters, only: orbital_index_radix
#ifdef CACHE_MPI
    use mpi_f08, only: mpi_bcast, mpi_comm_rank, mpi_comm_world, mpi_finalize, mpi_init, mpi_logical
    use mpi_io_errors, only: abort_input_mpi
#endif
    implicit none (type, external)
    character(24) :: scenario
    logical :: available(2)
    integer :: op, unit(2), rank, status, pass
#ifdef CACHE_MPI
    integer :: error
    call mpi_init(error)
    call mpi_comm_rank(mpi_comm_world,rank,error)
    call set_cache_abort_handler(abort_input_mpi)
#else
    rank = 0
#endif
    call get_command_argument(1,scenario)
    loaded_csf_basis_id = repeat("a",64)
    matrix_element_screening_cutoff = 1e-10_real64
    csf_count = 3
    orbital_count = 4
    if (rank == 0) then
        print *, "RADIX", orbital_index_radix
        if (scenario == "write" .or. scenario == "empty" .or. scenario == "fail") then
            do op = 1,2
                call create_angular_cache("cache",op,unit(op))
                if (scenario == "fail") call write_one_body_pair(unit(op),1,1,[1.0_real64],[1],[5])
                if (scenario == "write") then
                    if (op == 1) then
                        call write_one_body_pair(unit(op),1,1,[real(real64) ::],[integer ::],[integer ::])
                        call write_one_body_pair(unit(op),1,3,[0.125_real64],[4],[2])
                        call write_one_body_pair(unit(op),3,3,[0.5_real64,-0.25_real64],[1,3],[1,3])
                    else
                        call write_sms_term(unit(op),1,2,0.125_real64,1,2,3,4)
                        call write_sms_term(unit(op),1,2,-0.25_real64,1,2,3,4)
                        call write_sms_term(unit(op),3,3,0.5_real64,4,3,2,1)
                    end if
                end if
                call finish_angular_cache(unit(op),op)
            end do
        end if
    end if

    do pass = 1,2
        if (rank == 0) then
            do op = 1,2
                call open_isotope_shift_angular_cache("cache",available(op),op,status,unit(op))
                if (status /= 0) then
#ifdef CACHE_MPI
                    call abort_input_mpi()
#endif
                    error stop "angular cache I/O error"
                end if
                if (.not.available(op) .and. unit(op) /= -1) error stop "unavailable cache still open"
#ifdef CACHE_MPI
                if (available(op)) close(unit(op))
#endif
            end do
            print *, "AVAILABLE",available
#ifdef CACHE_MPI
            if (scenario == "replace") then
                open(newunit=status,file="cache.isotope.one-body.angular.cache",status="replace",action="write")
                close(status)
            end if
#endif
        end if
#ifdef CACHE_MPI
        call mpi_bcast(available,2,mpi_logical,0,mpi_comm_world,error)
#endif
        do op = 1,2
            if (.not.available(op)) cycle
#ifdef CACHE_MPI
            call reopen_angular_cache("cache",op,unit(op))
#endif
            call verify(unit(op),op)
            close(unit(op))
        end do
    end do
#ifdef CACHE_MPI
    call mpi_finalize(error)
#endif
contains
    elemental logical function changed(actual,expected)
        real(real64), intent(in) :: actual,expected
        changed = transfer(actual,0_int64) /= transfer(expected,0_int64)
    end function

    subroutine verify(file,kind)
        integer, intent(in) :: file,kind
        integer :: col,row,n,bra(4),ket(4),a,b,c,d
        real(real64) :: x(4),v
        if (kind == 1) then
            if (scenario /= "empty") then
                if (.not.next_one_body_pair(file,col,row,n,x,bra,ket)) error stop "missing zero pair"
                if (any([col,row,n] /= [1,1,0])) error stop "zero pair"
                if (.not.next_one_body_pair(file,col,row,n,x,bra,ket)) error stop "missing transfer"
                if (any([col,row,n,bra(1),ket(1)] /= [1,3,1,4,2]) .or. changed(x(1),0.125_real64)) &
                    error stop "transfer"
                if (.not.next_one_body_pair(file,col,row,n,x,bra,ket)) error stop "missing diagonal"
                if (any([col,row,n,bra(:2),ket(:2)] /= [3,3,2,1,3,1,3])) error stop "diagonal"
                if (any(changed(x(:2),[0.5_real64,-0.25_real64]))) error stop "diagonal weights"
            end if
            if (next_one_body_pair(file,col,row,n,x,bra,ket)) error stop "extra pair"
        else
            if (scenario /= "empty") then
                if (.not.next_sms_term(file,col,row,v,a,b,c,d)) error stop "missing SMS"
                if (any([col,row,a,b,c,d] /= [1,2,1,2,3,4]) .or. changed(v,0.125_real64)) error stop "SMS"
                if (.not.next_sms_term(file,col,row,v,a,b,c,d)) error stop "missing repeat"
                if (any([col,row,a,b,c,d] /= [1,2,1,2,3,4]) .or. changed(v,-0.25_real64)) error stop "repeat"
                if (.not.next_sms_term(file,col,row,v,a,b,c,d)) error stop "missing last"
                if (any([col,row,a,b,c,d] /= [3,3,4,3,2,1]) .or. changed(v,0.5_real64)) error stop "last"
            end if
            if (next_sms_term(file,col,row,v,a,b,c,d)) error stop "extra SMS"
        end if
    end subroutine
end program cache_io
