! One synthetic shard with the rank, stride, row counts and two large
! record lengths of Ge AS5. No MPI job or atomic input files are required.
program rci_restart_position
    use, intrinsic :: iso_fortran_env, only: int64, real64, iostat_end
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use sparse_hamiltonian_storage, only: stored_matrix_element_count
    use rci_restart_records, only: scan_rci_matrix_block
    use rci_matrix_file_position, only: revisit_rci_block
    implicit none (type, external)

    integer, parameter :: rank=4, ranks=48, fourth=791144, fifth=810146
    integer, parameter :: prefix_rows=6097, rows4=16483, rows5=16878
    integer :: unit, row, attempt, status, recovered
    real(real64) :: shift
    integer(int64) :: previous_size, new_size

    open(newunit=unit, status="scratch", form="unformatted")
    write(unit) fourth, fourth, rank, ranks
    do row = rank+1, prefix_rows*ranks, ranks
        call write_row(4,row)
    end do
    rewind(unit)
    stored_matrix_element_count = 0
    hamiltonian_energy_shift = 0
    shift = 0
    call scan_rci_matrix_block(unit,4,fourth,fourth,rank,ranks,status,recovered,shift)
    if (status /= 0 .or. recovered /= prefix_rows) error stop "wrong partial row count"
    do row = rank+1+recovered*ranks, fourth, ranks
        call write_row(4,row)
    end do
    call check_block(4,fourth,rows4)
    inquire(unit=unit,size=previous_size)
    call scan_rci_matrix_block(unit,5,fifth,fifth,rank,ranks,status,recovered,shift)
    if (status /= iostat_end .or. recovered /= 0) error stop "missing new block boundary"
    write(unit) fifth, fifth, rank, ranks
    do row = rank+1, fifth, ranks
        call write_row(5,row)
    end do
    call check_block(5,fifth,rows5)
    inquire(unit=unit,size=new_size)
    if (new_size <= previous_size) error stop "appending block 5 did not extend the file"

    ! On a second run the next header is already present. Verify both blocks
    ! and that a reread leaves the file ready for the following scan.
    rewind(unit)
    do attempt = 1,2
        call check_scan(4,fourth,rows4)
        call check_block(4,fourth,rows4)
        call check_scan(5,fifth,rows5)
        call check_block(5,fifth,rows5)
        rewind(unit)
    end do
    close(unit)
    print *, "PASS partial restart, long records and block append"
contains
    subroutine write_row(block,index)
        integer, intent(in) :: block,index
        integer :: entries, j
        entries = 1
        if (block == 4 .and. index == 740645) entries = 13108
        if (block == 4 .and. index == 740693) entries = 10922
        write(unit) entries, 0.0_real64, (real(j,real64),j=1,entries), (j,j=index-entries+1,index)
    end subroutine

    subroutine check_scan(block,order,expected_rows)
        integer, intent(in) :: block,order,expected_rows
        integer :: local_status, rows
        integer(int64) :: expected_entries
        expected_entries = expected_rows
        if (block == 4) expected_entries = expected_entries+13107+10921
        stored_matrix_element_count = 0
        hamiltonian_energy_shift = 0
        call scan_rci_matrix_block(unit,block,order,order,rank,ranks,local_status,rows,shift)
        if (local_status /= 0 .or. rows /= expected_rows .or. stored_matrix_element_count /= expected_entries) then
            write(*,*) "block, rows, expected, entries, expected", block, rows, expected_rows, &
                stored_matrix_element_count, expected_entries
            error stop "wrong block or entry count"
        end if
        if (abs(hamiltonian_energy_shift-real(expected_entries,real64)) > epsilon(shift)) error stop "wrong diagonal sum"
    end subroutine

    subroutine check_block(block,order,expected_rows)
        integer, intent(in) :: block,order,expected_rows
        call revisit_rci_block(unit,order,rank,ranks)
        call check_scan(block,order,expected_rows)
    end subroutine
end program
