! Parse the requested electric and magnetic multipoles and the level selection restrictions.
module read_multipole_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_multipole_options
contains

    ! Parse the requested multipoles on rank zero and broadcast the codes and J restrictions.
    subroutine read_multipole_options
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use transition_off_diagonal_flags, only: m1_different_j_only_flag, e2_different_j_only_flag
        use transition_matrix_workspace, only: resize_multipole_codes, &
            requested_multipole_count, requested_multipole_codes
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use, intrinsic :: iso_fortran_env, only: real32
        implicit none (type, external)

        ! Local declarations
        integer :: storage_status
        integer :: multipole_code_capacity, token_start_column, input_column, token_end_column, rank_digit_count, &
            & rank_read_status, multipole_rank
        integer :: multipole_index
        logical :: is_electric, is_magnetic, restrict_m1_to_different_j
        logical :: restrict_e2_to_different_j
        character :: multipole_line*256, scanned_character
        character :: multipole_type_character
        character :: multipole_rank_digit
        ! Reserve space for the first requested multipole code.
        multipole_code_capacity = 1
        if (allocated(requested_multipole_codes)) deallocate(requested_multipole_codes)
        allocate(requested_multipole_codes(multipole_code_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "read_multipole_options: cannot allocate requested_multipole_codes"
        if (mpi_rank == 0) then

            do
                write (output_unit, *) "Enter the list of transition specifications"
                write (output_unit, *) " e.g.,  E1,M2  or  E1 M2  or  E1;M2 :"
                do
                    call flush_answer_prompt()
                    read (*, "(A)") multipole_line
                    write (output_unit, "(a)") ""
                    requested_multipole_count = 0
                    ! Scan multipole tokens from left to right.
                    token_start_column = 0
                    do input_column = 1, len(multipole_line)
                        scanned_character = multipole_line(input_column:input_column)
                        if (scanned_character/=" " .and. scanned_character/="," .and. scanned_character/=";") then
                            if (token_start_column == 0) token_start_column = input_column
                        else
                            if (token_start_column /= 0) then
                                token_end_column = input_column - 1
                                multipole_type_character = multipole_line(token_start_column:token_start_column)
                                if (multipole_type_character == "E") then
                                    is_electric = .true.
                                    is_magnetic = .false.
                                else if (multipole_type_character == "M") then
                                    is_electric = .false.
                                    is_magnetic = .true.
                                else
                                    write (error_unit, *) "read_multipole_options: Transitions must be of type"
                                    write (error_unit, *) " E or type M; reenter ..."
                                    exit
                                end if
                                rank_digit_count = token_end_column - token_start_column
                                if (rank_digit_count /= 1) then
                                    write (error_unit, *) "read_multipole_options: Transition multipolarities"
                                    write (error_unit, *) " must be integers between 1 and 9;"
                                    write (error_unit, *) " reenter ..."
                                    exit
                                end if
                                multipole_rank_digit = multipole_line(token_end_column:token_end_column)
                                read (multipole_rank_digit, "(1I1)", iostat=rank_read_status) multipole_rank
                                if (rank_read_status /= 0) then
                                    write (error_unit, *) "read_multipole_options: Unable to decode multipolarity"
                                    write (error_unit, *) " "//multipole_rank_digit//"; reenter ..."
                                    exit
                                end if
                                requested_multipole_count = requested_multipole_count + 1
                                if (requested_multipole_count > multipole_code_capacity) then
                                    call resize_multipole_codes(requested_multipole_count, requested_multipole_count-1)
                                    multipole_code_capacity = requested_multipole_count
                                end if
                                if (is_electric) then
                                    requested_multipole_codes(requested_multipole_count) = multipole_rank*(-1)**multipole_rank
                                else if (is_magnetic) then
                                    requested_multipole_codes(requested_multipole_count) = multipole_rank*(-1)**(multipole_rank + 1)
                                end if
                                token_start_column = 0
                            end if
                        end if
                    end do
                    ! An invalid token stops the scan and retries the input.
                    if (input_column > len(multipole_line)) exit
                end do
                if (requested_multipole_count /= 0) exit
            end do
        end if !myid=0
        call mpi_bcast(requested_multipole_count,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
        ! Trim the multipole array to the number of accepted requests.
        if (multipole_code_capacity /= requested_multipole_count) then
            call resize_multipole_codes(requested_multipole_count, merge(requested_multipole_count, 0, mpi_rank == 0))
        end if
        call mpi_bcast(requested_multipole_codes(:requested_multipole_count), requested_multipole_count, mpi_integer, &
            0, mpi_comm_world, mpi_error_code)
        ! For M1 and E2, ask whether the two levels must have different J.
        if(mpi_rank == 0) then
            do multipole_index = 1, requested_multipole_count
                if (requested_multipole_codes(multipole_index) == 1) then
                    write (output_unit, *)                                         &
                        "M1 transitions only between levels with different J?"
                    restrict_m1_to_different_j = read_yes_no(abort_handler=terminal_abort)
                    if (restrict_m1_to_different_j) then
                        m1_different_j_only_flag = 1
                    else
                        m1_different_j_only_flag = 0
                    end if
                end if
                if (requested_multipole_codes(multipole_index) /= 2) cycle
                write (output_unit, *)                                            &
                    "E2 transitions only between levels with different J?"
                restrict_e2_to_different_j = read_yes_no(abort_handler=terminal_abort)
                if (restrict_e2_to_different_j) then
                    e2_different_j_only_flag = 1
                else
                    e2_different_j_only_flag = 0
                end if
            end do
        end if !myid=0
        call mpi_bcast(m1_different_j_only_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast(e2_different_j_only_flag,1,mpi_integer,0,mpi_comm_world, mpi_error_code)
        return
    end subroutine read_multipole_options
end module read_multipole_options_interface
