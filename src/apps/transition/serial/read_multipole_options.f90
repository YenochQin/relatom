! Parse the requested electric and magnetic multipoles and the level selection restrictions.
module read_multipole_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_multipole_options
contains

    ! A code's magnitude is the multipole rank. Its sign is (-1)**L for electric and (-1)**(L+1) for magnetic.
    subroutine read_multipole_options
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use transition_off_diagonal_flags, only: m1_different_j_only_flag, e2_different_j_only_flag
        use transition_matrix_workspace, only: resize_multipole_codes, &
            requested_multipole_count, requested_multipole_codes
        use yes_no_input, only: read_yes_no
        use, intrinsic :: iso_fortran_env, only: real32
        implicit none (type, external)

        ! Local declarations
        integer :: storage_status
        integer :: multipole_index
        integer :: multipole_code_capacity, token_start, character_index, token_end, rank_text_length, io_status, multipole_rank
        logical :: is_electric, is_magnetic, yes
        character :: multipole_input_record*256, token_character
        ! Reserve space for the first requested multipole code.
        multipole_code_capacity = 1
        if (allocated(requested_multipole_codes)) deallocate(requested_multipole_codes)
        allocate(requested_multipole_codes(multipole_code_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "read_multipole_options: cannot allocate requested_multipole_codes"

        do
            write (output_unit, *) "Enter the list of transition specifications"
            write (output_unit, *) " e.g.,  E1,M2  or  E1 M2  or  E1;M2 :"
            do
                call flush_answer_prompt()
                read (*, "(A)") multipole_input_record
                write (output_unit, "(a)") ""
                requested_multipole_count = 0
                ! Scan space-, comma- or semicolon-delimited tokens with an E or M prefix and a one-digit rank.
                token_start = 0
                do character_index = 1, len(multipole_input_record)
                    token_character = multipole_input_record(character_index:character_index)
                    if (token_character/=" " .and. token_character/="," .and. token_character/=";") then
                        if (token_start == 0) token_start = character_index
                    else
                        if (token_start /= 0) then
                            token_end = character_index - 1
                            token_character = multipole_input_record(token_start:token_start)
                            if (token_character == "E") then
                                is_electric = .true.
                                is_magnetic = .false.
                            else if (token_character == "M") then
                                is_electric = .false.
                                is_magnetic = .true.
                            else
                                write (error_unit, *) "read_multipole_options: Transitions must be of type"
                                write (error_unit, *) " E or type M; reenter ..."
                                exit
                            end if
                            rank_text_length = token_end - token_start
                            if (rank_text_length /= 1) then
                                write (error_unit, *) "read_multipole_options: Transition multipolarities"
                                write (error_unit, *) " must be integers between 1 and 9;"
                                write (error_unit, *) " reenter ..."
                                exit
                            end if
                            token_character = multipole_input_record(token_end:token_end)
                            read (token_character, "(1I1)", iostat=io_status) multipole_rank
                            if (io_status /= 0) then
                                write (error_unit, *) "read_multipole_options: Unable to decode multipolarity"
                                write (error_unit, *) " "//token_character//"; reenter ..."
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
                            token_start = 0
                        end if
                    end if
                end do
                ! Retry the record if parsing stopped before reaching its end.
                if (character_index > len(multipole_input_record)) exit
            end do
            if (requested_multipole_count /= 0) exit
        end do
        if (multipole_code_capacity /= requested_multipole_count) then
            call resize_multipole_codes(requested_multipole_count, requested_multipole_count)
        end if
        ! The optional unequal-J selections apply to the M1 and E2 codes only.
        do multipole_index = 1, requested_multipole_count
            if (requested_multipole_codes(multipole_index) == 1) then
                yes = read_yes_no("M1 transitions only between levels with different J? (y/n)")
                if (yes) then
                    m1_different_j_only_flag = 1
                else
                    m1_different_j_only_flag = 0
                end if
            end if
            if (requested_multipole_codes(multipole_index) /= 2) cycle
            yes = read_yes_no("E2 transitions only between levels with different J? (y/n)")
            if (yes) then
                e2_different_j_only_flag = 1
            else
                e2_different_j_only_flag = 0
            end if
        end do
        return
    end subroutine read_multipole_options
end module read_multipole_options_interface
