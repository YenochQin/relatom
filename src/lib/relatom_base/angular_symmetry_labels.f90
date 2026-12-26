module angular_symmetry_labels
    implicit none (type, external)

    ! Module state
    character(len=4) :: left_justified_j_labels(32), right_justified_j_labels(32)
    character(len=4) :: parity_labels(2)

    ! Initial values
    ! Labels indexed by 2J + 1, in left- and right-justified forms.
    data left_justified_j_labels/"0   ", "1/2 ", "1   ", "3/2 ", "2   ", "5/2 ", "3   ", "7/2 ",&
        "4   ", "9/2 ", "5   ", "11/2", "6   ", "13/2", "7   ", "15/2",&
        "8   ", "17/2", "9   ", "19/2", "10  ", "21/2", "11  ", "23/2",&
        "12  ", "25/2", "13  ", "27/2", "14  ", "29/2", "15  ", "31/2"/
    data right_justified_j_labels/"   0", " 1/2", "   1", " 3/2", "   2", " 5/2", "   3", " 7/2",&
        "   4", " 9/2", "   5", "11/2", "   6", "13/2", "   7", "15/2",&
        "   8", "17/2", "   9", "19/2", "  10", "21/2", "  11", "23/2",&
        "  12", "25/2", "  13", "27/2", "  14", "29/2", "  15", "31/2"/
    ! Negative and positive parity labels, in that order.
    data parity_labels/ " -  ", " +  "/

contains

    ! The fourth character occupies one former separator column. Preserve
    ! the existing three-column alignment for levels below 1000.
    pure function format_level_label(level) result(label)
        integer, intent(in) :: level
        character(4) :: label

        if (level < 1000) then
            write(label,"(i3)") level
        else
            write(label,"(i4)") level
        end if
    end function

    ! GRASP output uses at least four columns for J. Larger labels grow to fit.
    pure function format_j_label(two_j_plus_one) result(label)
        integer, intent(in) :: two_j_plus_one
        character(:), allocatable :: label
        character(len=16) :: formatted_number
        integer :: two_j

        if (two_j_plus_one >= 1 .and. two_j_plus_one <= size(right_justified_j_labels)) then
            label = right_justified_j_labels(two_j_plus_one)
            return
        end if
        two_j = two_j_plus_one - 1
        if (mod(two_j,2) == 0) then
            write(formatted_number,"(I0)") two_j/2
        else
            write(formatted_number,"(I0,A)") two_j,"/2"
        end if
        label = repeat(" ",max(0,4-len_trim(formatted_number)))//trim(formatted_number)
    end function format_j_label
end module angular_symmetry_labels
