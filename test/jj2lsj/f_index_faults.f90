! Test-only replacements in a private module directory. The production range
! builder sees the same record type and the same three table names.
module ls_jj_coefficients_low_j
    use ls_jj_subshell_terms, only: ls_jj_me
    implicit none (type, external)

    type(ls_jj_me), allocatable :: ls_jj_f_5(:)
end module ls_jj_coefficients_low_j

module ls_jj_coefficients_f6
    use ls_jj_subshell_terms, only: ls_jj_me
    implicit none (type, external)

    type(ls_jj_me), parameter :: ls_jj_f_6(*) = [ls_jj_me(1,2,3,4,5,1,2,3,4,5,1,1,2)]
end module ls_jj_coefficients_f6

module ls_jj_coefficients_f7
    use ls_jj_coefficients_f6, only: ls_jj_f_7 => ls_jj_f_6
    implicit none (type, external)
end module ls_jj_coefficients_f7
