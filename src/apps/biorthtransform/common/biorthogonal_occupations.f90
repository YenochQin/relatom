module biorthogonal_occupations
    use occupation_factors, only: occupation_table, selected_csf, prepare_occupations, apply_occupation_factor
    implicit none (type, external)
    private
    public :: occupation_table, selected_csf, prepare_occupations, apply_occupation_factor
end module biorthogonal_occupations
