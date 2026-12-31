module calculate_subshell_overlap_interface
    use subshell_overlap_integrals, only: calculate_subshell_overlap => integrate_overlap
    implicit none (type, external)
    private
    public :: calculate_subshell_overlap
end module calculate_subshell_overlap_interface
