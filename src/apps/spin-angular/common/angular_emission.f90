! Canonical labels and storage shared by both producers.
module angular_emission
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: orbital_index_radix
    use input_error_handling, only: fail_file_io
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use mcp_generation_options, only: max_coulomb_multipole_rank
    implicit none (type, external)
    private
    public :: emit_term
contains
    subroutine emit_term(tiles,structure,column,row,position,counts,channel,a,b,c,d,value)
        type(window_builder), intent(inout) :: tiles
        type(sparse_columns), intent(in) :: structure
        integer, intent(in) :: column,row,position,channel,a,b,c,d
        integer(int64), intent(inout) :: counts(31:)
        real(real64), intent(in) :: value
        integer(int64), parameter :: radix = orbital_index_radix
        integer(int64) :: first,second,label

        if (channel == 31) then
            label = min(a,b)*radix+max(a,b)
        else
            if (channel < 32 .or. channel-32 > max_coulomb_multipole_rank) &
                call fail_file_io("Window generation",0,"Multipole channel out of range",tiles%block)
            first = min(a,c)*radix+max(a,c)
            second = min(b,d)*radix+max(b,d)
            label = min(first,second)*radix**2+max(first,second)
        end if
        if (label <= 0 .or. label > huge(0)) &
            call fail_file_io("Window generation",0,"Orbital label exceeds integer range",tiles%block)
        call tiles%append(structure,column,row,position,channel,int(label),value)
        counts(channel) = counts(channel)+1
    end subroutine
end module angular_emission
