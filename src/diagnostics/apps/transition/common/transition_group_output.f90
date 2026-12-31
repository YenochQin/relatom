module transition_group_output
    use iso_fortran_env, only: real64
    use binary_stream_writer, only: stream_writer
    use transition_group_records, only: write_group => append_group
    use debug_output_settings, only: angular_debug_unit, angular_debug_flags, ensure_debug_output
    use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
    implicit none (type, external)
    private
    public :: append_group
contains
    subroutine append_group(output,a,b,bra,ket,weights)
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: a,b,bra(:),ket(:)
        real(real64), intent(in) :: weights(:)
        integer :: position

        call write_group(output,a,b,bra,ket,weights)
        if (output%error%code/=0.or..not.angular_debug_flags(2)) return
        call ensure_debug_output()
        write(angular_debug_unit,'(2(2x,i2,a2))') orbital_principal_n(a),orbital_symmetry_labels(a), &
            orbital_principal_n(b),orbital_symmetry_labels(b)
        do position=1,size(weights)
            write(angular_debug_unit,'(14x,1i6,2x,1i6,2x,1es23.15e3)') bra(position),ket(position),weights(position)
        end do
    end subroutine
end module transition_group_output
