module transition_group_records
    use iso_fortran_env, only: real64
    use binary_stream_writer, only: stream_writer
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: append_group
contains
    subroutine append_group(output,a,b,bra,ket,weights)
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: a,b,bra(:),ket(:)
        real(real64), intent(in) :: weights(:)
        integer :: position

        call output%append([a*orbital_index_radix+b,size(weights)])
        do position=1,size(weights)
            call output%append(bra(position))
            call output%append(ket(position))
            call output%append(weights(position))
        end do
    end subroutine
end module transition_group_records
