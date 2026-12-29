module read_multipole_options_interface
    use transition_multipoles, only: max_requests, read_requests, set_requests
    implicit none (type, external)
    private
    public :: read_multipole_options
contains
    subroutine read_multipole_options()
        integer :: codes(max_requests), restrictions(max_requests), n

        call read_requests(codes,restrictions,n)
        call set_requests(codes(:n),restrictions(:n))
    end subroutine read_multipole_options
end module read_multipole_options_interface
