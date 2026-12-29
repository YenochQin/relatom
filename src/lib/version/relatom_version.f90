module relatom_version
    implicit none (type, external)
    private
    public :: write_version, release_version, revision

    ! Update this value for each release. The build supplies the Git revision.
    character(*), parameter :: release_version = "0.7.1"
    include "revision.inc"
contains
    subroutine write_version(unit)
        integer, intent(in) :: unit

        write (unit, "(4x,a)") "RelAtom "//release_version//" ("//revision//")"
    end subroutine write_version
end module relatom_version
