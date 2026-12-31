module config_options
    use config_file, only: select_config, read_toml, usage
    implicit none (type, external)
    private
    public :: read_config_packet
contains
    subroutine read_config_packet(app,parallel,bytes,status,check)
        character(*), intent(in) :: app
        logical, intent(in) :: parallel
        character(:), allocatable, intent(out) :: bytes
        integer, intent(out) :: status
        logical, intent(out) :: check
        logical :: help
        integer :: next
        character(:), allocatable :: path

        call select_config(path,check,help,next,status)
        if (next<=command_argument_count()) status = 2
        if (help.or.status/=0) then
            call usage(app,parallel,status)
            return
        end if
        call read_toml(path,app,parallel,bytes,status)
    end subroutine
end module config_options
