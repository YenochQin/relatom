module mpi_calculation_state
    use application_config, only: cfg_source, cfg_text
    use mpi_application_config, only: load_mpi_config
    use calculation_input_defaults, only: nondefault_options_flag
    implicit none (type,external)
    private
    public :: load_property_state
contains
    subroutine load_property_state(app,name,mixing_file_kind)
        character(*), intent(in) :: app
        character(*), intent(out) :: name
        integer, intent(out) :: mixing_file_kind

        call load_mpi_config(app)
        nondefault_options_flag = 0
        name = cfg_text("conf")
        mixing_file_kind = merge(0,1,cfg_source())
    end subroutine
end module mpi_calculation_state
