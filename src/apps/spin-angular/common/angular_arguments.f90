! Resolve TOML inputs shared by the serial and rank-local drivers.
module angular_arguments
    use application_config, only: cfg_text
    use calculation_state_files, only: named_angular_output
    use csf_descriptor_reader, only: descriptor_source
    implicit none (type, external)
    private
    public :: resolve_files, reject_output_filename

    type, public :: angular_input_options
        character(:), allocatable :: input_filename, header_filename
        type(descriptor_source) :: descriptors
    end type

contains
    subroutine reject_output_filename(filename)
        character(*), intent(in) :: filename
        integer :: separator
        separator = scan(filename,"/\",back=.true.)
        if (named_angular_output(filename(separator+1:))) &
            error stop "Input filename uses a reserved spin-angular output name"
    end subroutine

    subroutine resolve_files(options)
        type(angular_input_options), intent(inout) :: options
        options%input_filename = cfg_text("csf_descriptors")
        options%header_filename = cfg_text("header")
        call reject_output_filename(options%header_filename)
        call reject_output_filename(options%input_filename)
    end subroutine
end module angular_arguments
