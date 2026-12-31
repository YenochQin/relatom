module angular_output
    use angular_file_output, only: angular_writer => file_writer, angular_parent, generation_busy
    implicit none (type, external)
    private
    public :: angular_writer, angular_parent, generation_busy
end module angular_output
