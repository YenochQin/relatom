module angular_window_prefix
    use angular_prefix_reader, only: prefix_input,import_prefix
    use angular_window_writer, only: window_builder
    use angular_output, only: angular_writer,angular_parent
    use angular_columns, only: sparse_columns
    implicit none (type, external)
    private
    public :: import_window_prefix
contains
    subroutine import_window_prefix(tiles,output,parent,structure)
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        type(prefix_input) :: input
        call import_prefix(input,tiles,output,parent,structure)
    end subroutine
end module angular_window_prefix
