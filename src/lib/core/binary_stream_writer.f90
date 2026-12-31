module binary_stream_writer
    use binary_stream_output, only: stream_writer, stream_error, require_stream
    implicit none (type, external)
    private
    public :: stream_writer, stream_error, require_stream
end module binary_stream_writer
