module binary_stream_writer
    use binary_stream_output, only: stream_writer, stream_error, require_stream
    use binary_stream_channel, only: stream_write_metrics
    implicit none (type, external)
    private
    public :: stream_writer, stream_error, require_stream, stream_write_metrics
end module binary_stream_writer
