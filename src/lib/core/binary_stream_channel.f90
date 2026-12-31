module binary_stream_channel
    use binary_stream_io, only: stream_channel => stream_state, write_chunk => write_octets, flush_channel => flush_unit
    implicit none (type, external)
    private
    public :: stream_channel, write_chunk, flush_channel
end module binary_stream_channel
