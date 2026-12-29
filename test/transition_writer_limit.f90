! Test-only link wrapper. Do not impose RLIMIT_FSIZE on MPI's own shared files.
function transition_writer_limit() bind(c,name="__wrap_stream_size_limit") result(bytes)
    use iso_c_binding, only: c_int64_t
    use mpi_state, only: mpi_rank
    implicit none (type, external)
    integer(c_int64_t) :: bytes
    bytes = merge(131072_c_int64_t,huge(bytes),mpi_rank == 1)
end function transition_writer_limit
