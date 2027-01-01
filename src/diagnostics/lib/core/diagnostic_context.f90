! Shared by serial and MPI diagnostics, including node traces and the memory ledger.
module diagnostic_context
    implicit none (type, external)
    private
    integer, public :: trace_rank = 0
end module diagnostic_context
