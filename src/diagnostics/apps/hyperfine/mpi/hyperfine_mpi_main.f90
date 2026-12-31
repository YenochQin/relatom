program hyperfine_mpi_main
    use hyperfine_mpi_run
    use iso_fortran_env, only: real64
    use mpi_state, only: mpi_wtime
    use mpi_utilities, only: reduce_mpi_real_max_to_root
    use debug_output_settings, only: trace_rank
    implicit none (type, external)
    type(calculation) :: job
    real(real64) :: elapsed(4),started

    call start(job)
    trace_rank = mpi_rank
    call prepare(job)
    started = mpi_wtime()
    call load_basis(job)
    elapsed(1) = mpi_wtime()-started
    started = mpi_wtime()
    call read_options(job)
    elapsed(2) = mpi_wtime()-started
    started = mpi_wtime()
    call load_mixing(job)
    elapsed(3) = mpi_wtime()-started
    call summarize()
    started = mpi_wtime()
    call evaluate(job)
    elapsed(4) = mpi_wtime()-started
    call reduce_mpi_real_max_to_root(elapsed, size(elapsed))
    if (mpi_rank==0) then
        write(*,"(a,f10.3,a)") "HYPERFINE_MPI setcsla wall time (max rank): ",elapsed(1)," s"
        write(*,"(a,f10.3,a)") "HYPERFINE_MPI gethfd  wall time (max rank): ",elapsed(2)," s"
        write(*,"(a,f10.3,a)") "HYPERFINE_MPI getmix  wall time (max rank): ",elapsed(3)," s"
        write(*,"(a,f10.3,a)") "HYPERFINE_MPI hfsgg   wall time (max rank): ",elapsed(4)," s"
    end if
    call publish(job)
    call finish(job)
end program hyperfine_mpi_main
