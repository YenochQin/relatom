! Exercise the actual MPI summary and selection statistic without a matrix or solver.
program ci_counts_mpi
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_rank, mpi_comm_size, mpi_rank, mpi_process_count
    use iso_fortran_env, only: int64, real64
    use ci_assembly_counts, only: local_counts, t_terms, v_terms, first_breit
    use assemble_ci_matrix_from_restart_interface, only: assemble_ci_matrix_from_restart
    use sparse_hamiltonian_storage, only: block_stored_element_count, block_assembly_csf_count, block_matrix_element_cutoff
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use hamiltonian_correction_flags, only: include_transverse_interaction, include_specific_mass_shift, &
        include_vacuum_polarization,include_normal_mass_shift
    use calculation_file_units, only: summary_output_unit
    implicit none (type,external)
    integer :: status
    integer(int64) :: largest
    real(real64) :: shift
    character(256) :: line
    logical :: global,maximum,wide,radial

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    if (mpi_process_count/=2) error stop "requires two ranks"
    if (mpi_rank==0) open(newunit=summary_output_unit,status="scratch",form="formatted")
    block_stored_element_count = 2000000000_int64+mpi_rank*1000000000_int64
    block_assembly_csf_count = 200000
    block_matrix_element_cutoff = 1.0e-12_real64
    hamiltonian_energy_shift = 0
    shift = 0
    include_transverse_interaction = .true.
    include_specific_mass_shift = .false.
    include_normal_mass_shift = .false.
    include_vacuum_polarization = .false.
    local_counts = 0
    local_counts(t_terms) = 3000000000_int64
    local_counts(v_terms) = 500000000000_int64
    local_counts(first_breit:) = 2000000000_int64
    call assemble_ci_matrix_from_restart(1,largest,shift)
    if (largest/=3000000000_int64) error stop "wrong storage branch input"
    if (mpi_rank==0) then
        rewind(summary_output_unit)
        global=.false.
        maximum=.false.
        wide=.false.
        radial=.false.
        do
            read(summary_output_unit,'(a)',iostat=status) line
            if (status<0) exit
            if (status/=0 .or. index(line,"***")/=0) error stop "invalid summary"
            if (index(line,"Global stored lower-triangle element count: 5000000000")>0) global=.true.
            if (index(line,"per rank: 3000000000")>0) maximum=.true.
            if (index(line,"cutoff: 1000000000000")>0) wide=.true.
            if (index(line,"4000000000 4000000000")>0) radial=.true.
        end do
        if (.not.(global.and.maximum.and.wide.and.radial)) error stop "missing summary count"
        close(summary_output_unit)
    end if
    call mpi_finalize(status)
end program
