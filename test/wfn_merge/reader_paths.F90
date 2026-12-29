! Exercise the file entry points used by MCDHF, CI and hyperfine without a solver.
program reader_paths
    use iso_fortran_env, only: real64,int64
    use atomic_calculation_state, only: nuclear_charge
    use calculation_input_defaults, only: nondefault_options_flag
    use calculation_state_files, only: state_files,files_for_state
    use debug_output_settings, only: rmcdhf_debug_flags,general_debug_flags
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count,nuclear_model_parameters
    use orbital_csf_basis, only: orbital_count,orbital_kappa,orbital_principal_n
    use physical_constants, only: initialize_physical_constants
    use property_radial_grid, only: initialize_property_radial_grid
    use radial_header_table, only: radial_header,read_radial_header
    use radial_wavefunction_format, only: write_radial_orbitals
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use hyperfine_radial_integral_interface, only: hyperfine_radial_integral
#ifdef PROBE_MPI
    use mpi_state, only: mpi_init,mpi_comm_rank,mpi_comm_size,mpi_comm_world,mpi_rank,mpi_process_count,mpi_finalize
    use mpi_radial_wavefunction_file, only: load => read_mpi_radial_wavefunction_file
#else
    use radial_wavefunction_input, only: load => read_radial_wavefunction_file
#endif
    implicit none (type, external)
    character(32) :: prefix
#ifdef PROBE_MPI
    integer :: status
    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    write(prefix,'("mpi",i0,"-",i0)') mpi_process_count,mpi_rank
#else
    prefix = "serial"
#endif
    general_debug_flags = .false.
    rmcdhf_debug_flags = .false.
    nondefault_options_flag = 0
    call initialize_physical_constants()
    nuclear_charge = 48.0_real64
    nuclear_model_parameter_count = 2
    nuclear_model_parameters = [1.0e-4_real64,1.0e-5_real64]
    call exercise("base")
    call exercise("joint")
#ifdef PROBE_MPI
    call mpi_finalize(status)
#endif
contains
    subroutine exercise(state)
        character(*), intent(in) :: state
        type(state_files) :: files
        type(radial_header) :: header
        character(:), allocatable :: problem

        files = files_for_state(state)
        call read_radial_header(files%header,header,problem)
        if (allocated(problem)) error stop problem
        orbital_count = header%count
        orbital_kappa(:orbital_count) = header%kappa
        orbital_principal_n(:orbital_count) = header%n
        call initialize_property_radial_grid()
        call load(files%initial_orbitals)
        call record(state,"initial")
        call load(files%orbitals)
        call record(state,"ci")
        call read_hyperfine_options(state)
        call record(state,"hfs")
    end subroutine

    subroutine record(state,role)
        character(*), intent(in) :: state,role
        character(:), allocatable :: stem
        integer :: i,j,unit
        real(real64) :: m1

        stem = trim(prefix)//"-"//state//"-"//role
        call write_radial_orbitals(stem//".wfn",exclusive_target=.true.)
        open(newunit=unit,file=stem//".m1",status="new",action="write")
        do i = 1,orbital_count
            do j = 1,i
                if (orbital_kappa(i) /= orbital_kappa(j)) cycle
                m1 = hyperfine_radial_integral(i,j,-2)
                write(unit,'(i0,1x,i0,1x,z16.16)') i,j,transfer(m1,0_int64)
            end do
        end do
        close(unit)
    end subroutine
end program reader_paths
