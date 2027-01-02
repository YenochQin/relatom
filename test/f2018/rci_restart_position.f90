! One synthetic shard with the rank, stride, row counts and two large
! record lengths of Ge AS5. No MPI job or atomic input files are required.
program rci_restart_position
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64, iostat_end
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use sparse_hamiltonian_storage, only: stored_matrix_element_count
    use rci_restart_records, only: scan_rci_matrix_block, write_matrix_header, write_matrix_row, &
        read_matrix_header, read_matrix_row
    use rci_matrix_file_position, only: mark_rci_block
    implicit none (type, external)

    integer, parameter :: rank=4, ranks=48, fourth=791144, fifth=810146
    integer, parameter :: prefix_rows=6097, rows4=16483, rows5=16878
    integer :: unit, row, attempt, status, recovered
    real(real64) :: shift
    integer(int64) :: previous_size, new_size

    call check_header_layout()
    call check_record_layout()
    call check_large_position()
    open(newunit=unit, status="scratch", access="stream", form="unformatted")
    call write_matrix_header(unit,fourth,fourth,rank,ranks)
    do row = rank+1, prefix_rows*ranks, ranks
        call write_row(4,row)
    end do
    rewind(unit)
    stored_matrix_element_count = 0
    hamiltonian_energy_shift = 0
    shift = 0
    call scan_rci_matrix_block(unit,4,fourth,fourth,rank,ranks,status,recovered,shift)
    if (status /= 0 .or. recovered /= prefix_rows) error stop "wrong partial row count"
    do row = rank+1+recovered*ranks, fourth, ranks
        call write_row(4,row)
    end do
    call check_block(4,fourth,rows4)
    inquire(unit=unit,size=previous_size)
    call scan_rci_matrix_block(unit,5,fifth,fifth,rank,ranks,status,recovered,shift)
    if (status /= iostat_end .or. recovered /= 0) error stop "missing new block boundary"
    call write_matrix_header(unit,fifth,fifth,rank,ranks)
    do row = rank+1, fifth, ranks
        call write_row(5,row)
    end do
    call check_block(5,fifth,rows5)
    inquire(unit=unit,size=new_size)
    if (new_size <= previous_size) error stop "appending block 5 did not extend the file"

    ! On a second run the next header is already present. Verify both blocks
    ! and that a reread leaves the file ready for the following scan.
    rewind(unit)
    do attempt = 1,2
        call check_scan(4,fourth,rows4)
        call check_block(4,fourth,rows4)
        call check_scan(5,fifth,rows5)
        call check_block(5,fifth,rows5)
        rewind(unit)
    end do
    close(unit)
    print *, "PASS partial restart, long records and block append"
contains
    ! Exercise the production stream header with synthetic grid and orbital data.
    subroutine check_header_layout()
        use rci_restart_records, only: open_rci_restart_file, write_rci_restart_header, read_rci_restart_header, &
            seal_restart, publish_restart
        use radial_grid_factors, only: invalidate_radial_grid, publish_radial_grid, grid_ready, potential_ready, grid_generation
        use hartree_yz_functions, only: rank_cached, evaluate_hartree_yz_functions
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use atomic_calculation_state, only: working_tolerance
        use breit_bessel_cache_keys, only: breit_bessel_kernel_keys
        use build_breit_bessel_kernels_interface, only: build_breit_bessel_kernels
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use relativistic_parameters, only: relativity, initialize_relativity
        use atomic_calculation_state, only: electron_count, nuclear_charge, nuclear_mass_in_electron_masses
        use orbital_csf_basis, only: orbital_count, csf_count, orbital_energy_parameters, orbital_origin_exponents
        use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use radial_wavefunctions, only: orbitals => current_radial_orbitals, allocate_radial_orbital_set
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use hamiltonian_correction_flags, only: include_normal_mass_shift, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        character(*), parameter :: path = "rci-header.test"
        integer(int64), parameter :: generation(2) = [7_int64,9_int64]
        integer(int64) :: restored(2), old_grid
        integer :: file, io, model, count, header_status
        character(8) :: signature
        integer(int64) :: payload_size
        real(real64) :: saved_shift, frequency
        integer(int32) :: flags(5), cutoff
        logical :: enabled(5)

        loaded_csf_basis_id = repeat("a",64)
        electron_count = 2
        csf_count = 1
        orbital_count = 1
        symmetry_block_count = 1
        allocate(csf_counts_by_block(1),csf_cutoff_by_block(1))
        csf_counts_by_block = 1
        csf_cutoff_by_block = 1
        self_energy_max_principal_n = -1
        nuclear_charge = 2
        nuclear_mass_in_electron_masses = 0
        nuclear_model_parameters = [1.0_real64,0.5_real64]
        radial_point_count = 15
        negative_radius_times_potential = 2
        first_grid_index_beyond_fermi_c = 1
        call initialize_relativity(137.0_real64)
        transverse_photon_frequency_scale = 1
        radial_grid_scale = 1
        transformed_grid_step = 0.125_real64
        asymptotic_grid_step = 0
        radial_grid = 1
        radial_grid_derivative = 2
        radial_derivative_over_radius = 3
        orbital_energy_parameters(1) = 1
        orbital_origin_exponents(1) = 2
        call allocate_radial_orbital_set(orbitals,1,io)
        if (io /= 0) error stop "fixture allocation"
        orbitals%last_grid_index = 5
        orbitals%large_components(5,1) = 7
        orbitals%small_components(5,1) = -2
        do model = 0,2,2
            nuclear_model_parameter_count = model
            ! Both values of every flag, including compilers whose native true is -1.
            enabled = [model == 0, model /= 0, model == 0, model /= 0, model == 0]
            use_first_order_csf_perturbation = enabled(1)
            include_transverse_interaction = enabled(2)
            include_vacuum_polarization = enabled(3)
            include_normal_mass_shift = enabled(4)
            include_specific_mass_shift = enabled(5)
            open(newunit=file,file=path,status="new",form="unformatted")
            write(file) repeat("x",4096)
            close(file)
            call open_rci_restart_file(file,path,.false.,mpi=model /= 0)
            if (model == 0) then
                call write_rci_restart_header(file)
            else
                call write_rci_restart_header(file,run_id=generation)
            end if
            saved_shift = 0
            call scan_rci_matrix_block(file,1,1,1,0,1,header_status,count,saved_shift)
            if (header_status /= iostat_end .or. count /= 0) error stop "stale rows after cold header"
            call write_matrix_header(file,1,1,0,1)
            call write_matrix_row(file,1,1,1,0.0_real64,[2.0_real64],[1])
            call seal_restart(file)
            call publish_restart()
            open(newunit=file,file=path,status="old",access="stream",form="unformatted")
            read(file) signature
            if (signature /= merge("RCI-MPI3","RCI-SER3",model /= 0)) error stop "unexpected stream signature"
            ! Signature, identity, nuclear data, options, padded grid, one orbital, block header and row.
            inquire(unit=file,size=payload_size)
            if (payload_size /= 8+100+48+16+(4+8*model)+(8+8*15)+40+24*26+28+16*5+16+24) &
                error stop "unexpected bytes in restart stream"
            ! Skip the identity, nuclear data and light speed. Inspect the five wire
            ! integers without using the production decoder, then clear the state.
            read(file,pos=1+156+16+4+8*model+8+8*15+8) flags(1),cutoff,flags(2),frequency,flags(3:5)
            if (any(flags /= merge(1_int32,0_int32,enabled)) .or. cutoff /= 1 .or. nint(frequency) /= 1) &
                error stop "restart flag encoding"
            close(file)
            use_first_order_csf_perturbation = .not.enabled(1)
            include_transverse_interaction = .not.enabled(2)
            include_vacuum_polarization = .not.enabled(3)
            include_normal_mass_shift = .not.enabled(4)
            include_specific_mass_shift = .not.enabled(5)
            call open_rci_restart_file(file,path,.true.,mpi=model /= 0)
            call initialize_relativity(100.0_real64)
            call invalidate_radial_grid()
            radial_grid(2:radial_point_count) = 3
            negative_radius_times_potential(:radial_point_count) = 99
            call publish_radial_grid()
            old_grid = grid_generation
            working_tolerance = transformed_grid_step**6
            call initialize_radial_stencil_weights()
            orbitals%large_components(:4,1) = 0
            orbitals%small_components(:4,1) = 0
            call evaluate_hartree_yz_functions(0,1,1)
            call evaluate_hartree_yz_functions(1,1,1)
            call build_breit_bessel_kernels(1,1,1,1,1)
            if (.not.all(rank_cached(0:1)) .or. all(breit_bessel_kernel_keys == 0)) error stop "restart warmup"
            if (model == 0) then
                call read_rci_restart_header(file)
            else
                call read_rci_restart_header(file,run_id=restored)
                if (any(restored /= generation)) error stop "shard generation"
            end if
            if (any(rank_cached) .or. any(breit_bessel_kernel_keys /= 0)) error stop "stale restart workspace"
            if (.not.grid_ready .or. .not.potential_ready .or. grid_generation == old_grid) error stop "restart publication"
            if (any(negative_radius_times_potential(:radial_point_count) /= 2)) error stop "saved potential overwritten"
            if (any(radial_grid(2:radial_point_count) /= 1)) error stop "saved grid overwritten"
            if (transfer(relativity%speed_of_light_au,0_int64) /= transfer(137.0_real64,0_int64) .or. &
                transfer(relativity%inverse_speed_of_light_au(),0_int64) /= transfer(1.0_real64/137,0_int64)) &
                error stop "restart light speed"
            if (any([use_first_order_csf_perturbation,include_transverse_interaction,include_vacuum_polarization, &
                include_normal_mass_shift,include_specific_mass_shift] .neqv. enabled)) error stop "restart flag round trip"
            if (nuclear_model_parameter_count /= model .or. orbitals%last_grid_index(1) /= 5 .or. &
                nint(orbitals%small_components(5,1)) /= -2) error stop "header round trip"
            stored_matrix_element_count = 0
            hamiltonian_energy_shift = 0
            call scan_rci_matrix_block(file,1,1,1,0,1,header_status,count,saved_shift)
            if (header_status /= 0 .or. count /= 1) error stop "stream header boundary"
            call seal_restart(file)
            open(newunit=file,file=path,status="old")
            close(file,status="delete")
        end do
        deallocate(csf_counts_by_block,csf_cutoff_by_block,orbitals)
    end subroutine

    ! Cross-check the application against plain stream transfers, including signed zeros.
    subroutine check_record_layout()
        integer :: file, count, indices(3), header(4)
        real(real64) :: values(3), saved_shift
        real(real64), parameter :: expected(*) = [-0.0_real64,1.25_real64,-3.5_real64]
        integer, parameter :: partners(*) = [1,2,4]

        character(*), parameter :: path = "rci-stream.test"

        open(newunit=file,file=path,status="new",access="stream",form="unformatted")
        call write_matrix_header(file,4,3,0,1)
        call write_matrix_row(file,1,4,3,0.25_real64,expected,partners)
        close(file)
        open(newunit=file,file=path,status="old",access="stream",form="unformatted")
        read(file) header
        if (any(header /= [4,3,0,1])) error stop "changed restart header layout"
        read(file) count,saved_shift,values,indices
        call check_payload(count,saved_shift,values,indices)
        write(file) 4,3,0,1
        write(file) 3,0.25_real64,expected,partners
        close(file)
        open(newunit=file,file=path,status="old",access="stream",form="unformatted")
        call mark_rci_block(file)
        call read_matrix_header(file,4,0,1,cutoff=3)
        call read_matrix_row(file,4,count,values,indices,row_shift=saved_shift)
        call mark_rci_block(file)
        rewind(file)
        call read_matrix_header(file,4,0,1,cutoff=3)
        call read_matrix_row(file,4,count,values,indices,row_shift=saved_shift)
        call check_payload(count,saved_shift,values,indices)
        close(file,status="delete")
    end subroutine

    subroutine check_payload(count,saved_shift,values,indices)
        integer, intent(in) :: count,indices(3)
        real(real64), intent(in) :: saved_shift,values(3)
        real(real64), parameter :: expected(*) = [-0.0_real64,1.25_real64,-3.5_real64]
        if (count /= 3 .or. any(indices /= [1,2,4])) error stop "changed restart row layout"
        if (transfer(saved_shift,0_int64) /= transfer(0.25_real64,0_int64)) error stop "changed shift"
        if (any(transfer(values,[0_int64]) /= transfer(expected,[0_int64]))) error stop "changed values"
    end subroutine

    subroutine check_large_position()
        integer(int64), parameter :: start = 2_int64**31+17
        integer(int64) :: finish
        integer :: file

        open(newunit=file,status="scratch",access="stream",form="unformatted")
        write(file,pos=start-1) "x"
        call write_matrix_header(file,1,1,1,2)
        rewind(file)
        call read_matrix_header(file,1,1,2,cutoff=1)
        inquire(unit=file,pos=finish)
        if (finish /= start+16) error stop "large-offset empty shard"
        close(file)
    end subroutine

    subroutine write_row(block,index)
        integer, intent(in) :: block,index
        integer :: entries, j
        entries = 1
        if (block == 4 .and. index == 740645) entries = 13108
        if (block == 4 .and. index == 740693) entries = 10922
        call write_matrix_row(unit,block,index,entries,0.0_real64, &
            [(real(j,real64),j=1,entries)],[(j,j=index-entries+1,index)])
    end subroutine

    subroutine check_scan(block,order,expected_rows)
        integer, intent(in) :: block,order,expected_rows
        integer :: local_status, rows
        integer(int64) :: expected_entries
        expected_entries = expected_rows
        if (block == 4) expected_entries = expected_entries+13107+10921
        stored_matrix_element_count = 0
        hamiltonian_energy_shift = 0
        call scan_rci_matrix_block(unit,block,order,order,rank,ranks,local_status,rows,shift)
        if (local_status /= 0 .or. rows /= expected_rows .or. stored_matrix_element_count /= expected_entries) then
            write(*,*) "block, rows, expected, entries, expected", block, rows, expected_rows, &
                stored_matrix_element_count, expected_entries
            error stop "wrong block or entry count"
        end if
        if (abs(hamiltonian_energy_shift-real(expected_entries,real64)) > epsilon(shift)) error stop "wrong diagonal sum"
    end subroutine

    subroutine check_block(block,order,expected_rows)
        integer, intent(in) :: block,order,expected_rows
        integer :: index, entries, seen
        integer, allocatable :: partners(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: expected_end, actual_end

        inquire(unit=unit,pos=expected_end)
        rewind(unit)
        call read_matrix_header(unit,order,rank,ranks,cutoff=order,block=block)
        allocate(partners(order),values(order))
        seen = 0
        do index = rank+1,order,ranks
            call read_matrix_row(unit,index,entries,values,partners)
            seen = seen+1
        end do
        inquire(unit=unit,pos=actual_end)
        if (seen /= expected_rows .or. actual_end /= expected_end) error stop "absolute block read ended at wrong position"
    end subroutine
end program
