! A checkpoint is the complete EOL state after a mixing pass, before
! any subsequent orbital update. Only the reporting rank publishes files.
module scf_snapshot
    use iso_fortran_env, only: real64, output_unit
    use iso_c_binding, only: c_null_char
    use ieee_arithmetic, only: ieee_is_finite
    use state_file_services, only: file_sha256
    use relativistic_parameters, only: relativity
    use atomic_calculation_state, only: selected_level_count, requested_level_indices, working_tolerance, nuclear_charge, &
        electron_count
    use scf_iteration_state, only: level_average_weights, requested_level_weights
    use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, transformed_grid_step, &
        radial_grid_scale, asymptotic_grid_step
    use nuclear_potential_state, only: negative_radius_times_potential
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n, orbital_energy_parameters
    use radial_wavefunctions, only: orbitals => current_radial_orbitals
    use scf_iteration_state, only: orbital_occupation_weights, radial_solution_methods, first_multiplier_call
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels, lagrange_multiplier_values
    use fixed_orbital_flags, only: is_orbital_fixed
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block, eigenvector_counts_by_block
    ! The MPI descriptor reader only runs on rank zero. Every rank has
    ! already checked its shard against the same descriptor identity.
    use angular_solver_input, only: angular_input
    use block_mean_energies, only: mean_energy_by_block
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use eol_level_blocks, only: level_block_indices
    use grasp_parameters, only: orbital_index_radix, max_path_length
    implicit none (type, external)
    private
    public :: snapshot_session, sha256, report_fields

    type :: snapshot_session
        character(max_path_length) :: capture = "", replay = ""
        character(64), allocatable :: shards(:)
        logical :: parallel = .false., reverse = .false., assess = .false.
        integer :: iteration = -1
        real(real64), allocatable :: occupations(:), weights(:)
    contains
        procedure :: configure
        procedure :: publish
        procedure :: restore
        procedure :: check_density
    end type
contains
    subroutine configure(self)
        class(snapshot_session), intent(inout) :: self
        integer :: status
        character(8) :: order
        character(max_path_length) :: assess_path

        call get_environment_variable("RELATOM_SCF_CAPTURE",self%capture,status=status)
        if (status<0) error stop "SCF capture path too long"
        call get_environment_variable("RELATOM_SCF_REPLAY",self%replay,status=status)
        if (status<0) error stop "SCF replay path too long"
        if (status==0.and.self%replay=="") error stop "Empty SCF replay stem"
        call get_environment_variable("RELATOM_SCF_ASSESS",assess_path,status=status)
        if (status<0) error stop "SCF assessment path too long"
        if (status==0) then
            if (assess_path=="".or.self%replay/="") error stop "Invalid SCF assessment mode"
            self%replay = assess_path
            self%assess = .true.
        end if
        if (self%capture/="" .and. self%replay/="") error stop "Conflicting SCF snapshot modes"
        if (self%capture/="" .and. self%capture(1:1)/="/") error stop "Expected absolute SCF capture directory"
        if (self%replay/="") then
            if (self%replay(1:1)/="/") error stop "Expected absolute SCF replay stem"
            call get_environment_variable("RELATOM_SCF_ORDER",order,status=status)
            if (status<0.or.(order/="".and.order/="forward".and.order/="reverse")) error stop "Invalid SCF order"
            self%reverse = order=="reverse"
        end if
    end subroutine

    function sha256(path) result(digest)
        character(*), intent(in) :: path
        character(64) :: digest
        if (file_sha256(trim(path)//c_null_char,digest)/=0) error stop "Cannot hash SCF input "//trim(path)
    end function

    function sweep_name(iteration) result(name)
        integer, intent(in) :: iteration
        character(:), allocatable :: name
        character(32) :: buffer
        write(buffer,'("sweep-",i0)') iteration
        name = trim(buffer)
    end function

    subroutine publish(self,iteration)
        use radial_wavefunction_format, only: write_radial_orbitals
        use mixing_file_format, only: snapshot_mixing_stream
        use calculation_file_units, only: mixing_output_unit
        class(snapshot_session), intent(in) :: self
        integer, intent(in) :: iteration
        character(:), allocatable :: stem
        character(64) :: digest
        integer :: unit,i

        if (self%capture=="") return
        if (first_multiplier_call) error stop "SCF snapshot precedes pair selection"
        if (.not.all(ieee_is_finite(orbital_occupation_weights(:orbital_count))).or. &
            .not.all(ieee_is_finite(level_average_weights(:selected_level_count)))) error stop "Invalid EOL snapshot"
        stem = trim(self%capture)//"/"//sweep_name(iteration)
        call write_radial_orbitals(stem//".wfn",exclusive_target=.true.)
        call snapshot_mixing_stream(mixing_output_unit,stem//".mix")
        open(newunit=unit,file=stem//".context",status="new",action="write")
        write(unit,'(a,i0)') "RELATOM-EOL-1 ",iteration
        write(unit,'(a)') sha256(stem//".wfn"),sha256(stem//".mix")
        call controls(self,unit,.false.)
        write(unit,*) lagrange_multiplier_count
        do i=1,lagrange_multiplier_count
            write(unit,*) lagrange_orbital_pair_labels(i)
        end do
        do i=1,orbital_count
            write(unit,*) radial_solution_methods(i),orbital_occupation_weights(i)
        end do
        write(unit,*) level_average_weights(:selected_level_count)
        write(unit,*) mean_energy_by_block(:symmetry_block_count)
        write(unit,*) shifted_eigenvalues(:selected_level_count)
        close(unit)
        digest = sha256(stem//".context")
        ! Readers require an exact, newline-terminated digest. Partial markers fail closed.
        open(newunit=unit,file=stem//".ready",status="new",action="write",access="stream",form="unformatted")
        write(unit) digest,achar(10)
        close(unit)
    end subroutine

    ! Compare the initialized backend with the producer, including every
    ! grid row and the rank-ordered hashes of the actual angular shards.
    subroutine controls(self,unit,reading)
        use scf_policy, only: multiplier_policy,damping_policy,extra_update_policy,guarded_radial_updates,stopping_mode, &
            correlation_phase
        use scf_orbital_order, only: orbital_update_order
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count,nuclear_model_parameters
        use correlation_orbital_flags, only: is_correlation_orbital
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        class(snapshot_session), intent(in) :: self
        integer, intent(in) :: unit
        logical, intent(in) :: reading
        character(512) :: line
        integer :: i,record_number

        record_number = 0
        write(line,'(a,1x,l1,5(1x,i0))') angular_input%basis_id,self%parallel,size(self%shards),orbital_count, &
            selected_level_count,radial_point_count,symmetry_block_count
        call record()
        do i=1,size(self%shards)
            line = self%shards(i)
            call record()
        end do
        write(line,'(4(a,1x),2l2)') trim(multiplier_policy),trim(damping_policy),trim(extra_update_policy), &
            trim(stopping_mode),guarded_radial_updates,enforce_orbital_orthogonality
        if (correlation_phase=="overlap") line = trim(line)//" overlap"
        call record()
        write(line,'(6es26.17e3)') nuclear_charge,relativity%speed_of_light_au,working_tolerance,radial_grid_scale, &
            transformed_grid_step,asymptotic_grid_step
        call record()
        write(line,'(i4,2es26.17e3)') nuclear_model_parameter_count,nuclear_model_parameters(:nuclear_model_parameter_count)
        call record()
        do i=1,radial_point_count
            write(line,'(3es26.17e3)') radial_grid(i),radial_grid_derivative(i),negative_radius_times_potential(i)
            call record()
        end do
        do i=1,orbital_count
            write(line,'(3i8,2l2)') orbital_principal_n(i),orbital_kappa(i),orbital_update_order(i), &
                is_orbital_fixed(i),is_correlation_orbital(i)
            call record()
        end do
        do i=1,selected_level_count
            write(line,'(2i12,es26.17e3)') level_block_indices(i),requested_level_indices(i),requested_level_weights(i)
            call record()
        end do
    contains
        subroutine record()
            character(512) :: actual
            record_number = record_number+1
            if (reading) then
                read(unit,'(a)') actual
                if (actual/=line) then
                    write(output_unit,'(a,i0,4a)') "SCF context mismatch record=",record_number, &
                        " saved=",trim(actual)," current=",trim(line)
                    error stop "SCF snapshot controls, grid or angular data differ"
                end if
            else
                write(unit,'(a)') trim(line)
            end if
        end subroutine
    end subroutine

    subroutine restore(self)
        class(snapshot_session), intent(inout) :: self
        integer :: unit,i,a,b,iteration,bytes
        logical :: seen(orbital_count,orbital_count)
        character(65) :: marker
        character(64) :: version,wfn_hash,mix_hash
        character(:), allocatable :: stem

        stem = trim(self%replay)
        open(newunit=unit,file=stem//".ready",status="old",action="read",access="stream",form="unformatted")
        inquire(unit=unit,size=bytes)
        if (bytes/=65) error stop "Incomplete SCF snapshot"
        read(unit) marker
        close(unit)
        if (marker/=sha256(stem//".context")//achar(10)) error stop "Invalid SCF snapshot manifest"
        open(newunit=unit,file=stem//".context",status="old",action="read")
        read(unit,*) version,iteration
        self%iteration = iteration
        if (version/="RELATOM-EOL-1".or.iteration<0) error stop "Invalid SCF context"
        if (stem(scan(stem,"/",back=.true.)+1:)/=sweep_name(iteration)) error stop "Wrong SCF sweep"
        read(unit,'(a)') wfn_hash,mix_hash
        if (sha256(stem//".wfn")/=wfn_hash) error stop "Wrong SCF radial stream"
        if (sha256(stem//".mix")/=mix_hash) error stop "Wrong SCF mixing stream"
        call controls(self,unit,.true.)
        read(unit,*) lagrange_multiplier_count
        if (lagrange_multiplier_count<0.or.lagrange_multiplier_count>orbital_count*(orbital_count-1)/2) &
            error stop "Invalid SCF pair count"
        allocate(lagrange_orbital_pair_labels(lagrange_multiplier_count),lagrange_multiplier_values(lagrange_multiplier_count))
        seen = .false.
        do i=1,lagrange_multiplier_count
            read(unit,*) lagrange_orbital_pair_labels(i)
            a = mod(lagrange_orbital_pair_labels(i),orbital_index_radix)
            b = lagrange_orbital_pair_labels(i)/orbital_index_radix
            if (min(a,b)<1.or.max(a,b)>orbital_count.or.a==b) error stop "Invalid SCF orbital pair"
            if (orbital_kappa(a)/=orbital_kappa(b).or.(is_orbital_fixed(a).and.is_orbital_fixed(b))) &
                error stop "Incompatible SCF orbital pair"
            if (seen(min(a,b),max(a,b))) error stop "Duplicate SCF orbital pair"
            seen(min(a,b),max(a,b)) = .true.
        end do
        first_multiplier_call = .false.
        allocate(self%occupations(orbital_count),self%weights(selected_level_count))
        do i=1,orbital_count
            read(unit,*) radial_solution_methods(i),self%occupations(i)
        end do
        read(unit,*) self%weights
        read(unit,*) mean_energy_by_block(:symmetry_block_count)
        read(unit,*) shifted_eigenvalues(:selected_level_count)
        close(unit)
        call restore_radials(stem//".wfn")
        call restore_mixing(stem//".mix")
        if (sha256(stem//".wfn")/=wfn_hash) error stop "Changed SCF radial snapshot"
        if (sha256(stem//".mix")/=mix_hash) error stop "Changed SCF mixing snapshot"
        if (marker/=sha256(stem//".context")//achar(10)) error stop "Changed SCF snapshot manifest"
    end subroutine

    subroutine restore_radials(path)
        use radial_wavefunction_format, only: wavefunction_layout,open_wavefunction_input,read_wavefunction_header, &
            wavefunction_orbital_count,read_orbital_metadata,read_orbital_payload,wavefunction_row_count
        character(*), intent(in) :: path
        type(wavefunction_layout) :: layout
        integer :: unit,status,i,n,k,last,rows
        real(real64) :: radii(radial_point_count)

        call open_wavefunction_input(unit,path,status)
        if (status/=0) error stop "Cannot open SCF orbitals"
        call read_wavefunction_header(unit,layout,status)
        close(unit)
        if (status/=0) error stop "Invalid SCF radial header"
        rows = wavefunction_row_count(layout)
        if (wavefunction_orbital_count(layout)/=orbital_count.or.rows>radial_point_count) error stop "Wrong SCF grid"
        orbitals%large_components = 0
        orbitals%small_components = 0
        do i=1,orbital_count
            call read_orbital_metadata(layout,n,k,orbital_energy_parameters(i),last,status)
            if (status/=0) error stop "Invalid SCF orbital"
            if (n/=orbital_principal_n(i).or.k/=orbital_kappa(i)) error stop "Wrong SCF orbital key"
            orbitals%last_grid_index(i) = last
            associate(p=>orbitals%large_components(:rows,i),q=>orbitals%small_components(:rows,i))
                call read_orbital_payload(layout,orbitals%origin_parameters(i),p,q,radii(:rows))
                if (.not.all(ieee_is_finite(p)).or..not.all(ieee_is_finite(q))) error stop "Nonfinite SCF orbital"
                if (.not.ieee_is_finite(orbital_energy_parameters(i)).or..not.ieee_is_finite(orbitals%origin_parameters(i))) &
                    error stop "Invalid SCF energy or origin"
                if (any(radii(:rows)/=radial_grid(:rows)).or.any(p(last+1:)/=0).or.any(q(last+1:)/=0)) &
                    error stop "SCF radius or padding mismatch"
            end associate
        end do
    end subroutine

    subroutine restore_mixing(path)
        use mixing_file_format, only: mixing_file,open_mixing_input,next_mixing_block,read_mixing_levels,read_mixing_vectors
        use level_symmetry_metadata, only: packed_block_symmetries
        use symmetry_block_offsets, only: mixing_offsets_by_block,eigenvalue_offsets_by_block
        character(*), intent(in) :: path
        type(mixing_file) :: file
        integer :: i,block,csfs,levels,jcode,parity,first,last
        integer :: roots(selected_level_count)
        real(real64) :: energies(selected_level_count),shift

        call open_mixing_input(file,path,angular_input%basis_id)
        if (file%block_count/=symmetry_block_count.or.file%orbital_count/=orbital_count.or. &
            file%electron_count/=electron_count.or.file%level_count/=selected_level_count) error stop "Wrong SCF basis"
        do i=1,symmetry_block_count
            call next_mixing_block(file,block,csfs,levels,jcode,parity)
            if (csfs/=csf_counts_by_block(i).or.levels/=eigenvector_counts_by_block(i).or. &
                jcode*parity/=packed_block_symmetries(i)) error stop "Wrong SCF block"
            if (levels==0) cycle
            first = eigenvalue_offsets_by_block(i)+1
            last = first+levels-1
            call read_mixing_levels(file,roots(:levels),shift,energies(:levels))
            if (any(roots(:levels)/=requested_level_indices(first:last))) error stop "Wrong SCF roots"
            if (any(energies(:levels)/=shifted_eigenvalues(first:last)+mean_energy_by_block(i))) &
                error stop "Wrong SCF block shift"
            first = mixing_offsets_by_block(i)+1
            call read_mixing_vectors(file,csf_mixing_coefficients(first:first+csfs*levels-1),csfs)
        end do
        close(file%unit)
        if (.not.all(ieee_is_finite(csf_mixing_coefficients))) error stop "Nonfinite SCF coefficients"
    end subroutine

    subroutine check_density(self)
        class(snapshot_session), intent(in) :: self
        if (any(self%weights/=level_average_weights(:selected_level_count))) error stop "SCF weights differ"
        if (any(self%occupations/=orbital_occupation_weights(:orbital_count))) error stop "SCF occupations differ"
    end subroutine

    ! Run only after the final production decision or in a fresh reader.
    ! Only assessment requests a discarded trial. Neither path accepts updates.
    subroutine report_fields(rank,reverse,multipliers,potential,probe,merge_direct)
        use scf_radial_assessment, only: assess_orbital
        use radial_potential, only: orbital_y_potential
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        integer, intent(in) :: rank
        logical, intent(in) :: reverse
        logical, optional, intent(in) :: probe
        logical :: checking,valid,complete
        interface
            subroutine merge_direct(orbital_index,recording)
                implicit none (type, external)
                integer, intent(in) :: orbital_index
                logical, intent(in) :: recording
            end subroutine
            subroutine multipliers(eol)
                implicit none (type, external)
                logical :: eol
            end subroutine
            subroutine potential(eol,index,points)
                implicit none (type, external)
                logical :: eol
                integer :: index,points
            end subroutine
        end interface
        optional :: merge_direct
        integer :: i,index,points
        logical :: eol

        checking = .false.
        if (present(probe)) checking = probe
        complete = .true.
        eol = .true.
        call multipliers(eol)
        if (rank==0) then
            do i=1,orbital_count
                write(output_unit,'(a,i0,a,es26.17e3)') "SCF density index=",i," occupation=",orbital_occupation_weights(i)
            end do
            do i=1,lagrange_multiplier_count
                if (.not.ieee_is_finite(lagrange_multiplier_values(i))) error stop "Nonfinite SCF multiplier"
                write(output_unit,'(a,i0,a,es26.17e3)') "SCF multiplier pair=",lagrange_orbital_pair_labels(i), &
                    " value=",lagrange_multiplier_values(i)
            end do
        end if
        do i=1,orbital_count
            index = merge(orbital_count+1-i,i,reverse)
            if (is_orbital_fixed(index)) cycle
            points = radial_point_count
            call potential(eol,index,points)
            if (checking.and.present(merge_direct)) call merge_direct(index,rank==0)
            if (rank/=0) cycle
            if (.not.all(ieee_is_finite(orbital_y_potential(:points))).or. &
                .not.all(ieee_is_finite(large_exchange_source(:points))).or. &
                .not.all(ieee_is_finite(small_exchange_source(:points)))) error stop "Nonfinite SCF field"
            do points=1,radial_point_count
                write(output_unit,'(2(a,i0),3(a,es26.17e3))') "SCF field index=",index," point=",points, &
                    " y=",orbital_y_potential(points)," xp=",large_exchange_source(points)," xq=",small_exchange_source(points)
            end do
            if (checking) then
                call assess_orbital(index,valid)
                complete = complete.and.valid
            end if
        end do
        if (checking.and.rank==0) then
            if (.not.complete) error stop "Incomplete SCF assessment"
            write(output_unit,'(a)') "SCF assessment complete"
        end if
    end subroutine
end module scf_snapshot
