! Accumulate one-body densities by level and form statistically averaged natural orbitals.
! Build the level density matrices before contracting them with the radial functions.
module density_calculation
    ! Module dependencies
    use calculation_state_files, only: natural_orbital_path
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count, &
        orbital_kappa, orbital_principal_n
    use radial_wavefunctions, only: current_radial_orbitals
    use radial_grid_state, only: radial_point_count, radial_grid
    use eigenstate_expansions, only: csf_mixing_coefficients
    use selected_level_indices, only: active_level_count, active_level_indices
    use level_symmetry_metadata, only: level_two_j_plus_one, level_parity_signs
    use debug_output_settings, only: matrix_element_screening_cutoff
    use angular_symmetry_labels, only: format_j_label, parity_labels
    use density_parallel, only: density_fail, mpi_rank, sum_density, mpi_process_count
    use natural_orbitals, only: diagonalize_density, transform_radial_block
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    use csf_quantum_queries, only: csf_occupation, csf_total_j_code, csf_parity_code
    use terminal_output, only: write_line
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_density
contains
    recursive subroutine calculate_density(state_name, mixing_file_kind, orbital_ordering)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit

        ! Arguments
        character(*), intent(in) :: state_name
        integer, intent(in) :: mixing_file_kind, orbital_ordering

        ! Local declarations
        real(real64), allocatable :: density_by_level(:,:,:)
        real(real64) :: angular_coefficients(max_orbitals), density_contribution
        integer, allocatable :: csf_two_j_plus_one(:), csf_parity_signs(:)
        integer :: column_csf_index, row_csf_index, bra_orbital_index, ket_orbital_index, orbital_index, level_index, &
            level_mixing_offset, differing_subshell_count, occupation_difference
        integer :: symmetry_csf_index

        allocate(density_by_level(orbital_count,orbital_count,active_level_count), csf_two_j_plus_one(csf_count), &
            csf_parity_signs(csf_count))
        density_by_level = 0.0_real64
        do symmetry_csf_index = 1,csf_count
            csf_two_j_plus_one(symmetry_csf_index) = csf_total_j_code(symmetry_csf_index)
            csf_parity_signs(symmetry_csf_index) = csf_parity_code(symmetry_csf_index)
        end do
        ! Assign CSF columns cyclically. Each rank has its own angular workspace, including ranks with no columns.
        do column_csf_index = mpi_rank+1,csf_count,mpi_process_count
            if (mpi_rank == 0 .and. mod((column_csf_index-1)/mpi_process_count,100) == 0) &
                write(output_unit,"(a,i0)") "Processing root CSF column: ", column_csf_index
            do row_csf_index = column_csf_index,csf_count
                if (csf_two_j_plus_one(column_csf_index) /= csf_two_j_plus_one(row_csf_index) .or. &
                    csf_parity_signs(column_csf_index) /= &
                    csf_parity_signs(row_csf_index)) cycle
                ! Keep diagonal CSF pairs and pairs that differ by a one-electron transfer.
                differing_subshell_count = 0
                do orbital_index = 1,orbital_count
                    occupation_difference = csf_occupation(orbital_index,column_csf_index)- &
                        & csf_occupation(orbital_index,row_csf_index)
                    if (occupation_difference == 0) cycle
                    differing_subshell_count = differing_subshell_count+1
                    if (abs(occupation_difference) > 1 .or. differing_subshell_count > 2) then
                        differing_subshell_count = 3
                        exit
                    end if
                end do
                if (differing_subshell_count /= 0 .and. differing_subshell_count /= 2) cycle
                if (differing_subshell_count == 0 .and. column_csf_index /= row_csf_index) cycle
                call calculate_one_electron_scalar_coefficients(column_csf_index, row_csf_index, bra_orbital_index, &
                    ket_orbital_index, angular_coefficients)
                if (bra_orbital_index == 0) cycle
                if (bra_orbital_index == ket_orbital_index) then
                    do orbital_index = 1,orbital_count
                        if (abs(angular_coefficients(orbital_index)) <= matrix_element_screening_cutoff) cycle
                        do level_index = 1,active_level_count
                            level_mixing_offset = (level_index-1)*csf_count
                            density_contribution = csf_mixing_coefficients(column_csf_index+level_mixing_offset)* &
                                csf_mixing_coefficients(row_csf_index+level_mixing_offset)* &
                                angular_coefficients(orbital_index)
                            density_by_level(orbital_index,orbital_index,level_index) = &
                                density_by_level(orbital_index,orbital_index,level_index)+density_contribution
                        end do
                    end do
                else
                    if (orbital_kappa(bra_orbital_index) /= orbital_kappa(ket_orbital_index) .or. abs(angular_coefficients(1)) <= &
                        & matrix_element_screening_cutoff) cycle
                    do level_index = 1,active_level_count
                        level_mixing_offset = (level_index-1)*csf_count
                        density_contribution = csf_mixing_coefficients(column_csf_index+level_mixing_offset)* &
                            csf_mixing_coefficients(row_csf_index+level_mixing_offset)* &
                            angular_coefficients(1)
                        density_by_level(bra_orbital_index,ket_orbital_index,level_index) = &
                            density_by_level(bra_orbital_index,ket_orbital_index,level_index)+density_contribution
                        density_by_level(ket_orbital_index,bra_orbital_index,level_index) = &
                            density_by_level(ket_orbital_index,bra_orbital_index,level_index)+density_contribution
                    end do
                end if
            end do
        end do
        do level_index = 1,active_level_count
            call sum_density(density_by_level(:,:,level_index))
        end do
        if (mpi_rank == 0) then
            ! Write the density in the original radial basis before rotating the large and small components.
            call write_density(state_name, mixing_file_kind, density_by_level)
            call make_natural_orbitals(natural_orbital_path(state_name, mixing_file_kind == 0), orbital_ordering, density_by_level)
        end if
    end subroutine calculate_density

    recursive subroutine write_density(state_name, mixing_file_kind, density_by_level)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64

        ! Arguments
        character(*), intent(in) :: state_name
        integer, intent(in) :: mixing_file_kind
        real(real64), intent(in) :: density_by_level(:,:,:)

        ! Local declarations
        real(real64), allocatable :: radius_squared_density(:)
        integer :: density_output_unit, io_status, level_index, first_orbital_index, second_orbital_index, radial_index
        character(:), allocatable :: density_report_path

        density_report_path = trim(state_name)//".density"
        if (mixing_file_kind == 0) density_report_path = trim(state_name)//".cidensity"
        open(newunit=density_output_unit, file=density_report_path, status="new", action="write", iostat=io_status)
        if (io_status /= 0) call density_fail("Cannot create "//trim(density_report_path)//" (remove an existing output first)")
        allocate(radius_squared_density(radial_point_count))
        write(density_output_unit,*) "     r [au]          D(r)=r^2*rho(r)       rho(r)"
        write(density_output_unit,*)
        do level_index = 1,active_level_count
            radius_squared_density = 0.0_real64
            do first_orbital_index = 1,orbital_count
                radius_squared_density = radius_squared_density+density_by_level(first_orbital_index,first_orbital_index, &
                    level_index)*(&
                    current_radial_orbitals%large_components(:radial_point_count,first_orbital_index)**2+ &
                    & current_radial_orbitals%small_components(:radial_point_count,first_orbital_index)**2)
                do second_orbital_index = first_orbital_index+1,orbital_count
                    if (orbital_kappa(first_orbital_index) /= orbital_kappa(second_orbital_index)) cycle
                    radius_squared_density = radius_squared_density+2.0_real64*density_by_level(first_orbital_index, &
                        second_orbital_index,level_index)*(&
                    current_radial_orbitals%large_components(:radial_point_count,first_orbital_index)* &
                        & current_radial_orbitals%large_components(:radial_point_count,second_orbital_index)+ &
                            current_radial_orbitals%small_components(:radial_point_count, &
                        & first_orbital_index)* &
                        & current_radial_orbitals%small_components(:radial_point_count,second_orbital_index))
                end do
            end do
            write(density_output_unit,"(1x,i3,5x,2a)") active_level_indices(level_index), &
                format_j_label(level_two_j_plus_one(level_index)), &
                parity_labels((level_parity_signs(level_index)+3)/2)
            do radial_index = 2,radial_point_count
                if (radius_squared_density(radial_index) > 0.0_real64) write(density_output_unit,"(3es20.10e3)") &
                    radial_grid(radial_index), radius_squared_density(radial_index), &
                    radius_squared_density(radial_index)/radial_grid(radial_index)**2
            end do
        end do
        close(density_output_unit, iostat=io_status)
        if (io_status /= 0) call density_fail("Error writing "//density_report_path)
    end subroutine write_density

    recursive subroutine make_natural_orbitals(natural_orbital_output_path, orbital_ordering, density_by_level)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use radial_wavefunction_format, only: write_radial_orbitals

        ! Arguments
        character(*), intent(in) :: natural_orbital_output_path
        integer, intent(in) :: orbital_ordering
        real(real64), intent(in) :: density_by_level(:,:,:)

        ! Local declarations
        real(real64), allocatable :: averaged_density_block(:,:), natural_orbital_rotation(:,:), natural_occupations(:)
        real(real64), allocatable :: large_components(:,:), small_components(:,:), origin_coefficients(:)
        integer, allocatable :: block_orbital_indices(:)
        integer :: kappa, block_orbital_count, block_orbital_index, insertion_index, orbital_index, level_index, &
            block_radial_point_count, natural_orbital_unit, io_status, previous_orbital_index
        real(real64) :: total_statistical_weight
        character(160) :: diagonalization_error

        total_statistical_weight = sum(real(level_two_j_plus_one(:active_level_count), real64))
        do kappa = minval(orbital_kappa(:orbital_count)),maxval(orbital_kappa(:orbital_count))
            block_orbital_count = count(orbital_kappa(:orbital_count) == kappa)
            if (block_orbital_count == 0) cycle
            allocate(block_orbital_indices(block_orbital_count), averaged_density_block(block_orbital_count, &
                block_orbital_count), natural_orbital_rotation(block_orbital_count,block_orbital_count), &
                natural_occupations(block_orbital_count))
            block_orbital_indices = pack([(orbital_index,orbital_index=1,orbital_count)], orbital_kappa(:orbital_count) == kappa)
            ! Sort the orbitals present in this kappa block by principal quantum number.
            do block_orbital_index = 2,block_orbital_count
                insertion_index = block_orbital_index
                do while (insertion_index > 1)
                    if (orbital_principal_n(block_orbital_indices(insertion_index-1)) <= &
                        orbital_principal_n(block_orbital_indices(insertion_index))) exit
                    previous_orbital_index = block_orbital_indices(insertion_index-1)
                    block_orbital_indices(insertion_index-1) = block_orbital_indices(insertion_index)
                    block_orbital_indices(insertion_index) = previous_orbital_index
                    insertion_index = insertion_index-1
                end do
            end do
            averaged_density_block = 0.0_real64
            do level_index = 1,active_level_count
                averaged_density_block = averaged_density_block+real(level_two_j_plus_one(level_index),real64)* &
                    density_by_level(block_orbital_indices,block_orbital_indices,level_index)/total_statistical_weight
            end do
            write(output_unit,"(a,i0)") "kappa               = ", kappa
            write(output_unit,"(a,i0)") "block_orbital_count = ", block_orbital_count
            write(output_unit,*) "density matrix:"
            do block_orbital_index = 1,block_orbital_count
                write(output_unit,"(i5,3(1x,es24.16e3),:,/,(5x,3(1x,es24.16e3)))") &
                    orbital_principal_n(block_orbital_indices(block_orbital_index)), &
                    averaged_density_block(:,block_orbital_index)
            end do
            call diagonalize_density(averaged_density_block, orbital_ordering, natural_occupations, natural_orbital_rotation, &
                diagonalization_error)
            if (len_trim(diagonalization_error) /= 0) call density_fail(trim(diagonalization_error))
            block_radial_point_count = maxval(current_radial_orbitals%last_grid_index(block_orbital_indices))
            allocate(large_components(block_radial_point_count,block_orbital_count), &
                small_components(block_radial_point_count,block_orbital_count), origin_coefficients(block_orbital_count))
            large_components = current_radial_orbitals%large_components(:block_radial_point_count,block_orbital_indices)
            small_components = current_radial_orbitals%small_components(:block_radial_point_count,block_orbital_indices)
            origin_coefficients = current_radial_orbitals%origin_parameters(block_orbital_indices)
            call transform_radial_block(natural_orbital_rotation, large_components, small_components, origin_coefficients)
            current_radial_orbitals%large_components(:block_radial_point_count,block_orbital_indices) = large_components
            current_radial_orbitals%small_components(:block_radial_point_count,block_orbital_indices) = small_components
            current_radial_orbitals%origin_parameters(block_orbital_indices) = origin_coefficients
            current_radial_orbitals%last_grid_index(block_orbital_indices) = block_radial_point_count
            write(output_unit,*) "occupations in output orbital order:"
            do block_orbital_index = 1,block_orbital_count
                write(output_unit,"(i5,1x,es24.16e3)") orbital_principal_n(block_orbital_indices(block_orbital_index)), &
                    natural_occupations(block_orbital_index)
            end do
            write(output_unit,*) "eigenvectors in output orbital order (columns printed as rows):"
            do block_orbital_index = 1,block_orbital_count
                write(output_unit,"(i5,3(1x,es24.16e3),:,/,(5x,3(1x,es24.16e3)))") &
                    orbital_principal_n(block_orbital_indices(block_orbital_index)), &
                    natural_orbital_rotation(:,block_orbital_index)
            end do
            deallocate(block_orbital_indices, averaged_density_block, natural_orbital_rotation, natural_occupations, &
                large_components, small_components, origin_coefficients)
        end do
        open(newunit=natural_orbital_unit, file=natural_orbital_output_path, access="stream", form="unformatted", &
            status="replace", &
            action="write", iostat=io_status)
        if (io_status /= 0) call density_fail("Cannot create natural-orbital file: "//natural_orbital_output_path)
        call write_radial_orbitals(natural_orbital_unit)
        close(natural_orbital_unit, iostat=io_status)
        if (io_status /= 0) call density_fail("Error writing natural-orbital file: "//natural_orbital_output_path)
        call write_line(output_unit, " Natural orbitals written to "//natural_orbital_output_path)
    end subroutine make_natural_orbitals
end module density_calculation
