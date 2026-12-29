! Inspect a stored RAD--WFN orbital set without modifying the file. The production reader
! checks the stream. Overlaps use the production quadrature only when the stored radii match
! a rebuilt production grid. Otherwise a trapezoidal screen over the stored radii is reported.
module radial_snapshot_inspection
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_node_count_settings, only: node_extremum_cutoff
    use radial_grid_identification, only: radial_grid_match
    implicit none (type, external)

    private
    public :: inspected_orbital, same_kappa_overlap, inspected_radial_snapshot, inspect_radial_snapshot, orbital_label

    character(*), parameter, public :: production_quadrature = "production_quadrature"
    character(*), parameter, public :: trapezoid_file_radii = "trapezoid_file_radii"
    ! Production default for discarding small segment extrema when counting nodes.
    public :: node_extremum_cutoff
    ! No production radius or radial amplitude comes near this. It keeps r^2 P^2 finite.
    real(real64), parameter :: magnitude_limit = 1.0e50_real64

    type :: inspected_orbital
        integer :: principal_n = 0, kappa = 0, point_count = 0, node_count = 0, hydrogenic_node_count = 0
        logical :: metadata_valid = .false., valid = .false., integrals_available = .false., nodes_available = .false.
        character(:), allocatable :: label, reason
        real(real64) :: energy_parameter = 0.0_real64, origin_parameter = 0.0_real64, last_radius = 0.0_real64, &
            norm_minus_one = 0.0_real64, mean_radius = 0.0_real64, mean_square_radius = 0.0_real64, &
            first_extremum_sign = 0.0_real64
    end type

    type :: same_kappa_overlap
        integer :: first = 0, second = 0, kappa = 0, common_last_index = 0
        real(real64) :: overlap = 0.0_real64
    end type

    ! status is ok, invalid_input or unavailable. Per-orbital failures make the file invalid,
    ! but valid orbitals keep their metrics.
    type :: inspected_radial_snapshot
        character(:), allocatable :: status, reason, grid_reason, integration_method
        integer :: orbital_count = 0, row_count = 0, invalid_orbital_count = 0
        logical :: grid_valid = .false.
        type(radial_grid_match) :: grid
        real(real64) :: node_working_tolerance = 0.0_real64
        type(inspected_orbital), allocatable :: orbitals(:)
        type(same_kappa_overlap), allocatable :: overlaps(:)
    end type
contains
    subroutine inspect_radial_snapshot(path, snapshot)
        use radial_wavefunction_format, only: wavefunction_layout, open_wavefunction_input, read_wavefunction_header, &
            read_orbital_metadata, read_orbital_payload, wavefunction_orbital_count, wavefunction_row_count
        character(*), intent(in) :: path
        type(inspected_radial_snapshot), intent(out) :: snapshot
        type(wavefunction_layout) :: layout
        real(real64), allocatable :: radii(:), large_components(:,:), small_components(:,:)
        character(:), allocatable :: message
        integer :: unit, io_status, close_status, orbital_index, metadata_status

        snapshot%status = "ok"
        snapshot%reason = ""
        snapshot%grid_reason = ""
        snapshot%integration_method = "none"
        allocate(snapshot%orbitals(0), snapshot%overlaps(0))
        call open_wavefunction_input(unit, path, io_status)
        if (io_status /= 0) then
            call reject_snapshot(snapshot, "invalid_input", "Cannot open the RAD--WFN stream")
            return
        end if
        call read_wavefunction_header(unit, layout, io_status, message)
        close(unit, iostat=close_status)
        if (io_status /= 0) then
            if (.not. allocated(message)) message = "Cannot read the RAD--WFN stream"
            call reject_snapshot(snapshot, "invalid_input", message)
            return
        end if
        snapshot%orbital_count = wavefunction_orbital_count(layout)
        snapshot%row_count = wavefunction_row_count(layout)
        deallocate(snapshot%orbitals)
        allocate(radii(snapshot%row_count), large_components(snapshot%row_count,snapshot%orbital_count), &
            small_components(snapshot%row_count,snapshot%orbital_count), snapshot%orbitals(snapshot%orbital_count), &
            stat=io_status)
        if (io_status /= 0) then
            if (.not. allocated(snapshot%orbitals)) allocate(snapshot%orbitals(0))
            call reject_snapshot(snapshot, "unavailable", "Cannot allocate the stored orbitals")
            return
        end if
        do orbital_index = 1, snapshot%orbital_count
            ! The metadata cursor advances even when an entry is rejected.
            call read_orbital_metadata(layout, snapshot%orbitals(orbital_index)%principal_n, &
                snapshot%orbitals(orbital_index)%kappa, snapshot%orbitals(orbital_index)%energy_parameter, &
                snapshot%orbitals(orbital_index)%point_count, metadata_status)
            call read_orbital_payload(layout, snapshot%orbitals(orbital_index)%origin_parameter, &
                large_components(:,orbital_index), small_components(:,orbital_index), radii)
            snapshot%orbitals(orbital_index)%metadata_valid = metadata_status == 0
        end do
        call check_stored_radii(radii, snapshot)
        call check_orbital_contents(radii, large_components, small_components, snapshot)
        snapshot%invalid_orbital_count = count(.not. snapshot%orbitals%valid)
        if (.not. snapshot%grid_valid) then
            call reject_snapshot(snapshot, "invalid_input", snapshot%grid_reason)
            return
        end if
        if (snapshot%invalid_orbital_count > 0) then
            snapshot%status = "invalid_input"
            snapshot%reason = "orbitals failed file checks"
        end if
        call evaluate_orbital_integrals(radii, large_components, small_components, snapshot)
        call count_orbital_nodes(large_components, snapshot)
    end subroutine inspect_radial_snapshot

    subroutine reject_snapshot(snapshot, status, reason)
        type(inspected_radial_snapshot), intent(inout) :: snapshot
        character(*), intent(in) :: status, reason

        snapshot%status = status
        snapshot%reason = reason
    end subroutine reject_snapshot

    subroutine check_stored_radii(radii, snapshot)
        real(real64), intent(in) :: radii(:)
        type(inspected_radial_snapshot), intent(inout) :: snapshot
        integer :: row_count

        row_count = size(radii)
        snapshot%grid_valid = .false.
        ! Test finiteness before any ordered comparison.
        if (.not. all(ieee_is_finite(radii))) then
            snapshot%grid_reason = "nonfinite stored radius"
        else if (maxval(abs(radii)) > magnitude_limit) then
            snapshot%grid_reason = "stored radius beyond 1e50 bohr"
        else if (abs(radii(1)) > 0.0_real64) then
            snapshot%grid_reason = "first stored radius is not zero"
        else if (any(radii(2:) <= radii(:row_count-1))) then
            snapshot%grid_reason = "stored radii are not strictly increasing"
        else
            snapshot%grid_valid = .true.
        end if
    end subroutine check_stored_radii

    subroutine check_orbital_contents(radii, large_components, small_components, snapshot)
        use cal_constants, only: csf_orbital_letters
        real(real64), intent(in) :: radii(:), large_components(:,:), small_components(:,:)
        type(inspected_radial_snapshot), intent(inout) :: snapshot
        integer :: orbital_index, other_index, row_index, angular_l, points, first_bad_row

        do orbital_index = 1, snapshot%orbital_count
            associate(orbital => snapshot%orbitals(orbital_index))
                orbital%reason = ""
                orbital%label = ""
                if (.not. orbital%metadata_valid) then
                    orbital%reason = metadata_failure(orbital%principal_n, orbital%kappa, orbital%point_count, &
                        snapshot%row_count)
                    cycle
                end if
                points = orbital%point_count
                orbital%last_radius = radii(points)
                angular_l = orbital_angular_momentum(orbital%kappa)
                if (angular_l >= len(csf_orbital_letters)) then
                    call add_reason(orbital%reason, "orbital angular momentum exceeds the supported letters")
                else if (orbital%principal_n <= angular_l) then
                    call add_reason(orbital%reason, "principal quantum number does not exceed l")
                else
                    orbital%label = orbital_label(orbital%principal_n, orbital%kappa)
                    orbital%hydrogenic_node_count = orbital%principal_n - angular_l - 1
                end if
                if (.not. ieee_is_finite(orbital%energy_parameter)) &
                    call add_reason(orbital%reason, "nonfinite energy parameter")
                if (.not. ieee_is_finite(orbital%origin_parameter)) &
                    call add_reason(orbital%reason, "nonfinite origin parameter")
                do row_index = 1, points
                    if (.not. ieee_is_finite(large_components(row_index,orbital_index)) .or. &
                        .not. ieee_is_finite(small_components(row_index,orbital_index))) then
                        call add_reason(orbital%reason, "nonfinite P or Q at row "//integer_string(row_index))
                        exit
                    end if
                    if (abs(large_components(row_index,orbital_index)) > magnitude_limit .or. &
                        abs(small_components(row_index,orbital_index)) > magnitude_limit) then
                        call add_reason(orbital%reason, "P or Q beyond 1e50 at row "//integer_string(row_index))
                        exit
                    end if
                end do
                first_bad_row = first_padding_row(large_components(:,orbital_index), small_components(:,orbital_index), &
                    points)
                if (first_bad_row > 0) call add_reason(orbital%reason, "nonzero padding at row " &
                    //integer_string(first_bad_row)//" after the effective end")
            end associate
        end do
        do orbital_index = 1, snapshot%orbital_count
            if (.not. snapshot%orbitals(orbital_index)%metadata_valid) cycle
            do other_index = orbital_index+1, snapshot%orbital_count
                if (.not. snapshot%orbitals(other_index)%metadata_valid) cycle
                if (snapshot%orbitals(other_index)%principal_n /= snapshot%orbitals(orbital_index)%principal_n .or. &
                    snapshot%orbitals(other_index)%kappa /= snapshot%orbitals(orbital_index)%kappa) cycle
                call add_reason(snapshot%orbitals(orbital_index)%reason, "duplicate orbital key")
                call add_reason(snapshot%orbitals(other_index)%reason, "duplicate orbital key")
            end do
        end do
        do orbital_index = 1, snapshot%orbital_count
            snapshot%orbitals(orbital_index)%valid = len(snapshot%orbitals(orbital_index)%reason) == 0
        end do
    end subroutine check_orbital_contents

    ! The writer pads P and Q with zeros after each effective end.
    integer function first_padding_row(large_component, small_component, point_count) result(first_row)
        real(real64), intent(in) :: large_component(:), small_component(:)
        integer, intent(in) :: point_count
        integer :: row_index

        first_row = 0
        do row_index = point_count+1, size(large_component)
            if (.not. ieee_is_finite(large_component(row_index)) .or. .not. ieee_is_finite(small_component(row_index))) then
                first_row = row_index
                return
            end if
            if (abs(large_component(row_index)) > 0.0_real64 .or. abs(small_component(row_index)) > 0.0_real64) then
                first_row = row_index
                return
            end if
        end do
    end function first_padding_row

    function metadata_failure(principal_n, kappa, point_count, row_count) result(reason)
        integer, intent(in) :: principal_n, kappa, point_count, row_count
        character(:), allocatable :: reason

        if (principal_n < 1) then
            reason = "invalid principal quantum number"
        else if (kappa == 0) then
            reason = "invalid kappa"
        else if (point_count < 1 .or. point_count > row_count) then
            reason = "effective end outside the stored grid"
        else
            reason = "nonzero reserved metadata field"
        end if
    end function metadata_failure

    subroutine add_reason(reason, text)
        character(:), allocatable, intent(inout) :: reason
        character(*), intent(in) :: text

        if (len(reason) == 0) then
            reason = text
        else
            reason = reason//"; "//text
        end if
    end subroutine add_reason

    pure integer function orbital_angular_momentum(kappa) result(angular_l)
        integer, intent(in) :: kappa

        if (kappa > 0) then
            angular_l = kappa
        else
            angular_l = -kappa - 1
        end if
    end function orbital_angular_momentum

    ! Spectroscopic label, for example 4p- for kappa = 1 and 4p for kappa = -2.
    function orbital_label(principal_n, kappa) result(label)
        use cal_constants, only: csf_orbital_letters
        integer, intent(in) :: principal_n, kappa
        character(:), allocatable :: label
        integer :: angular_l

        label = ""
        angular_l = orbital_angular_momentum(kappa)
        if (principal_n < 1 .or. kappa == 0 .or. angular_l >= len(csf_orbital_letters)) return
        label = integer_string(principal_n)//csf_orbital_letters(angular_l+1:angular_l+1)
        if (kappa > 0) label = label//"-"
    end function orbital_label

    function integer_string(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(16) :: buffer

        write(buffer, "(i0)") value
        text = trim(buffer)
    end function integer_string

    ! Fill norms, radial moments and same-kappa overlaps for orbitals that passed the file checks.
    subroutine evaluate_orbital_integrals(radii, large_components, small_components, snapshot)
        use radial_grid_identification, only: identify_default_radial_grid
        real(real64), intent(in) :: radii(:), large_components(:,:), small_components(:,:)
        type(inspected_radial_snapshot), intent(inout) :: snapshot
        integer :: first_index, second_index, pair_count
        logical :: production_loaded

        call identify_default_radial_grid(radii, snapshot%grid)
        production_loaded = .false.
        if (snapshot%grid%verified) call load_production_orbitals(large_components, small_components, snapshot, &
            production_loaded)
        if (production_loaded) then
            snapshot%integration_method = production_quadrature
        else
            snapshot%integration_method = trapezoid_file_radii
        end if
        do first_index = 1, snapshot%orbital_count
            associate(orbital => snapshot%orbitals(first_index))
                if (.not. orbital%valid) cycle
                orbital%norm_minus_one = radial_integral(first_index, first_index, 0) - 1.0_real64
                orbital%mean_radius = radial_integral(first_index, first_index, 1)
                orbital%mean_square_radius = radial_integral(first_index, first_index, 2)
                orbital%integrals_available = .true.
            end associate
        end do
        pair_count = 0
        do first_index = 1, snapshot%orbital_count
            do second_index = first_index+1, snapshot%orbital_count
                if (same_kappa_pair(first_index, second_index)) pair_count = pair_count + 1
            end do
        end do
        deallocate(snapshot%overlaps)
        allocate(snapshot%overlaps(pair_count))
        pair_count = 0
        do first_index = 1, snapshot%orbital_count
            do second_index = first_index+1, snapshot%orbital_count
                if (.not. same_kappa_pair(first_index, second_index)) cycle
                pair_count = pair_count + 1
                snapshot%overlaps(pair_count)%first = first_index
                snapshot%overlaps(pair_count)%second = second_index
                snapshot%overlaps(pair_count)%kappa = snapshot%orbitals(first_index)%kappa
                snapshot%overlaps(pair_count)%common_last_index = min(snapshot%orbitals(first_index)%point_count, &
                    snapshot%orbitals(second_index)%point_count)
                snapshot%overlaps(pair_count)%overlap = radial_integral(first_index, second_index, 0)
            end do
        end do
    contains
        logical function same_kappa_pair(first, second)
            integer, intent(in) :: first, second

            same_kappa_pair = snapshot%orbitals(first)%valid .and. snapshot%orbitals(second)%valid .and. &
                snapshot%orbitals(first)%kappa == snapshot%orbitals(second)%kappa
        end function same_kappa_pair

        ! Integrate (P_a P_b + Q_a Q_b) r^power over the common effective support.
        real(real64) function radial_integral(first, second, radial_power)
            use weighted_radial_overlap, only: integrate_weighted_radial_overlap
            integer, intent(in) :: first, second, radial_power

            if (production_loaded) then
                radial_integral = integrate_weighted_radial_overlap(first, second, radial_power)
            else
                radial_integral = trapezoid_integral(radii, large_components(:,first), small_components(:,first), &
                    large_components(:,second), small_components(:,second), &
                    min(snapshot%orbitals(first)%point_count, snapshot%orbitals(second)%point_count), radial_power)
            end if
        end function radial_integral
    end subroutine evaluate_orbital_integrals

    ! Copy valid orbitals into the production orbital set used by the overlap routine.
    subroutine load_production_orbitals(large_components, small_components, snapshot, loaded)
        use grasp_parameters, only: max_orbitals
        use radial_wavefunctions, only: current_radial_orbitals, allocate_radial_orbital_set
        real(real64), intent(in) :: large_components(:,:), small_components(:,:)
        type(inspected_radial_snapshot), intent(in) :: snapshot
        logical, intent(out) :: loaded
        integer :: orbital_index, points, allocation_status

        loaded = .false.
        if (snapshot%orbital_count > max_orbitals) return
        call allocate_radial_orbital_set(current_radial_orbitals, snapshot%orbital_count, allocation_status)
        if (allocation_status /= 0) return
        do orbital_index = 1, snapshot%orbital_count
            if (.not. snapshot%orbitals(orbital_index)%valid) cycle
            points = snapshot%orbitals(orbital_index)%point_count
            current_radial_orbitals%large_components(:points,orbital_index) = large_components(:points,orbital_index)
            current_radial_orbitals%small_components(:points,orbital_index) = small_components(:points,orbital_index)
            current_radial_orbitals%origin_parameters(orbital_index) = snapshot%orbitals(orbital_index)%origin_parameter
            current_radial_orbitals%last_grid_index(orbital_index) = points
        end do
        loaded = .true.
    end subroutine load_production_orbitals

    ! Independent screen. Its error is not comparable with the production quadrature.
    pure real(real64) function trapezoid_integral(radii, first_large, first_small, second_large, second_small, &
        last_row, radial_power) result(integral)
        real(real64), intent(in) :: radii(:), first_large(:), first_small(:), second_large(:), second_small(:)
        integer, intent(in) :: last_row, radial_power
        integer :: row_index
        real(real64) :: previous_value, current_value

        integral = 0.0_real64
        previous_value = radii(1)**radial_power*(first_large(1)*second_large(1) + first_small(1)*second_small(1))
        do row_index = 2, last_row
            current_value = radii(row_index)**radial_power*(first_large(row_index)*second_large(row_index) + &
                first_small(row_index)*second_small(row_index))
            integral = integral + 0.5_real64*(radii(row_index) - radii(row_index-1))*(previous_value + current_value)
            previous_value = current_value
        end do
    end function trapezoid_integral

    ! Count nodes of P with the production rule. Sign sums are 0 or 2, so any working tolerance
    ! below 2 gives the same count. The default-grid value is recorded for traceability.
    subroutine count_orbital_nodes(large_components, snapshot)
        use atomic_calculation_state, only: working_tolerance
        use grasp_parameters, only: max_radial_points
        use radial_node_count, only: count_radial_nodes
        use radial_node_count_settings, only: relative_extremum_cutoff, node_count_trace_rank
        real(real64), intent(in) :: large_components(:,:)
        type(inspected_radial_snapshot), intent(inout) :: snapshot
        real(real64) :: samples(max_radial_points)
        integer :: orbital_index, points

        if (snapshot%grid%verified) then
            snapshot%node_working_tolerance = snapshot%grid%transformed_grid_step**6
        else
            snapshot%node_working_tolerance = 5.0e-2_real64**6
        end if
        working_tolerance = snapshot%node_working_tolerance
        relative_extremum_cutoff = node_extremum_cutoff
        ! The solver trace writes to a fixed log in the working directory. The evaluator writes
        ! only into its report directory, so it acts as a non-reporting rank.
        node_count_trace_rank = 1
        do orbital_index = 1, snapshot%orbital_count
            associate(orbital => snapshot%orbitals(orbital_index))
                if (.not. orbital%valid) cycle
                points = orbital%point_count
                if (points > max_radial_points) cycle
                samples = 0.0_real64
                samples(:points) = large_components(:points,orbital_index)
                call count_radial_nodes(samples, points, orbital%node_count, orbital%first_extremum_sign)
                orbital%nodes_available = .true.
            end associate
        end do
    end subroutine count_orbital_nodes
end module radial_snapshot_inspection
