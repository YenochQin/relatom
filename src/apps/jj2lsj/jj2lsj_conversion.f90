! Transform jj-coupled CSF expansions into LSJ expansions and write spectroscopic labels.
module jj2lsj_conversion
    use terminal_output, only: write_line
    use input_error_handling, only: flush_answer_prompt
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use jj2lsj_profile, only: profile_emit, profile_file_size, profile_time
    use jj2lsj_postprocessing, only: ls_ranking, post_worker_count, rank_ls_components
    implicit none (type, external)

    ! Module interface
    private :: real64, write_line
    ! R o u t i n e s
    public  :: transform_asf_to_ls
    ! Expands an atomic state function, which is represented
    ! in a jj-coupling CSF basis into a basis of LS-coupling CSF.
    public  :: ls_jj_recoupling_coefficient
    ! Returns the value of the LS-jj transformation matrix
    ! for a given set of quantum numbers.
    private :: single_partner_ls_jj_coefficient
    ! Returns the value of the LS-jj transformation matrix
    ! (l^2 LSJ| j_1 j_2 J).
    private :: lookup_ls_jj_subshell_coefficient
    ! Returns the value of the LS-jj transformation matrix
    ! form an array LS_jj_*_*.
    public  :: release_ls_expansion
    ! Dellocates the storage of asf_set_LS.
    public  :: format_ls_csf
    ! A spectroscopic notation of shell in LS coupling is return.
    public  :: format_ls_csf_label
    ! A spectroscopic notation of shell in LS coupling is return.
    public  :: select_ls_transition_labels
    public  :: enumerate_ls_subshell_terms
    ! This procedure return all allowed subshell terms
    ! (l, w, Q, L, S) for given l^N which must be 0, 1, 2 or 3.
    public  :: read_ls_conversion_options
    ! The input from the screen.
    public  :: parse_level_selection
    ! Attempts to interpret the serial level numbers from a
    ! string.
    public  :: run_ls_coupling_conversion
    ! Controls the transformation of atomic states from a jj-
    ! into a LS-coupled CSF basis.
    public  :: pack_ls_csf_label
    ! Encording all CSF in LS - coupling.
    public  :: write_jj_csf
    ! Prints all information about the single CSF in jj-coupling
    public  :: write_ls_csf
    ! Prints all information about the single CSF in LS-coupling
    public  :: write_ls_csf_list
    ! Prints all information about the single CSF scheme csf_set
    ! in LS-coupling
    public  :: build_ls_basis  ! Basis construction for the conversion interface.
    ! This subroutine fills up the variable asf_set_LS%csf_set_LS
    ! with data generated using the one from asf_set%csf_set
    !
    ! This subroutine contains the following internal routines:
    !  * subroutine setLS_action
    !    The subroutine defines the "action" of subroutine
    !    setLS_job_count: whether it counts
    !    the number of csfs_LS (asf_set_LS%csf_set_LS%novcsf)
    !    or fills the arrays of wave functions in LS coupling
    !    with asf_set_LS%csf_set_LS%csf(...) with
    !    the corresponding quantum nubers.
    !  * subroutine setLS_add_quantum_numbers
    !    The subroutine adds quantum numbers stored
    !    in temprorary arrays Li, Si, L_i, S_i, w, Q to
    !    the corresponding arrays of asf_set_LS%csf_set_LS%csf().
    !    private :: setLS_job_count
    !  * recursive subroutine setLS_job_count
    !    Recursive subroutine for the calculation of the
    !    number of csfs_LS and corresponding quantum numbers.
    !  * function setLS_equivalent_csfs
    !    This subroutine defines the "equivalency" of two csfs_jj
    !    in the sence of generation of csfs_LS
    !    number of csfs_LS and corresponding quantum numbers.
    public  :: ls_jj_csf_overlap
    ! Return the value of the transformation matrix
    ! from jj- to LS-coupling scheme in the case of any
    ! number of open shells.
    public  :: ls_jj_shell_recoupling_factor
    ! Return the value of main part of the transformation
    ! matrix from jj- to LS-coupling scheme in the
    ! case of any number of open shells.
    private :: assign_unique_lsj_labels

    ! Derived types
    !               Subroutine defines a unique labels for energy levels
    !
    !   D e f i n i t i o n   o f   A S F
    !   i n   L S -   C o u p l i n g
    type, public :: nonrelativistic_subshell_label
        ! Components
        integer :: n, l
    end type nonrelativistic_subshell_label

    ! Derived types
    type, public :: cs_function_ls
        ! Components
        integer :: two_j
        character(len=1)  :: parity
        integer, pointer :: occupation(:) => null()
        integer, pointer :: seniority(:) => null()
        integer, pointer :: w(:) => null()
        integer, pointer :: shell_two_l(:) => null()
        integer, pointer :: shell_two_s(:) => null()
        integer, pointer :: intermediate_two_l(:) => null()
        integer, pointer :: intermediate_two_s(:) => null()
    end type cs_function_ls

    ! Derived types
    type, public :: csf_basis_ls
        ! Components
        integer :: ls_csf_count         ! Number of CSF in the basis.
        integer :: shell_count      ! Number of (nonrelativistic) shells.
        integer :: closed_shell_count        ! Number of (closed) core shells.
        integer :: number_of_electrons
        type(nonrelativistic_subshell_label), pointer :: shell(:) => null()
        type(cs_function_ls), pointer :: csf(:) => null()
        type(parent_from_jj), pointer :: parent(:) => null()
    end type csf_basis_ls

    ! Derived types
    type, public :: as_function_ls
        ! Components
        integer          :: level_number
        integer          :: max_csf_index
        integer          :: totall, totals, two_j
        character(len=1) :: parity
        real(real64)     :: energy
        real(real64), pointer :: eigenvector(:) => null()
    end type as_function_ls

    ! Derived types
    type, public :: asf_basis_ls
        ! Components
        integer      :: asf_count           ! Number of considered ASF.
        real(real64) :: average_energy  ! Averaged energy of this set of ASF.
        type(as_function_ls), pointer :: asf(:) => null()
        type(csf_basis_ls) :: csf_set_ls
    end type asf_basis_ls

    ! Derived types
    !
    !   G l o b a l   V a r i a b l e s
    type, public :: parent_from_jj
        ! Components
        integer :: parent_minus
        integer :: parent_plus
    end type parent_from_jj

    ! Derived types
    type, public :: lsj_list
        ! Components
        integer::list_size                    !number items in a list
        integer,pointer:: items(:) => null() !serial numbers of lists items
    end type lsj_list

    ! Module state
    type(asf_basis_ls), public :: asf_set_ls
    integer, private :: limit_omitted_weight, d_shell_label_convention
    integer,pointer:: jj_intermediate_two_j(:, :) ! xJ values
    real(real64) :: coefficient_threshold, max_omitted_percent

    ! Module constants
    character(len=1), private, parameter :: term_letters(0:20) =&
        [ "S","P","D","F","G","H","I","K","L","M","N","O","Q",   &
        "R","T","U","V","W","X","Y","Z" ]
    integer, parameter :: max_symmetry_blocks  = 20
    integer, parameter :: max_selected_levels = 100000
    character(*), private, parameter :: transformation_signature = "LSJTRN02", transformation_completion_marker = "LSJDONE1"

    ! Module state
    integer, private :: ls_csf_output_unit = -1
    integer, private :: lsj_label_unit = -1
    integer, private :: ls_expansion_unit = -1
    integer, private :: transformation_cache_unit = -1
    integer, private :: unique_summary_unit = -1
    integer, private :: unique_label_unit = -1

contains
    ! Parallel rows are committed in the original LS order. The unchanged
    ! scalar backend remains the reference and handles sequential transformation-cache I/O.
    subroutine transform_asf_to_ls(parity_reference_position,retained_csf_mask,selected_level_count,symmetry_block_index, &
        & selected_global_levels,first_csf_index, &
        & last_csf_index,transformation_output_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32, output_unit
        use selected_level_indices, only: active_level_indices
!$    USE omp_lib, ONLY: omp_get_max_threads
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: parity_reference_position, selected_level_count, symmetry_block_index, first_csf_index, &
            & last_csf_index, transformation_output_mode
        integer, intent(in) :: retained_csf_mask(:), selected_global_levels(max_symmetry_blocks,max_selected_levels)

        ! Local declarations
        integer :: max_threads, ls_rows_per_batch, first_ls_row, last_ls_row, batch_row_index, ls_csf_index, selection_index, &
            level_index, environment_status
        integer, allocatable :: batch_level_indices(:)
        real(real64), allocatable :: batch_amplitudes(:,:), cumulative_weights(:)
        logical, allocatable :: batch_row_active(:)
        logical :: weight_target_reached
        character(len=16) :: serial_backend_setting

        max_threads = 1
!$    max_threads = omp_get_max_threads()
        call get_environment_variable("JJ2LSJ_SERIAL", serial_backend_setting, status=environment_status)
        if (environment_status == 0) then
            if (trim(serial_backend_setting) == "1") max_threads = 1
        end if
        if (max_threads <= 1 .or. transformation_output_mode /= 0) then
            call transform_asf_to_ls_serial(parity_reference_position,retained_csf_mask,selected_level_count, &
                & symmetry_block_index,selected_global_levels,first_csf_index, &
                & last_csf_index,transformation_output_mode)
            return
        end if
        if (selected_level_count <= 0 .or. asf_set_ls%csf_set_ls%ls_csf_count <= 0) return

        ! Bound scratch to about 8 MiB, even for many selected levels. Each row
        ! is contiguous, with no per-pair allocations or cross-thread reduction.
        ls_rows_per_batch = min(256, 4*min(max_threads,64))
        ls_rows_per_batch = min(ls_rows_per_batch, max(1,1048576/selected_level_count))
        ls_rows_per_batch = min(ls_rows_per_batch, asf_set_ls%csf_set_ls%ls_csf_count)
        allocate(batch_amplitudes(selected_level_count,ls_rows_per_batch), batch_row_active(ls_rows_per_batch))
        allocate(cumulative_weights(selected_level_count), batch_level_indices(selected_level_count))
        batch_level_indices = selected_global_levels(symmetry_block_index,1:selected_level_count)
        cumulative_weights = 0.0_real64
        weight_target_reached = .false.
        write (output_unit, "(a,/,2(2x,a,t21,a,i0,:,/))") " jj2lsj OpenMP:", &
            "max threads", "= ", max_threads, "LS rows per batch", "= ", ls_rows_per_batch

        do first_ls_row = 1, asf_set_ls%csf_set_ls%ls_csf_count, ls_rows_per_batch
            last_ls_row = min(first_ls_row+ls_rows_per_batch-1,asf_set_ls%csf_set_ls%ls_csf_count)
!$omp parallel do default(none) schedule(dynamic,1) &
!$omp shared(first_ls_row,last_ls_row,parity_reference_position,retained_csf_mask,batch_level_indices, &
!$omp& first_csf_index,last_csf_index,batch_amplitudes, &
!$omp& batch_row_active) private(batch_row_index,ls_csf_index)
            do ls_csf_index = first_ls_row, last_ls_row
                batch_row_index = ls_csf_index-first_ls_row+1
                call transform_ls_row(ls_csf_index,parity_reference_position,retained_csf_mask,batch_level_indices, &
                    first_csf_index,last_csf_index,batch_amplitudes(:,batch_row_index),batch_row_active(batch_row_index))
            end do
!$omp end parallel do

            ! Reproduce the scalar accumulation, strict comparison and first
            ! stopping row exactly; speculative later rows are never committed.
            do ls_csf_index = first_ls_row, last_ls_row
                if (mod(ls_csf_index,2000) == 0) write (output_unit,"(A,I0)") "  ls_csf_index = ",ls_csf_index
                batch_row_index = ls_csf_index-first_ls_row+1
                if (.not. batch_row_active(batch_row_index)) cycle
                do selection_index = 1,selected_level_count
                    level_index = batch_level_indices(selection_index)
                    cumulative_weights(selection_index) = batch_amplitudes(selection_index,batch_row_index)* &
                        batch_amplitudes(selection_index,batch_row_index)+cumulative_weights(selection_index)
                    asf_set_ls%asf(level_index)%eigenvector(ls_csf_index) = batch_amplitudes(selection_index,batch_row_index)
                    asf_set_ls%asf(level_index)%level_number = active_level_indices(level_index)
                end do
                if (limit_omitted_weight == 1) then
                    weight_target_reached = .not. any(cumulative_weights*100.0_real32+dabs(max_omitted_percent) <= 100.0_real32)
                    if (weight_target_reached) exit
                end if
            end do
            if (weight_target_reached) exit
        end do
        deallocate(batch_amplitudes,batch_row_active,cumulative_weights,batch_level_indices)
    end subroutine transform_asf_to_ls

    recursive subroutine transform_ls_row(ls_csf_index,parity_reference_position,retained_csf_mask,batch_level_indices, &
        first_csf_index,last_csf_index,ls_amplitudes,row_matches_parity)
        ! Module dependencies
        use eigenstate_expansions, only: csf_mixing_coefficients
        use orbital_csf_basis, only: csf_count
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use, intrinsic :: iso_fortran_env, only: int64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: ls_csf_index, parity_reference_position, first_csf_index, last_csf_index
        integer, intent(in) :: retained_csf_mask(:), batch_level_indices(:)
        real(real64), intent(out) :: ls_amplitudes(:)
        logical, intent(out) :: row_matches_parity

        ! Local declarations
        integer :: jj_csf_index, selection_index, reference_parity_sign
        integer(int64) :: level_mixing_offset, mixing_column_stride
        real(real64) :: transformation_coefficient

        ls_amplitudes = 0.0_real64
        reference_parity_sign = csf_parity_code(first_csf_index+parity_reference_position-1)
        row_matches_parity = (asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity == "+" .and. reference_parity_sign == 1) .or. &
            (asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity == "-" .and. reference_parity_sign == -1)
        if (.not. row_matches_parity) return
        mixing_column_stride = csf_count
        do jj_csf_index = first_csf_index, last_csf_index
            if (retained_csf_mask(jj_csf_index) /= 1) cycle
            if (asf_set_ls%csf_set_ls%csf(ls_csf_index)%two_j /= csf_total_j_code(jj_csf_index)-1) cycle
            transformation_coefficient = ls_jj_csf_overlap(jj_csf_index,ls_csf_index)
            do selection_index = 1,size(batch_level_indices)
                level_mixing_offset = (batch_level_indices(selection_index)-1)*mixing_column_stride
                ls_amplitudes(selection_index) = ls_amplitudes(selection_index)+csf_mixing_coefficients(jj_csf_index+ &
                    level_mixing_offset)*transformation_coefficient
            end do
        end do
    end subroutine transform_ls_row

    ! Expands an atomic state functions from the same block,
    ! which is represented in a jj-coupling CSF basis into a basis
    ! of LS-coupling CSF.
    !
    subroutine transform_asf_to_ls_serial(parity_reference_position,retained_csf_mask,selected_level_count, &
        & symmetry_block_index,selected_global_levels,first_csf_index,     &
        last_csf_index,transformation_output_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32, output_unit
        use, intrinsic :: iso_fortran_env, only: int64
        use eigenstate_expansions,          only: csf_mixing_coefficients
        use selected_level_indices,          only: active_level_indices
        use orbital_csf_basis,           only: csf_count
        use numeric_constants, only: zero
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in) :: parity_reference_position, selected_level_count,symmetry_block_index,transformation_output_mode
        integer, intent(in) :: first_csf_index, last_csf_index
        integer, intent(in) :: retained_csf_mask(:)
        integer, intent(in) :: selected_global_levels(max_symmetry_blocks, max_selected_levels)
        integer      :: jj_csf_index, selection_index, level_index, ls_csf_index, cached_jj_position, cached_ls_csf_index
        integer      :: weight_target_reached, cache_status
        real(real64) :: transformation_coefficient
        real(real64) :: ls_amplitudes(max_selected_levels)
        real(real64) :: cumulative_weights(max_selected_levels)
        integer(int64) :: level_mixing_offset, csf_count_int64
        cumulative_weights = zero
        csf_count_int64 = csf_count
        if (transformation_output_mode /= 0) call check_transformation_block(transformation_output_mode, &
            symmetry_block_index, retained_csf_mask(first_csf_index:last_csf_index))
        do ls_csf_index = 1, asf_set_ls%csf_set_ls%ls_csf_count
            if (mod(ls_csf_index,2000) == 0) write (output_unit,"(A,I0)") "  ls_csf_index = ",ls_csf_index
            if ((asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity == "+"       &
                ! states
                ! .and.  ISPAR(iw1) == 1)  .or.                              &
                .and.  csf_parity_code(first_csf_index+parity_reference_position-1) == 1)  .or.                     &
                (asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity  == "-"       &
                ! .and.  ISPAR(iw1) == -1)) then
                .and.  csf_parity_code(first_csf_index+parity_reference_position-1) == -1)) then
                ls_amplitudes = zero
                do jj_csf_index = first_csf_index, last_csf_index
                    if(retained_csf_mask(jj_csf_index) == 1 .and.                        &
                        (asf_set_ls%csf_set_ls%csf(ls_csf_index)%two_j ==       &
                        csf_total_j_code(jj_csf_index)-1)) then
                        if(transformation_output_mode <= 1)                                       &
                            transformation_coefficient = ls_jj_csf_overlap(jj_csf_index,ls_csf_index)
                        if(transformation_output_mode == 1) write(transformation_cache_unit)                             &
                            jj_csf_index-first_csf_index+1,ls_csf_index,transformation_coefficient
                        if(transformation_output_mode == 2) then
                            read(transformation_cache_unit, iostat=cache_status) cached_jj_position, cached_ls_csf_index, &
                                transformation_coefficient
                            if (cache_status /= 0) error stop "Incomplete JJ2LSJ transformation cache"
                            if (cached_jj_position /= jj_csf_index-first_csf_index+1 .or. cached_ls_csf_index /= ls_csf_index) &
                                error stop "Unexpected coefficient indices in JJ2LSJ transformation cache"
                        end if
                        do selection_index = 1,selected_level_count
                            level_index = selected_global_levels(symmetry_block_index,selection_index)
                            level_mixing_offset = (level_index-1)*csf_count_int64
                            ls_amplitudes(selection_index) =                                         &
                                ls_amplitudes(selection_index)+csf_mixing_coefficients(jj_csf_index+level_mixing_offset)* &
                                    transformation_coefficient
                        end do
                    end if
                end do
                weight_target_reached = 1
                do selection_index = 1,selected_level_count
                    level_index = selected_global_levels(symmetry_block_index,selection_index)
                    cumulative_weights(selection_index) = ls_amplitudes(selection_index)*ls_amplitudes(selection_index) + &
                        cumulative_weights(selection_index)
                    asf_set_ls%asf(level_index)%eigenvector(ls_csf_index) = ls_amplitudes(selection_index)
                    asf_set_ls%asf(level_index)%level_number = active_level_indices(level_index)
                    if((cumulative_weights(selection_index)*100.0_real32+dabs(max_omitted_percent)) <= 100.0_real32) &
                        weight_target_reached = 0
                end do
                if (limit_omitted_weight == 1 .and. weight_target_reached == 1) exit
            end if
        end do
        return
    end subroutine transform_asf_to_ls_serial

    subroutine check_transformation_block(transformation_output_mode, symmetry_block_index, retained_block_csf_mask)
        integer, intent(in) :: transformation_output_mode, symmetry_block_index, retained_block_csf_mask(:)
        integer :: cache_read_status, cached_block_index
        integer, allocatable :: cached_csf_mask(:)

        if (transformation_output_mode == 1) then
            write(transformation_cache_unit) symmetry_block_index, retained_block_csf_mask
        else
            allocate(cached_csf_mask(size(retained_block_csf_mask)))
            read(transformation_cache_unit, iostat=cache_read_status) cached_block_index, cached_csf_mask
            if (cache_read_status /= 0) error stop "Incomplete JJ2LSJ transformation block"
            if (cached_block_index /= symmetry_block_index .or. any(cached_csf_mask /= retained_block_csf_mask)) &
                error stop "Selected blocks or retained CSFs differ from the JJ2LSJ transformation cache"
        end if
    end subroutine check_transformation_block

    !     Returns the value of the LS-jj transformation matrix for a given *
    !     set of quantum numbers form an array LS_jj_*_*.
    !
    !     Note that all (generalized) angular momentum quantum numbers
    !     except for l_shell are supplied as twice the physical value.
    !
    recursive function ls_jj_recoupling_coefficient(l_shell, subshell_occupation, ls_term_index, two_ls_quasispin, &
        & two_ls_term_l, two_ls_term_s, two_ls_term_j, lower_partner_orbital_two_j, lower_j_partner_occupation, &
        & lower_j_partner_two_quasispin, lower_j_partner_two_term_j, upper_partner_orbital_two_j, &
        & upper_j_partner_two_quasispin, upper_j_partner_two_term_j) result(coefficient_value)
        ! Module dependencies
        use numeric_constants,          only: zero, one
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: l_shell, subshell_occupation, ls_term_index, two_ls_quasispin, two_ls_term_l, two_ls_term_s, &
            two_ls_term_j
        integer, intent(in) :: lower_partner_orbital_two_j, lower_j_partner_occupation
        integer, intent(in) :: lower_j_partner_two_quasispin, lower_j_partner_two_term_j
        integer, intent(in) :: upper_partner_orbital_two_j, upper_j_partner_two_quasispin, upper_j_partner_two_term_j
        real(real64) :: coefficient_value

        ! Local declarations
        integer      :: effective_occupation, lower_effective_occupation, upper_effective_occupation, particle_hole_phase
        coefficient_value = zero; particle_hole_phase = one
        if (lower_partner_orbital_two_j < upper_partner_orbital_two_j .or. lower_partner_orbital_two_j == &
            & upper_partner_orbital_two_j)  then
            if (l_shell > 0 .and. subshell_occupation > 2*l_shell +1)  then
                effective_occupation = 4*l_shell + 2 - subshell_occupation;   lower_effective_occupation = &
                    lower_partner_orbital_two_j + 1 - lower_j_partner_occupation
                upper_effective_occupation = upper_partner_orbital_two_j + 1 - subshell_occupation + lower_j_partner_occupation
                if (mod(2*l_shell+1-two_ls_quasispin -((lower_partner_orbital_two_j+1)/2-lower_j_partner_two_quasispin)         &
                    -((upper_partner_orbital_two_j+1)/2-upper_j_partner_two_quasispin),4) /= 0) particle_hole_phase = &
                        - particle_hole_phase
            else
                effective_occupation = subshell_occupation;   lower_effective_occupation = lower_j_partner_occupation; &
                    upper_effective_occupation = subshell_occupation - lower_j_partner_occupation
            end if
            if (effective_occupation == 1  .or.  effective_occupation == 0)  then
                if (effective_occupation == 0 .and. lower_effective_occupation == 0 .and. upper_effective_occupation == 0) then
                    coefficient_value = one
                else if (lower_effective_occupation == 1 .and. upper_effective_occupation == 0 .and. &
                    two_ls_term_j == lower_j_partner_two_term_j) then
                    coefficient_value = one
                else if (lower_effective_occupation == 0 .and. upper_effective_occupation == 1 .and. &
                    two_ls_term_j == upper_j_partner_two_term_j) then
                    coefficient_value = one
                else
                    coefficient_value = zero
                end if
            else if (effective_occupation == 2)  then
                if (two_ls_term_j > lower_j_partner_two_term_j + upper_j_partner_two_term_j  .or.  two_ls_term_j < &
                    & abs(lower_j_partner_two_term_j - upper_j_partner_two_term_j)) then
                    coefficient_value = zero
                else
                    if (lower_effective_occupation == 2 .and. upper_effective_occupation == 0) then
                        coefficient_value = single_partner_ls_jj_coefficient(l_shell,two_ls_term_l,two_ls_term_s,two_ls_term_j, &
                            & lower_partner_orbital_two_j,lower_partner_orbital_two_j)
                    else if (lower_effective_occupation == 1 .and. upper_effective_occupation == 1) then
                        coefficient_value = single_partner_ls_jj_coefficient(l_shell,two_ls_term_l,two_ls_term_s,two_ls_term_j, &
                            & lower_partner_orbital_two_j,upper_partner_orbital_two_j)
                    else if (lower_effective_occupation == 0 .and. upper_effective_occupation == 2) then
                        coefficient_value = single_partner_ls_jj_coefficient(l_shell,two_ls_term_l,two_ls_term_s,two_ls_term_j, &
                            & upper_partner_orbital_two_j,upper_partner_orbital_two_j)
                    end if
                end if
            else if (l_shell==1 .or. l_shell==2 .or. l_shell==3)  then
                coefficient_value = lookup_ls_jj_subshell_coefficient(l_shell,effective_occupation,ls_term_index, &
                    two_ls_quasispin,two_ls_term_l,two_ls_term_s, &
                    & two_ls_term_j,lower_effective_occupation,lower_j_partner_two_quasispin,lower_j_partner_two_term_j, &
                        upper_j_partner_two_quasispin, &
                        & upper_j_partner_two_term_j)
            end if
        else if (two_ls_term_l == 0) then
            ! The single j=1/2 partner carries the full electron occupation.
            if (two_ls_term_s == two_ls_term_j) then
                if (lower_partner_orbital_two_j == 1 .and. lower_j_partner_occupation == subshell_occupation) &
                    coefficient_value = one
                if (upper_partner_orbital_two_j == 1 .and. lower_j_partner_occupation == 0) coefficient_value = one
            end if
        else
            stop "ls_jj_recoupling_coefficient: program stop A."
        end if
        coefficient_value = particle_hole_phase * coefficient_value
    end function ls_jj_recoupling_coefficient

    !     Returns the value of the LS-jj transformation matrix
    !                                                (l^2 LSJ| j_1 j_2 J). *
    !
    !     Note that all (generalized) angular momentum quantum numbers
    !     except for l must be given as twice the original numbers, i.e.
    !     for the quantum numbers L, S, J, jm_shell, jp_shell.
    !
    recursive function single_partner_ls_jj_coefficient(l_shell,two_term_l,two_term_s,two_term_j,first_orbital_two_j, &
        second_orbital_two_j)   result(coefficient_value)
        ! Module dependencies
        use numeric_constants,          only: zero, one
        use wigner_9j, only: wigner_9j_value
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: l_shell, two_term_l, two_term_s, two_term_j, first_orbital_two_j, second_orbital_two_j
        real(real64)        :: coefficient_value

        ! Local declarations
        integer      :: triangles_allowed
        real(real64) :: wigner_9j_coefficient
        coefficient_value = zero
        if (mod(two_term_l+two_term_s,4) /= 0)  then
            coefficient_value = zero
        else if (mod(two_term_l+two_term_s+two_term_j,2) /= 0)  then
            coefficient_value = zero
        else if (mod(first_orbital_two_j+second_orbital_two_j+two_term_j,2) /= 0)  then
            coefficient_value = zero
        else
            if (first_orbital_two_j == second_orbital_two_j) then
                if (mod(two_term_j,4) /= 0)  then
                    coefficient_value = zero
                else
                    coefficient_value = (first_orbital_two_j+one) * sqrt((two_term_l+one) * (two_term_s+one))
                end if
            else
                coefficient_value = sqrt(2*(two_term_l+one)*(two_term_s+one)*(first_orbital_two_j+one)*(second_orbital_two_j+one))
            end if
            call wigner_9j_value(2*l_shell,2*l_shell,two_term_l,1,1,two_term_s,first_orbital_two_j,second_orbital_two_j, &
                two_term_j, &
                1,triangles_allowed,wigner_9j_coefficient)
            if (triangles_allowed /= 0)  then
                call wigner_9j_value(2*l_shell,2*l_shell,two_term_l,1,1,two_term_s,first_orbital_two_j,second_orbital_two_j, &
                    two_term_j,&
                    0,triangles_allowed,wigner_9j_coefficient)
                coefficient_value = coefficient_value * wigner_9j_coefficient
            end if
        end if
    end function single_partner_ls_jj_coefficient

    !     Returns the value of the LS-jj transformation matrix for a given *
    !     set of quantum numbers.
    !
    !     Note that all (generalized) angular momentum quantum numbers
    !     except for l must be given as twice the original numbers, i.e.
    !     for the quantum numbers Q, L, S, J, Qm, Jm, Qp, Jp.
    !
    recursive function lookup_ls_jj_subshell_coefficient(l_shell,subshell_occupation,ls_term_index,two_ls_quasispin,two_ls_term_l, &
        & two_ls_term_s,two_ls_term_j,lower_j_partner_occupation,lower_j_partner_two_quasispin,lower_j_partner_two_term_j, &
            & upper_j_partner_two_quasispin,upper_j_partner_two_term_j)  result(coefficient_value)
        ! Module dependencies
        use ls_jj_subshell_terms, only: ls_jj_number_d10, ls_jj_number_d3, ls_jj_number_d4, ls_jj_number_d5, ls_jj_number_d6, &
            & ls_jj_number_d7, ls_jj_number_d8, ls_jj_number_d9, ls_jj_number_f3, ls_jj_number_f4, ls_jj_number_f5, &
            & ls_jj_number_f6, ls_jj_number_f7, ls_jj_number_p3, ls_jj_number_p4, ls_jj_number_p5, ls_jj_number_p6
        use ls_jj_coefficients_low_j, only: ls_jj_d_10, ls_jj_d_3, ls_jj_d_4, ls_jj_d_5, ls_jj_d_6, ls_jj_d_7, ls_jj_d_8, &
            & ls_jj_d_9, ls_jj_f_3, ls_jj_f_4, ls_jj_f_5, ls_jj_number_d10, ls_jj_number_d3, ls_jj_number_d4, &
            & ls_jj_number_d5, ls_jj_number_d6, ls_jj_number_d7, ls_jj_number_d8, ls_jj_number_d9, ls_jj_number_f3, &
            & ls_jj_number_f4, ls_jj_number_f5, ls_jj_number_f6, ls_jj_number_f7, ls_jj_number_p3, ls_jj_number_p4, &
            & ls_jj_number_p5, ls_jj_number_p6, ls_jj_p_3, ls_jj_p_4, ls_jj_p_5, ls_jj_p_6
        use ls_jj_coefficients_f6, only: ls_jj_f_6, ls_jj_number_d10, ls_jj_number_d3, ls_jj_number_d4, ls_jj_number_d5, &
            & ls_jj_number_d6, ls_jj_number_d7, ls_jj_number_d8, ls_jj_number_d9, ls_jj_number_f3, ls_jj_number_f4, &
            & ls_jj_number_f5, ls_jj_number_f6, ls_jj_number_f7, ls_jj_number_p3, ls_jj_number_p4, ls_jj_number_p5, &
            & ls_jj_number_p6
        use ls_jj_coefficients_f7, only: ls_jj_f_7, ls_jj_number_d10, ls_jj_number_d3, ls_jj_number_d4, ls_jj_number_d5, &
            & ls_jj_number_d6, ls_jj_number_d7, ls_jj_number_d8, ls_jj_number_d9, ls_jj_number_f3, ls_jj_number_f4, &
            & ls_jj_number_f5, ls_jj_number_f6, ls_jj_number_f7, ls_jj_number_p3, ls_jj_number_p4, ls_jj_number_p5, &
            & ls_jj_number_p6
        use numeric_constants,          only: zero, one
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: l_shell, subshell_occupation, ls_term_index, two_ls_quasispin, two_ls_term_l, two_ls_term_s, &
            two_ls_term_j, &
            & lower_j_partner_occupation, lower_j_partner_two_quasispin, lower_j_partner_two_term_j, &
                & upper_j_partner_two_quasispin, upper_j_partner_two_term_j
        real(real64)        :: coefficient_value

        ! Local declarations
        integer :: table_entry_index
        coefficient_value = zero
        if (l_shell == 0) then
        else if (l_shell == 1) then
            select case(subshell_occupation)
            case(3)
                ! Use data from the array LS_jj_p_3
                do  table_entry_index = 1,ls_jj_number_p3
                    if(ls_term_index  ==ls_jj_p_3(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_p_3(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_p_3(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_p_3(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_p_3(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_p_3(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_p_3(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_p_3(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_p_3(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_p_3(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_p_3(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_p_3(table_entry_index)%ratio_numerator/ls_jj_p_3(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(4)
                ! Use data from the array LS_jj_p_4
                do  table_entry_index = 1,ls_jj_number_p4
                    if(ls_term_index  ==ls_jj_p_4(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_p_4(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_p_4(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_p_4(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_p_4(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_p_4(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_p_4(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_p_4(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_p_4(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_p_4(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_p_4(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_p_4(table_entry_index)%ratio_numerator/ls_jj_p_4(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(5)
                ! Use data from the array LS_jj_p_5
                do  table_entry_index = 1,ls_jj_number_p5
                    if(ls_term_index  ==ls_jj_p_5(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_p_5(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_p_5(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_p_5(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_p_5(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_p_5(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_p_5(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_p_5(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_p_5(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_p_5(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_p_5(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_p_5(table_entry_index)%ratio_numerator/ls_jj_p_5(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(6)
                ! Use data from the array LS_jj_p_6
                do  table_entry_index = 1,ls_jj_number_p6
                    if(ls_term_index  ==ls_jj_p_6(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_p_6(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_p_6(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_p_6(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_p_6(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_p_6(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_p_6(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_p_6(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_p_6(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_p_6(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_p_6(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_p_6(table_entry_index)%ratio_numerator/ls_jj_p_6(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case default
                stop "lookup_ls_jj_subshell_coefficient: program stop A."
            end select
        else if (l_shell == 2) then
            select case(subshell_occupation)
            case(3)
                ! Use data from the array LS_jj_d_3
                do  table_entry_index = 1,ls_jj_number_d3
                    if(ls_term_index  ==ls_jj_d_3(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_3(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_3(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_3(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_3(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_3(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_3(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_3(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_3(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_3(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_3(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_3(table_entry_index)%ratio_numerator/ls_jj_d_3(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(4)
                ! Use data from the array LS_jj_d_4
                do  table_entry_index = 1,ls_jj_number_d4
                    if(ls_term_index  ==ls_jj_d_4(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_4(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_4(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_4(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_4(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_4(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_4(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_4(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_4(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_4(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_4(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_4(table_entry_index)%ratio_numerator/ls_jj_d_4(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(5)
                ! Use data from the array LS_jj_d_5
                do  table_entry_index = 1,ls_jj_number_d5
                    if(ls_term_index  ==ls_jj_d_5(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_5(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_5(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_5(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_5(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_5(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_5(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_5(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_5(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_5(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_5(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_5(table_entry_index)%ratio_numerator/ls_jj_d_5(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(6)
                ! Use data from the array LS_jj_d_6
                do  table_entry_index = 1,ls_jj_number_d6
                    if(ls_term_index  ==ls_jj_d_6(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_6(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_6(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_6(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_6(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_6(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_6(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_6(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_6(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_6(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_6(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_6(table_entry_index)%ratio_numerator/ls_jj_d_6(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(7)
                ! Use data from the array LS_jj_d_7
                do  table_entry_index = 1,ls_jj_number_d7
                    if(ls_term_index  ==ls_jj_d_7(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_7(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_7(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_7(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_7(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_7(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_7(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_7(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_7(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_7(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_7(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_7(table_entry_index)%ratio_numerator/ls_jj_d_7(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(8)
                ! Use data from the array LS_jj_d_8
                do  table_entry_index = 1,ls_jj_number_d8
                    if(ls_term_index  ==ls_jj_d_8(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_8(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_8(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_8(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_8(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_8(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_8(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_8(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_8(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_8(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_8(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_8(table_entry_index)%ratio_numerator/ls_jj_d_8(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(9)
                ! Use data from the array LS_jj_d_9
                do  table_entry_index = 1,ls_jj_number_d9
                    if(ls_term_index  ==ls_jj_d_9(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_d_9(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_d_9(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_d_9(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_d_9(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_d_9(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_d_9(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_d_9(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_d_9(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_d_9(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_d_9(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_9(table_entry_index)%ratio_numerator/ls_jj_d_9(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(10)
                ! Use data from the array LS_jj_d_10
                do  table_entry_index = 1,ls_jj_number_d10
                    if(ls_term_index ==ls_jj_d_10(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin ==ls_jj_d_10(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l ==ls_jj_d_10(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s ==ls_jj_d_10(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j ==ls_jj_d_10(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation==ls_jj_d_10(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin==ls_jj_d_10(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j==ls_jj_d_10(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin==ls_jj_d_10(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j==ls_jj_d_10(table_entry_index)%upper_term_two_j) then
                        coefficient_value= ls_jj_d_10(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_d_10(table_entry_index)%ratio_numerator/ls_jj_d_10(table_entry_index) &
                                %ratio_denominator )
                        return
                    end if
                end do
            case default
                stop "lookup_ls_jj_subshell_coefficient: program stop B."
            end select
        else if (l_shell == 3) then
            select case(subshell_occupation)
            case(3)
                ! Use data from the array LS_jj_f_3
                do  table_entry_index = 1,ls_jj_number_f3
                    if(ls_term_index  ==ls_jj_f_3(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_f_3(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_f_3(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_f_3(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_f_3(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_f_3(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_f_3(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_f_3(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_f_3(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_f_3(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_f_3(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_f_3(table_entry_index)%ratio_numerator/ls_jj_f_3(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(4)
                ! Use data from the array LS_jj_f_4
                do  table_entry_index = 1,ls_jj_number_f4
                    if(ls_term_index  ==ls_jj_f_4(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_f_4(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_f_4(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_f_4(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_f_4(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_f_4(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_f_4(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_f_4(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_f_4(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_f_4(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_f_4(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_f_4(table_entry_index)%ratio_numerator/ls_jj_f_4(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(5)
                ! Use data from the array LS_jj_f_5
                do  table_entry_index = 1,ls_jj_number_f5
                    if(ls_term_index  ==ls_jj_f_5(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_f_5(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_f_5(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_f_5(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_f_5(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_f_5(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_f_5(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_f_5(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_f_5(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_f_5(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_f_5(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_f_5(table_entry_index)%ratio_numerator/ls_jj_f_5(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(6)
                ! Use data from the array LS_jj_f_6
                do  table_entry_index = 1,ls_jj_number_f6
                    if(ls_term_index  ==ls_jj_f_6(table_entry_index)%ls_term_index  .and. &
                        two_ls_quasispin  ==ls_jj_f_6(table_entry_index)%ls_two_quasispin  .and. &
                        two_ls_term_l  ==ls_jj_f_6(table_entry_index)%ls_two_l  .and. &
                            two_ls_term_s  ==ls_jj_f_6(table_entry_index)%ls_two_s  .and. &
                        two_ls_term_j  ==ls_jj_f_6(table_entry_index)%ls_two_j  .and. &
                            lower_j_partner_occupation ==ls_jj_f_6(table_entry_index)%lower_j_occupation .and. &
                        lower_j_partner_two_quasispin ==ls_jj_f_6(table_entry_index)%lower_two_quasispin .and. &
                            lower_j_partner_two_term_j ==ls_jj_f_6(table_entry_index)%lower_term_two_j .and. &
                        upper_j_partner_two_quasispin ==ls_jj_f_6(table_entry_index)%upper_two_quasispin .and. &
                            upper_j_partner_two_term_j ==ls_jj_f_6(table_entry_index)%upper_term_two_j) then
                        coefficient_value = ls_jj_f_6(table_entry_index)%coefficient_prefactor * &
                            sqrt( one*ls_jj_f_6(table_entry_index)%ratio_numerator/ls_jj_f_6(table_entry_index)%ratio_denominator )
                        return
                    end if
                end do
            case(7)
                ! Use data from the array LS_jj_f_7
                do  table_entry_index = 1, ls_jj_number_f7, 1
                    if (ls_term_index == ls_jj_f_7(table_entry_index)%ls_term_index) then
                        if(two_ls_quasispin == ls_jj_f_7(table_entry_index)%ls_two_quasispin) then
                            if(two_ls_term_l == ls_jj_f_7(table_entry_index)%ls_two_l) then
                                if(two_ls_term_s == ls_jj_f_7(table_entry_index)%ls_two_s) then
                                    if(two_ls_term_j == ls_jj_f_7(table_entry_index)%ls_two_j) then
                                        if(lower_j_partner_occupation == ls_jj_f_7(table_entry_index)%lower_j_occupation) then
                                            if(lower_j_partner_two_quasispin == ls_jj_f_7(table_entry_index) &
                                                %lower_two_quasispin .and. &
                                                lower_j_partner_two_term_j == ls_jj_f_7(table_entry_index)%lower_term_two_j .and. &
                                                upper_j_partner_two_quasispin == ls_jj_f_7(table_entry_index) &
                                                    %upper_two_quasispin .and. &
                                                upper_j_partner_two_term_j == ls_jj_f_7(table_entry_index)%upper_term_two_j) then
                                                coefficient_value = one * ls_jj_f_7(table_entry_index)%coefficient_prefactor  * &
                                                    dsqrt(one*ls_jj_f_7(table_entry_index)%ratio_numerator)/ &
                                                    dsqrt(one*ls_jj_f_7(table_entry_index)%ratio_denominator )
                                                return
                                            end if
                                        end if
                                    end if
                                end if
                            end if
                        end if
                    end if
                end do
            case default
                stop "lookup_ls_jj_subshell_coefficient: program stop C."
            end select
        else
            stop "lookup_ls_jj_subshell_coefficient: program stop D."
        end if
    end function lookup_ls_jj_subshell_coefficient

    !     Dellocates the storage of asf_set_LS.
    !
    subroutine release_ls_expansion(expansion)
        ! Module dependencies
        use selected_level_indices,             only: active_level_count
        use csf_quantum_queries, only: csf_total_j_code
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        type(asf_basis_ls), intent(inout) :: expansion
        integer :: ls_csf_index
        integer :: level_index
        deallocate(expansion%csf_set_ls%shell)
        deallocate(expansion%csf_set_ls%parent)
        do ls_csf_index = 1, expansion%csf_set_ls%ls_csf_count, 1
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%occupation)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%seniority)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%w)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%shell_two_l)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%shell_two_s)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%intermediate_two_l)
            deallocate(expansion%csf_set_ls%csf(ls_csf_index)%intermediate_two_s)
        end do
        deallocate(expansion%csf_set_ls%csf)
        do level_index = 1, active_level_count
            deallocate(expansion%asf(level_index)%eigenvector)
        end do
        deallocate(expansion%asf)
    end subroutine release_ls_expansion

    !     The spectroscopic notation of a shell in LS coupling is returned.*
    !
    subroutine format_ls_csf(csf_index,shell_index,shell_term_label, intermediate_term_label)
        ! Module dependencies
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)           :: csf_index,shell_index
        character(len=4), intent(out) :: shell_term_label, intermediate_term_label
        integer          :: formatted_length
        character(len=1) :: spin_multiplicity_text, term_suffix
        character(len=4) :: formatted_number
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text = formatted_number(1:formatted_length)
        if (asf_set_ls%csf_set_ls%shell(shell_index)%l < 3)    then
            call                                                         &
                format_half_integer(2*asf_set_ls%csf_set_ls%csf(csf_index)%seniority(shell_index),&
                formatted_number,formatted_length)
            term_suffix = formatted_number(1:formatted_length)
        else
            call                                                         &
                format_half_integer(2*asf_set_ls%csf_set_ls%csf(csf_index)%w(shell_index),&
                formatted_number,formatted_length)
            term_suffix = formatted_number(1:formatted_length)
        end if
        shell_term_label = spin_multiplicity_text //                                         &
            term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_l(shell_index)/2)&
            //term_suffix
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text =  formatted_number(1:formatted_length)
        intermediate_term_label = spin_multiplicity_text //                                        &
            term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_l(shell_index)/2)
    end subroutine format_ls_csf

    !     The spectroscopic notation of a shell in LS coupling is returned.*
    !
    subroutine format_ls_csf_label(csf_index,shell_index,shell_term_label,intermediate_term_label)
        ! Module dependencies
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)           :: csf_index,shell_index
        character(len=4), intent(out) :: shell_term_label, intermediate_term_label
        integer          :: formatted_length, term_index, shell_two_l, shell_two_s, seniority
        character(len=1) :: spin_multiplicity_text, term_suffix
        character(len=4) :: formatted_number
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text = formatted_number(1:formatted_length)
        ! 2024
        if (asf_set_ls%csf_set_ls%shell(shell_index)%l == 2)    then
            if (d_shell_label_convention == 0) then
                call                                                       &
                    format_half_integer(2*asf_set_ls%csf_set_ls%csf(csf_index)% &
                    seniority(shell_index),formatted_number,formatted_length)
                term_suffix = formatted_number(1:formatted_length)
            else
                shell_two_s=asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_s(shell_index)
                shell_two_l=asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_l(shell_index)
                seniority=asf_set_ls%csf_set_ls%csf(csf_index)%seniority(shell_index)
                if(shell_two_s+1 == 1) then
                    if(shell_two_l == 0) then
                        ! 1S
                        if(seniority == 0) then
                            term_index = 1
                        else if(seniority == 4) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 1S."
                        end if
                    else if(shell_two_l == 4) then
                        ! 1D
                        if(seniority == 2) then
                            term_index = 1
                        else if(seniority == 4) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 1D."
                        end if
                    else if(shell_two_l == 8) then
                        ! 1G
                        if(seniority == 2) then
                            term_index = 1
                        else if(seniority == 4) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 1G."
                        end if
                    else
                        term_index = 0
                    end if
                else if(shell_two_s+1 == 2) then
                    if(shell_two_l == 4) then
                        ! 2D
                        if(seniority == 1) then
                            term_index = 1
                        else if(seniority == 3) then
                            term_index = 2
                        else if(seniority == 5) then
                            term_index = 3
                        else
                            stop "format_ls_csf_label(): program stop 2D."
                        end if
                    else if(shell_two_l == 6) then
                        ! 2F
                        if(seniority == 3) then
                            term_index = 1
                        else if(seniority == 5) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 2F."
                        end if
                    else if(shell_two_l == 8) then
                        ! 2G
                        if(seniority == 3) then
                            term_index = 1
                        else if(seniority == 5) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 2G."
                        end if
                    else
                        term_index = 0
                    end if
                else if(shell_two_s+1 == 3) then
                    if(shell_two_l == 2) then
                        ! 3P
                        if(seniority == 2) then
                            term_index = 1
                        else if(seniority == 4) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 3P."
                        end if
                    else if(shell_two_l == 6) then
                        ! 3F
                        if(seniority == 2) then
                            term_index = 1
                        else if(seniority == 4) then
                            term_index = 2
                        else
                            stop "format_ls_csf_label(): program stop 3F."
                        end if
                    else
                        term_index = 0
                    end if
                else
                    term_index = 0
                end if
                call format_half_integer(2*term_index,formatted_number,formatted_length)
                term_suffix = formatted_number(1:formatted_length)
            end if
        else if (asf_set_ls%csf_set_ls%shell(shell_index)%l < 3)    then
            if (d_shell_label_convention == 0) then
                call                                                       &
                    format_half_integer(2*asf_set_ls%csf_set_ls%csf(csf_index)% &
                    seniority(shell_index),formatted_number,formatted_length)
                term_suffix = formatted_number(1:formatted_length)
            else
                term_index = asf_set_ls%csf_set_ls%csf(csf_index)%w(shell_index)
                call format_half_integer(2*term_index,formatted_number,formatted_length)
                term_suffix = formatted_number(1:formatted_length)
            end if
        else
            term_index = asf_set_ls%csf_set_ls%csf(csf_index)%w(shell_index)
            call format_half_integer(2*term_index, formatted_number,formatted_length)
            term_suffix = formatted_number(1:formatted_length)
        end if
        if(asf_set_ls%csf_set_ls%shell(shell_index)%l < 2) then
            shell_term_label = spin_multiplicity_text //                                      &
                term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%              &
                shell_two_l(shell_index)/2)
        else if(asf_set_ls%csf_set_ls%shell(shell_index)%l == 3        &
            .and. term_index == 0) then
            shell_term_label = spin_multiplicity_text //                                      &
                term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%              &
                shell_two_l(shell_index)/2)
        else if(d_shell_label_convention == 1 .and. term_index == 0) then
            shell_term_label = spin_multiplicity_text //                                      &
                term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%              &
                shell_two_l(shell_index)/2)
        else
            if(term_index == 10) then
                shell_term_label = spin_multiplicity_text //                                   &
                    term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_l(    &
                    shell_index)/2)//"A"
            else
                shell_term_label = spin_multiplicity_text //                                   &
                    term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_l(    &
                    shell_index)/2)//term_suffix
            end if
        end if
        ! 2024 end
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text =  formatted_number(1:formatted_length)
        intermediate_term_label = spin_multiplicity_text //                                        &
            term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_l(shell_index)/2)
    end subroutine format_ls_csf_label

    subroutine select_ls_transition_labels
        use orbital_csf_basis, only: csf_count, orbital_count
        use csf_quantum_queries, only: csf_cumulative_coupling
        implicit none (type, external)
        integer :: csf_index, orbital_index

        do csf_index = 1, csf_count
            do orbital_index = 1, orbital_count
                jj_intermediate_two_j(orbital_index,csf_index) = csf_cumulative_coupling(orbital_index,csf_index) - 1
            end do
        end do
    end subroutine  select_ls_transition_labels

    !     This procedure returns all allowed subshell terms (l,w,Q,L,S)
    !     for given l^N, N = 0, 1, 2 or 3.
    !
    subroutine enumerate_ls_subshell_terms(l_shell,subshell_occupation,allowed_terms,allowed_term_count)
        ! Module dependencies
        use ls_jj_subshell_terms, only: subshell_term_ls, term_ls_d, term_ls_f, term_ls_g1, term_ls_g2, term_ls_h1, term_ls_h2, &
            & term_ls_i1, term_ls_i2, term_ls_k1, term_ls_k2, term_ls_l1, term_ls_l2, &
            & term_ls_p, term_ls_s
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)                                 :: l_shell, subshell_occupation
        type(subshell_term_ls), intent(out) :: allowed_terms(120)
        integer, intent(out)                                :: allowed_term_count
        integer :: two_quasispin_projection, term_table_index, selected_term_count
        two_quasispin_projection = subshell_occupation - 2* l_shell - 1;  selected_term_count = 0
        select case (l_shell)
        case (0)
            do term_table_index = 1,2
                if (mod(two_quasispin_projection + term_ls_s(term_table_index)%subshell_two_quasispin,2) == 0) then
                    if (abs(two_quasispin_projection) <= term_ls_s(term_table_index)%subshell_two_quasispin) then
                        selected_term_count = selected_term_count + 1
                        allowed_terms(selected_term_count)%subshell_l  = term_ls_s(term_table_index)%subshell_l
                        allowed_terms(selected_term_count)%term_index        = term_ls_s(term_table_index)%term_index
                        allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_s(term_table_index)% &
                            subshell_two_quasispin
                        allowed_terms(selected_term_count)%subshell_two_l       = term_ls_s(term_table_index)%subshell_two_l
                        allowed_terms(selected_term_count)%subshell_two_s        = term_ls_s(term_table_index)%subshell_two_s
                    end if
                end if
            end do
        case (1)
            do term_table_index = 1,6
                if (mod(two_quasispin_projection + term_ls_p(term_table_index)%subshell_two_quasispin,2) == 0) then
                    if (abs(two_quasispin_projection) <= term_ls_p(term_table_index)%subshell_two_quasispin) then
                        selected_term_count = selected_term_count + 1
                        allowed_terms(selected_term_count)%subshell_l  = term_ls_p(term_table_index)%subshell_l
                        allowed_terms(selected_term_count)%term_index        = term_ls_p(term_table_index)%term_index
                        allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_p(term_table_index)% &
                            subshell_two_quasispin
                        allowed_terms(selected_term_count)%subshell_two_l       = term_ls_p(term_table_index)%subshell_two_l
                        allowed_terms(selected_term_count)%subshell_two_s        = term_ls_p(term_table_index)%subshell_two_s
                    end if
                end if
            end do
        case (2)
            do term_table_index = 1,32
                if (mod(two_quasispin_projection + term_ls_d(term_table_index)%subshell_two_quasispin,2) == 0) then
                    if (abs(two_quasispin_projection) <= term_ls_d(term_table_index)%subshell_two_quasispin) then
                        selected_term_count = selected_term_count + 1
                        allowed_terms(selected_term_count)%subshell_l  = term_ls_d(term_table_index)%subshell_l
                        allowed_terms(selected_term_count)%term_index        = term_ls_d(term_table_index)%term_index
                        allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_d(term_table_index)% &
                            subshell_two_quasispin
                        allowed_terms(selected_term_count)%subshell_two_l       = term_ls_d(term_table_index)%subshell_two_l
                        allowed_terms(selected_term_count)%subshell_two_s        = term_ls_d(term_table_index)%subshell_two_s
                    end if
                end if
            end do
        case (3)
            do term_table_index = 1,238
                if (mod(two_quasispin_projection + term_ls_f(term_table_index)%subshell_two_quasispin,2) == 0) then
                    if (abs(two_quasispin_projection) <= term_ls_f(term_table_index)%subshell_two_quasispin) then
                        selected_term_count = selected_term_count + 1
                        allowed_terms(selected_term_count)%subshell_l  = term_ls_f(term_table_index)%subshell_l
                        allowed_terms(selected_term_count)%term_index        = term_ls_f(term_table_index)%term_index
                        allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_f(term_table_index)% &
                            subshell_two_quasispin
                        allowed_terms(selected_term_count)%subshell_two_l       = term_ls_f(term_table_index)%subshell_two_l
                        allowed_terms(selected_term_count)%subshell_two_s        = term_ls_f(term_table_index)%subshell_two_s
                    end if
                end if
            end do
        case (4)
            select case (subshell_occupation)
            case (1)
                term_table_index = 1;       selected_term_count = 1
                allowed_terms(selected_term_count)%subshell_l  = term_ls_g1(term_table_index)%subshell_l
                allowed_terms(selected_term_count)%term_index        = term_ls_g1(term_table_index)%term_index
                allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_g1(term_table_index)% &
                    subshell_two_quasispin
                allowed_terms(selected_term_count)%subshell_two_l       = term_ls_g1(term_table_index)%subshell_two_l
                allowed_terms(selected_term_count)%subshell_two_s        = term_ls_g1(term_table_index)%subshell_two_s
            case (2)
                do term_table_index = 1,9
                    selected_term_count = selected_term_count + 1
                    allowed_terms(selected_term_count)%subshell_l  = term_ls_g2(term_table_index)%subshell_l
                    allowed_terms(selected_term_count)%term_index        = term_ls_g2(term_table_index)%term_index
                    allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_g2(term_table_index)% &
                        subshell_two_quasispin
                    allowed_terms(selected_term_count)%subshell_two_l       = term_ls_g2(term_table_index)%subshell_two_l
                    allowed_terms(selected_term_count)%subshell_two_s        = term_ls_g2(term_table_index)%subshell_two_s
                end do
            case default
                stop  "enumerate_ls_subshell_terms(): program stop A."
            end select
        case (5)
            select case (subshell_occupation)
            case (1)
                term_table_index = 1;       selected_term_count = 1
                allowed_terms(selected_term_count)%subshell_l  = term_ls_h1(term_table_index)%subshell_l
                allowed_terms(selected_term_count)%term_index        = term_ls_h1(term_table_index)%term_index
                allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_h1(term_table_index)% &
                    subshell_two_quasispin
                allowed_terms(selected_term_count)%subshell_two_l       = term_ls_h1(term_table_index)%subshell_two_l
                allowed_terms(selected_term_count)%subshell_two_s        = term_ls_h1(term_table_index)%subshell_two_s
            case (2)
                do term_table_index = 1,11
                    selected_term_count = selected_term_count + 1
                    allowed_terms(selected_term_count)%subshell_l  = term_ls_h2(term_table_index)%subshell_l
                    allowed_terms(selected_term_count)%term_index        = term_ls_h2(term_table_index)%term_index
                    allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_h2(term_table_index)% &
                        subshell_two_quasispin
                    allowed_terms(selected_term_count)%subshell_two_l       = term_ls_h2(term_table_index)%subshell_two_l
                    allowed_terms(selected_term_count)%subshell_two_s        = term_ls_h2(term_table_index)%subshell_two_s
                end do
            case default
                stop  "enumerate_ls_subshell_terms(): program stop B."
            end select
        case (6)
            select case (subshell_occupation)
            case (1)
                term_table_index = 1;       selected_term_count = 1
                allowed_terms(selected_term_count)%subshell_l  = term_ls_i1(term_table_index)%subshell_l
                allowed_terms(selected_term_count)%term_index        = term_ls_i1(term_table_index)%term_index
                allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_i1(term_table_index)% &
                    subshell_two_quasispin
                allowed_terms(selected_term_count)%subshell_two_l       = term_ls_i1(term_table_index)%subshell_two_l
                allowed_terms(selected_term_count)%subshell_two_s        = term_ls_i1(term_table_index)%subshell_two_s
            case (2)
                do term_table_index = 1,13
                    selected_term_count = selected_term_count + 1
                    allowed_terms(selected_term_count)%subshell_l  = term_ls_i2(term_table_index)%subshell_l
                    allowed_terms(selected_term_count)%term_index        = term_ls_i2(term_table_index)%term_index
                    allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_i2(term_table_index)% &
                        subshell_two_quasispin
                    allowed_terms(selected_term_count)%subshell_two_l       = term_ls_i2(term_table_index)%subshell_two_l
                    allowed_terms(selected_term_count)%subshell_two_s        = term_ls_i2(term_table_index)%subshell_two_s
                end do
            case default
                stop  "enumerate_ls_subshell_terms(): program stop C."
            end select
        case (7)
            select case (subshell_occupation)
            case (1)
                term_table_index = 1;       selected_term_count = 1
                allowed_terms(selected_term_count)%subshell_l  = term_ls_k1(term_table_index)%subshell_l
                allowed_terms(selected_term_count)%term_index        = term_ls_k1(term_table_index)%term_index
                allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_k1(term_table_index)% &
                    subshell_two_quasispin
                allowed_terms(selected_term_count)%subshell_two_l       = term_ls_k1(term_table_index)%subshell_two_l
                allowed_terms(selected_term_count)%subshell_two_s        = term_ls_k1(term_table_index)%subshell_two_s
            case (2)
                do term_table_index = 1,15
                    selected_term_count = selected_term_count + 1
                    allowed_terms(selected_term_count)%subshell_l  = term_ls_k2(term_table_index)%subshell_l
                    allowed_terms(selected_term_count)%term_index        = term_ls_k2(term_table_index)%term_index
                    allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_k2(term_table_index)% &
                        subshell_two_quasispin
                    allowed_terms(selected_term_count)%subshell_two_l       = term_ls_k2(term_table_index)%subshell_two_l
                    allowed_terms(selected_term_count)%subshell_two_s        = term_ls_k2(term_table_index)%subshell_two_s
                end do
            case default
                stop  "enumerate_ls_subshell_terms(): program stop D."
            end select
        case (8)
            select case (subshell_occupation)
            case (1)
                term_table_index = 1;       selected_term_count = 1
                allowed_terms(selected_term_count)%subshell_l  = term_ls_l1(term_table_index)%subshell_l
                allowed_terms(selected_term_count)%term_index        = term_ls_l1(term_table_index)%term_index
                allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_l1(term_table_index)% &
                    subshell_two_quasispin
                allowed_terms(selected_term_count)%subshell_two_l       = term_ls_l1(term_table_index)%subshell_two_l
                allowed_terms(selected_term_count)%subshell_two_s        = term_ls_l1(term_table_index)%subshell_two_s
            case (2)
                do term_table_index = 1,17
                    selected_term_count = selected_term_count + 1
                    allowed_terms(selected_term_count)%subshell_l  = term_ls_l2(term_table_index)%subshell_l
                    allowed_terms(selected_term_count)%term_index        = term_ls_l2(term_table_index)%term_index
                    allowed_terms(selected_term_count)%subshell_two_quasispin        = term_ls_l2(term_table_index)% &
                        subshell_two_quasispin
                    allowed_terms(selected_term_count)%subshell_two_l       = term_ls_l2(term_table_index)%subshell_two_l
                    allowed_terms(selected_term_count)%subshell_two_s        = term_ls_l2(term_table_index)%subshell_two_s
                end do
            case default
                stop  "enumerate_ls_subshell_terms(): program stop E."
            end select
        case (9,10)
            ! Equivalent electrons give singlets at even L and triplets at odd L.
            select case (subshell_occupation)
            case (1)
                selected_term_count = 1
                allowed_terms(selected_term_count) = subshell_term_ls(l_shell,0,2*l_shell,2*l_shell,1)
            case (2)
                selected_term_count = 2*l_shell+1
                allowed_terms(1) = subshell_term_ls(l_shell,0,2*l_shell+1,0,0)
                do term_table_index = 1, 2*l_shell
                    allowed_terms(term_table_index+1) = subshell_term_ls(l_shell,0,2*l_shell-1,2*term_table_index, &
                        2*mod(term_table_index,2))
                end do
            case default
                error stop "JJ2LSJ m and n shells require one or two electrons"
            end select
        case default
            stop  "enumerate_ls_subshell_terms(): program stop G."
        end select
        allowed_term_count = selected_term_count
    end subroutine enumerate_ls_subshell_terms

    ! The input from the screen.
    !
    ! inscreenlev.
    !
    subroutine read_ls_conversion_options(reporting_weight_threshold,selected_global_levels,level_counts_by_block, &
        write_csf_list,write_ls_expansion, &
        write_unique_labels,transformation_output_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32, error_unit, output_unit
        use orbital_csf_basis,           only: csf_count, orbital_count
        use selected_level_indices,          only: active_level_count
        use numeric_constants,          only: angular_tolerance, zero
        use transition_basis_blocks,           only: transition_level_counts_by_block, transition_csf_counts_by_block, &
            transition_block_count, transition_two_j_by_block
        use csf_pair_angular_state,             only: core_orbital_count
        use calculation_state_files, only: report_state_inputs
        use calculation_state_files, only: state_name_length, read_state_name, lsj_label_path, lsj_output_stem
        use jj2lsj_profile, only: profile_open
        use atomic_calculation_state,           only: nuclear_charge, electron_count

        ! Procedure interfaces
        use read_mixing_blocks_interface, only: read_mixing_blocks

        ! Module dependencies
        use yes_no_input, only: read_yes_no
        use csf_full_basis_reader, only: load_csf_basis
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(out)      :: write_csf_list,write_ls_expansion,write_unique_labels,transformation_output_mode
        real(real64), intent(out) :: reporting_weight_threshold
        integer, intent(out) :: level_counts_by_block(max_symmetry_blocks)
        integer, intent(out) :: selected_global_levels(max_symmetry_blocks, max_selected_levels)
        real(real64) :: mix_read_start, csf_read_start, csf_read_elapsed, coupling_start, coupling_elapsed
        integer            :: block_index, block_level_index, global_level_index, mixing_file_kind, io_status
        integer            :: requested_block, requested_level_count
        logical            :: reply_yes, invalid_selection
        character(state_name_length+1) :: state_name
        character(len=256) :: selection_record
        character(:), allocatable :: report_stem, csf_list_path, expansion_path, label_path, unique_label_path, unique_summary_path
        integer    :: preceding_level_counts(max_symmetry_blocks)
        integer :: selection_index
        integer :: requested_block_levels(1:max_selected_levels)
        transition_block_count = 0
        call read_state_name(state_name)
        ! Load the configuration state functions from the descriptor pair.
        csf_read_start = profile_time()
        call load_csf_basis(state_name,core_orbital_count,io_status)
        if (io_status /= 0) error stop "JJ2LSJ descriptor basis load failed"
        csf_read_elapsed = profile_time() - csf_read_start
        coupling_start = profile_time()
        allocate(jj_intermediate_two_j(1:orbital_count,1:csf_count))
        call select_ls_transition_labels
        coupling_elapsed = profile_time() - coupling_start
        reply_yes = read_yes_no("Mixing coefficients from a CI calc.? (y/n)")
        if (reply_yes) then
            mixing_file_kind = 0
        else
            mixing_file_kind = 1
        end if
        report_stem = lsj_output_stem(state_name, mixing_file_kind == 0)
        call report_state_inputs(state_name, mixing_file_kind == 0, include_orbitals=.false.)
        ! The profile filename is known once the source has been selected.
        call profile_open(report_stem//".profile.csv")
        call profile_emit("csf_read_parse",csf_read_start,items=csf_count,elapsed=csf_read_elapsed)
        call profile_emit("jcoup",coupling_start,items=csf_count,elapsed=coupling_elapsed)
        label_path = lsj_label_path(state_name, mixing_file_kind == 0)
        csf_list_path = report_stem//".csf-list"
        expansion_path = report_stem//".expansion"
        unique_label_path = report_stem//".unique-labels"
        unique_summary_path = unique_label_path//".summary"
        ! 2017
        reply_yes = read_yes_no("Do you need a unique labeling? (y/n)")
        if (reply_yes) then
            write_unique_labels = 1
        else
            write_unique_labels = 0
        end if
        ! 2017 end
        !
        !    Get the eigenvectors
        mix_read_start=profile_time()
        call read_mixing_blocks (state_name, mixing_file_kind)
        call profile_emit("mix_read",mix_read_start,items=active_level_count)
        reply_yes = read_yes_no("Default settings?  (y/n)")
        if (reply_yes) then
            coefficient_threshold = 0.005_real64
            global_level_index = 0
            limit_omitted_weight = 1
            max_omitted_percent = 1
            reporting_weight_threshold = 0.001_real64
            write_csf_list = 0
            write_ls_expansion = 0
            transformation_output_mode = 0
            do block_index = 1, transition_block_count
                level_counts_by_block(block_index) = transition_level_counts_by_block(block_index)
                if(transition_level_counts_by_block(block_index) /= 0) then
                    do block_level_index = 1, transition_level_counts_by_block(block_index)
                        global_level_index = global_level_index + 1
                        selected_global_levels(block_index,block_level_index) = global_level_index
                    end do
                end if
            end do
            ! 2024
            d_shell_label_convention = 1
        ! 2024 end
        else
            write (output_unit,*) "All levels (Y/N)"
            reply_yes = read_yes_no ()
            write (output_unit,*)
            if (reply_yes) then
                global_level_index = 0
                do block_index = 1, transition_block_count
                    level_counts_by_block(block_index) = transition_level_counts_by_block(block_index)
                    if(transition_level_counts_by_block(block_index) /= 0) then
                        do block_level_index = 1, transition_level_counts_by_block(block_index)
                            global_level_index = global_level_index + 1
                            selected_global_levels(block_index,block_level_index) = global_level_index
                        end do
                    end if
                end do
            else
                level_counts_by_block = 0
                preceding_level_counts(1) = 0
                do block_index = 1, transition_block_count-1
                    preceding_level_counts(block_index+1) = transition_level_counts_by_block(block_index) + &
                        preceding_level_counts(block_index)
                end do
                write (output_unit, "(a,i0)") "Maximum number of ASFs: ", active_level_count
                write (output_unit,*) "Enter the level numbers of the ASF which are to be transformed,"
                do
                    write (output_unit,*) "Enter the block number"
                    call flush_answer_prompt()
                    read (*, "(I2)") requested_block
                    write (output_unit, "(a)") ""
                    write (output_unit, "(a,i0)") "Block = ", requested_block
                    write (output_unit,*) " e.g. 1 3 4  7 - 20  48  69 - 85 :"
                    call flush_answer_prompt()
                    read (*, "(a)") selection_record
                    write (output_unit, "(a)") ""
                    call parse_level_selection(selection_record,requested_block_levels,requested_level_count,invalid_selection)
                    if (invalid_selection) then
                        write (error_unit,*) "Unable to interprete the serial level numbers; redo ..."
                        cycle
                    end if
                    level_counts_by_block(requested_block) = requested_level_count
                    if (active_level_count < level_counts_by_block(requested_block)) then
                        write (error_unit,*) "There are to much ASF:", level_counts_by_block(requested_block)
                        cycle
                    end if
                    do selection_index = 1,requested_level_count
                        selected_global_levels(requested_block,selection_index) = preceding_level_counts(requested_block) + &
                            requested_block_levels(selection_index)
                    end do
                    write (output_unit,*) ""
                    reply_yes = read_yes_no("Do you need to include more levels?  (y/n)")
                    if (.not. reply_yes) exit
                end do
            end if
            do
                write (output_unit,*) "Maximum % of omitted composition"
                ! 2024
                write (output_unit,*) "(default setting: 1.000)"
                ! 2024 end
                call flush_answer_prompt()
                read *, max_omitted_percent
                write (output_unit, "(a)") ""
                if(max_omitted_percent == zero) then
                    limit_omitted_weight = 0
                    coefficient_threshold = angular_tolerance*angular_tolerance
                    write_csf_list = 1
                    write_ls_expansion = 1
                else if( max_omitted_percent > zero) then
                    limit_omitted_weight = 1
                    write (output_unit,*) "What is the value below which an eigenvector component"
                    write (output_unit,*) "is to be neglected in the determination of the LSJ expansion:"
                    write (output_unit,"(A,F8.5)") " should be smaller than:",max_omitted_percent*0.01_real64
                    ! 2024
                    write (output_unit,*) "(default setting: 0.005)"
                    ! 2024 end
                    call flush_answer_prompt()
                    read *, coefficient_threshold
                    write (output_unit, "(a)") ""
                else
                    write (error_unit,*) " The maximum of omitted composition can be 100%"
                    cycle
                end if
                exit
            end do
            write (output_unit,*) "What is the value below which an eigenvector composition"
            write (output_unit,*) "is to be neglected for printing?"
            ! 2024
            write (output_unit,*) "(default setting: 0.001)"
            ! 2024 end
            call flush_answer_prompt()
            read *, reporting_weight_threshold
            write (output_unit, "(a)") ""
            if( max_omitted_percent > zero) then
                call write_line(output_unit, "Do you need the output file "//csf_list_path//"?  (y/n)")
                reply_yes = read_yes_no ()
                if (reply_yes) then
                    write_csf_list = 1
                else
                    write_csf_list = 0
                end if
                call write_line(output_unit, "Do you need the output file "//expansion_path//"?  (y/n)")
                reply_yes = read_yes_no ()
                if (reply_yes) then
                    write_ls_expansion = 1
                else
                    write_ls_expansion = 0
                end if
            end if
            if(max_omitted_percent == zero) then
                write (output_unit,*)                                            &
                    "Do you need the transformation output file *.lsj.transform.cache?  (y/n)"
                reply_yes = read_yes_no ()
                if (reply_yes) then
                    transformation_output_mode = 1
                else
                    write (output_unit,*)                                         &
                        "Will you use the transformation file *.lsj.transform.cache?  (y/n)"
                    reply_yes = read_yes_no ()
                    if (reply_yes) then
                        transformation_output_mode = 2
                    else
                        transformation_output_mode = 0
                    end if
                end if
            else
                transformation_output_mode = 0
            end if
            ! 2024
            write (output_unit,*)                                               &
                "Which convention should be used for d shell identification?"
            write (output_unit,*)                                               &
                "Seniority notation / Nielson-Koster indexes (0/1)"
            call flush_answer_prompt()
            read *, d_shell_label_convention
            write (output_unit, "(a)") ""
            ! 2024 end
        end if
        write (output_unit,*)
        if (limit_omitted_weight == 1)             &
            write (output_unit,"(A,F8.3)") " Maximum % of omitted composition is ",max_omitted_percent
        write (output_unit,"(A,ES9.1E3,A)")   &
            " Below ",coefficient_threshold," the eigenvector component is to be neglected for calculating"
        write (output_unit,"(A,ES9.1E3,A)")   &
            " Below ",reporting_weight_threshold," the eigenvector composition is to be neglected for printing"
        ! 2024
        write (output_unit,*)
        if (d_shell_label_convention == 0) then
            write (output_unit,"(A)") " Seniority notation is used for d shell identification"
        else
            write (output_unit,"(A)") " Nielson-Koster indexes are used for d shell identification in"
            call write_line(output_unit, "   "//label_path)
            if (write_unique_labels == 1) then
                call write_line(output_unit, "   "//unique_label_path)
                call write_line(output_unit, "   "//unique_summary_path)
            end if
            if (write_ls_expansion == 1) call write_line(output_unit, "   "//expansion_path)
            write (output_unit,"(A)") " Seniority notation is used in other files"
        end if
        ! 2024 end
        write (output_unit, *)  " "
        if (transformation_output_mode /= 0) call open_transformation_cache(state_name, transformation_output_mode)
        if(write_csf_list == 1) then
            open (newunit=ls_csf_output_unit, file=csf_list_path, form="formatted", status="unknown", &
                position="rewind", iostat=io_status)
            if (io_status /= 0) then
                write (error_unit, *)  "Error when opening ",csf_list_path
                stop
            end if
        end if
        ! Open the source-specific LSJ label report.
        open (newunit=lsj_label_unit, file=label_path, form="formatted", status="unknown", position="rewind", &
            iostat=io_status)
        if (io_status /= 0) then
            write (error_unit, *)  "Error when opening ",label_path
            stop
        end if
        ! 2017
        if (write_unique_labels == 1) then
            open (newunit=unique_label_unit, file=unique_label_path, form="formatted", status="unknown", &
                position="rewind", iostat=io_status)
            if (io_status /= 0) then
                write (error_unit, *)  "Error when opening ",unique_label_path
                stop
            end if
            open (newunit=unique_summary_unit, file=unique_summary_path, form="formatted", status="unknown", &
                position="rewind", iostat=io_status)
            if (io_status /= 0) then
                write (error_unit, *)  "Error when opening ",unique_summary_path
                stop
            end if
        end if
        ! 2017 end
        write(lsj_label_unit,"(A53)") " Pos   J   Parity      Energy Total      Comp. of ASF"
        if(write_ls_expansion == 1) then
            open (newunit=ls_expansion_unit, file=expansion_path, form="formatted", status="unknown", &
                position="rewind", iostat=io_status)
            if (io_status /= 0) then
                write (error_unit, *)  "Error when opening ",expansion_path
                stop
            end if
            write (ls_expansion_unit,"(2X,A6,A,F5.1,A,I3,A,I7)" )    &
                trim(state_name),"  Z = ",nuclear_charge ,"  NEL = ",electron_count,"   NCFG ="! ,asf_set_LS%csf_set_LS%nocsf
        end if
    end subroutine read_ls_conversion_options

    subroutine open_transformation_cache(state_name, transformation_output_mode)
        use atomic_calculation_state, only: electron_count
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use orbital_csf_basis, only: csf_count, orbital_count
        use transition_basis_blocks, only: transition_block_count, transition_csf_counts_by_block, &
            transition_level_counts_by_block, transition_two_j_by_block

        character(*), intent(in) :: state_name
        integer, intent(in) :: transformation_output_mode
        character(:), allocatable :: cache_path
        character(len(transformation_signature)) :: cached_signature
        character(len(loaded_csf_basis_id)) :: cached_basis_id
        integer :: cache_io_status, block_index, cached_label_convention, expected_dimensions(4), expected_block_record(4), &
            cached_metadata(4)

        cache_path = trim(state_name)//".lsj.transform.cache"
        expected_dimensions = [electron_count, csf_count, orbital_count, transition_block_count]
        if (transformation_output_mode == 1) then
            open(newunit=transformation_cache_unit, file=cache_path, form="unformatted", status="new", action="write", &
                iostat=cache_io_status)
            if (cache_io_status /= 0) error stop "Cannot create JJ2LSJ transformation cache: "//cache_path
            write(transformation_cache_unit) transformation_signature, loaded_csf_basis_id, d_shell_label_convention, &
                expected_dimensions
        else
            open(newunit=transformation_cache_unit, file=cache_path, form="unformatted", status="old", action="read", &
                iostat=cache_io_status)
            if (cache_io_status /= 0) error stop "Cannot open JJ2LSJ transformation cache: "//cache_path
            read(transformation_cache_unit, iostat=cache_io_status) cached_signature, cached_basis_id, &
                cached_label_convention, cached_metadata
            if (cache_io_status /= 0) error stop "Invalid JJ2LSJ transformation cache header: "//cache_path
            if (cached_signature /= transformation_signature) error stop "Unsupported JJ2LSJ transformation cache: "//cache_path
            if (cached_basis_id /= loaded_csf_basis_id) error stop "JJ2LSJ transformation cache CSF basis differs: "//cache_path
            if (cached_label_convention /= d_shell_label_convention .or. any(cached_metadata /= expected_dimensions)) &
                error stop "JJ2LSJ transformation cache convention or dimensions differ: "//cache_path
        end if
        do block_index = 1, transition_block_count
            expected_block_record = [block_index, transition_csf_counts_by_block(block_index), &
                transition_level_counts_by_block(block_index), &
                transition_two_j_by_block(block_index)+1]
            if (transformation_output_mode == 1) then
                write(transformation_cache_unit) expected_block_record
            else
                read(transformation_cache_unit, iostat=cache_io_status) cached_metadata
                if (cache_io_status /= 0) error stop "Incomplete JJ2LSJ transformation cache directory: "//cache_path
                if (any(cached_metadata /= expected_block_record)) error stop &
                    "JJ2LSJ transformation cache block metadata differ: "//cache_path
            end if
        end do
    end subroutine open_transformation_cache

    subroutine close_transformation_cache(transformation_output_mode)
        integer, intent(in) :: transformation_output_mode
        integer :: cache_read_status
        character(len(transformation_completion_marker)) :: cached_completion_marker

        if (transformation_output_mode == 1) then
            write(transformation_cache_unit) transformation_completion_marker
        else
            read(transformation_cache_unit, iostat=cache_read_status) cached_completion_marker
            if (cache_read_status /= 0) error stop "Missing JJ2LSJ transformation cache completion record"
            if (cached_completion_marker /= transformation_completion_marker) error stop &
                "Unexpected records in JJ2LSJ transformation cache"
        end if
        close(transformation_cache_unit)
    end subroutine close_transformation_cache

    !     Attempts to interprete the serial level numbers which are given
    !     in record. These level numbers can be given in the format:
    !                1 3 4  7 - 20  48  69 - 85
    !     Any order and 'overlapping' intervals are also supported.
    !     The procedure returns with fail = .true. if the level numbers
    !     cannot be interpreted properly (fail = .false. otherwise).
    !
    !     The level numbers are returned in the vector
    !                                          levels(1:number_of_levels). *
    !     The procedure assumes that this vector has a sufficient
    !     dimension to store all level numbers.
    !
    subroutine parse_level_selection(selection_record,selected_level_numbers,selected_level_count,invalid_selection)
        ! Procedure interfaces
        use ascii_digit_value_interface, only: ascii_digit_value
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        character(len=*), intent(in) :: selection_record
        logical, intent(out)         :: invalid_selection
        integer, intent(out)         :: selected_level_count
        integer, intent(inout) :: selected_level_numbers(1:max_selected_levels)
        logical   :: starts_range(2000)
        character(len=500)        :: remaining_text
        integer                   :: digit_value, token_index, parsed_level_number, numeric_token_count
        integer   :: parsed_level_numbers(2000)
        integer :: level_index
        integer :: selected_level_mask(max_selected_levels)
        invalid_selection = .true.;  selected_level_numbers(1:max_selected_levels) = 0;  selected_level_count = 0
        selected_level_mask(1:max_selected_levels) = 0;   remaining_text = adjustl(selection_record)
        numeric_token_count = 0;   parsed_level_number = 0;   starts_range(:) = .false.
        do
            remaining_text = adjustl(remaining_text)
            if (remaining_text(1:1) == " ") then
                if (numeric_token_count == 0) return
                if (starts_range(numeric_token_count)) return
                exit
            else if (remaining_text(1:1) == "-") then
                if (numeric_token_count == 0)  return
                starts_range(numeric_token_count)   = .true.;    remaining_text(1:1) = " "
            else if (remaining_text(1:1) == "0"   .or.   remaining_text(1:1) == "1" .or.  &
                remaining_text(1:1) == "2"   .or.   remaining_text(1:1) == "3" .or.  &
                remaining_text(1:1) == "4"   .or.   remaining_text(1:1) == "5" .or.  &
                remaining_text(1:1) == "6"   .or.   remaining_text(1:1) == "7" .or.  &
                remaining_text(1:1) == "8"   .or.   remaining_text(1:1) == "9") then
                digit_value = ascii_digit_value(remaining_text(1:1));    parsed_level_number = 10*parsed_level_number + digit_value
                if (remaining_text(2:2) == " "   .or.   remaining_text(2:2) == "-") then
                    numeric_token_count = numeric_token_count + 1;    parsed_level_numbers(numeric_token_count) = &
                        parsed_level_number;    parsed_level_number = 0
                end if
                remaining_text(1:1) = " "
            else
                exit
            end if
        end do
        ! Determine no_eigenpairs and max_eigenpair
        selected_level_numbers(:) = 0
        do  token_index = 1,numeric_token_count
            if (starts_range(token_index)) then
                if (parsed_level_numbers(token_index) <= parsed_level_numbers(token_index+1)) then;   selected_level_mask &
                    (parsed_level_numbers(token_index):parsed_level_numbers(token_index+1)) = 1
                else;                           selected_level_mask(parsed_level_numbers(token_index+1):parsed_level_numbers &
                    (token_index)) = 1
                end if
                if (starts_range(token_index+1)) then;   return
                else;                    cycle
                end if
            else
                selected_level_mask(parsed_level_numbers(token_index)) = 1
            end if
        end do
        selected_level_count = 0
        do  level_index = 1,max_selected_levels
            if (selected_level_mask(level_index) == 1) then
                selected_level_count         = selected_level_count + 1
                selected_level_numbers(selected_level_count) = level_index
            end if
        end do
        invalid_selection = .false.
    end subroutine parse_level_selection

    ! Controls the transformation of atomic states from a jj-
    ! to a LS-coupled CSF basis.
    !
    !        setLS.
    !
    subroutine run_ls_coupling_conversion
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32, error_unit, output_unit
        use, intrinsic :: iso_fortran_env, only: int64
        use eigenstate_expansions,          only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use orbital_csf_basis,           only: csf_count
        use selected_level_indices,          only: active_level_indices, active_level_count
        use numeric_constants, only: zero
        use transition_basis_blocks, only: transition_csf_counts_by_block, transition_block_count
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer :: jj_csf_index, component_rank, leading_ls_count, j_text_length,symmetry_block_index,write_csf_list, &
            write_ls_expansion,write_unique_labels,transformation_output_mode
        integer :: level_index, displayed_jj_count, selection_index, label_length
        integer :: ls_csf_count, displayed_ls_count, wrote_first_level
        integer :: first_csf_index, last_csf_index, ranking_capacity
        integer :: asf_index, ls_rank_index, ls_csf_index, reported_ls_count
        type(ls_ranking), allocatable :: rankings(:)
        integer :: post_selection_index, post_worker_count_used
        real(real64) :: ranking_start
        real(real64) :: phase_start, format_start, format_seconds
        real(real64) :: reporting_weight_threshold, jj_component_weight, jj_weight_sum,reported_sms,reported_g_j, &
            reported_ls_g_j, sum_absolute_coefficients
        real(real64) :: ls_weight_sum
        character(len=4)   :: j_text
        character(len=164)  :: component_label
        integer      :: level_counts_by_block(max_symmetry_blocks)
        integer :: selected_global_levels(max_symmetry_blocks, max_selected_levels)
        integer     :: leading_ls_csf_indices(1:max_selected_levels)
        integer, pointer     :: reported_ls_csf_indices(:)
        integer, pointer       :: ranked_csf_indices(:)
        real(real64), pointer  :: ranked_component_values(:), ranked_ls_weights(:)
        integer, pointer  :: retained_csf_mask(:)
        character(len=164) :: leading_level_labels(1:max_selected_levels)
        integer(int64) :: level_mixing_offset, csf_count_int64
        reported_sms = zero;   reported_g_j = zero;   reported_ls_g_j = zero;    wrote_first_level = 0
        call read_ls_conversion_options(reporting_weight_threshold,selected_global_levels,level_counts_by_block, &
            write_csf_list,write_ls_expansion,write_unique_labels, &
            transformation_output_mode)
        allocate(retained_csf_mask(csf_count))
        csf_count_int64 = csf_count
        do  symmetry_block_index = 1, transition_block_count
            if(symmetry_block_index == 1) then
                first_csf_index = 1
                last_csf_index = transition_csf_counts_by_block(symmetry_block_index)
            else
                first_csf_index = last_csf_index + 1
                last_csf_index = first_csf_index + transition_csf_counts_by_block(symmetry_block_index) - 1
            end if
            if (level_counts_by_block(symmetry_block_index) == 0) cycle
            phase_start=profile_time()
            retained_csf_mask = 0
            do  jj_csf_index = first_csf_index, last_csf_index
                sum_absolute_coefficients = zero
                do  selection_index = 1, level_counts_by_block(symmetry_block_index)
                    level_index = selected_global_levels(symmetry_block_index,selection_index)
                    level_mixing_offset = (level_index-1)*csf_count_int64
                    sum_absolute_coefficients = sum_absolute_coefficients + dabs(csf_mixing_coefficients(jj_csf_index+ &
                        level_mixing_offset))
                end do
                if(dabs(sum_absolute_coefficients) >= dabs(coefficient_threshold)) retained_csf_mask(jj_csf_index) = 1
            end do
            call profile_emit("screen",phase_start,symmetry_block_index,items= &
                & count(retained_csf_mask(first_csf_index:last_csf_index)==1))
            phase_start=profile_time()
            write(output_unit,*)"The program generates a list of CSFs in LS-coupling"
            call build_ls_basis(retained_csf_mask,first_csf_index,last_csf_index)
            call profile_emit("ls_basis",phase_start,symmetry_block_index,items=asf_set_ls%csf_set_ls%ls_csf_count)
            phase_start=profile_time()
            ! Write the LS-coupled basis for this block.
            if(write_csf_list == 1) call write_ls_csf_list (ls_csf_output_unit,asf_set_ls%csf_set_ls,wrote_first_level)
            call profile_emit("csf_write",phase_start,symmetry_block_index)
            phase_start=profile_time()
            allocate(asf_set_ls%asf(1:active_level_count))
            do asf_index = 1, active_level_count
                allocate(asf_set_ls%asf(asf_index)%eigenvector(1:asf_set_ls%csf_set_ls%ls_csf_count))
            end do
            do selection_index = 1, level_counts_by_block(symmetry_block_index)
                level_index = selected_global_levels(symmetry_block_index,selection_index)
                asf_set_ls%asf(level_index)%level_number = level_index
                asf_set_ls%asf(level_index)%energy = hamiltonian_energy_shift+shifted_eigenvalues(level_index)
                asf_set_ls%asf(level_index)%eigenvector = zero
            end do
            asf_set_ls%asf_count = level_counts_by_block(symmetry_block_index)
            ls_csf_count = asf_set_ls%csf_set_ls%ls_csf_count
            ranking_capacity = max(1000,last_csf_index-first_csf_index+1,asf_set_ls%csf_set_ls%ls_csf_count+1)
            allocate (ranked_component_values(ranking_capacity))
            allocate (ranked_ls_weights(ranking_capacity))
            allocate (ranked_csf_indices(ranking_capacity))
            allocate (reported_ls_csf_indices(ranking_capacity))
            csf_count_int64 = csf_count
            call profile_emit("workspace",phase_start,symmetry_block_index)
            do  selection_index = 1, level_counts_by_block(symmetry_block_index)
                level_index = selected_global_levels(symmetry_block_index,selection_index)
                phase_start=profile_time()
                ranked_component_values = zero;    ranked_csf_indices = 0;    jj_weight_sum = zero
                do  jj_csf_index = first_csf_index, last_csf_index
                    if(retained_csf_mask(jj_csf_index) == 1) then
                        level_mixing_offset = (level_index-1)*csf_count_int64
                        jj_component_weight = csf_mixing_coefficients(jj_csf_index+level_mixing_offset) * &
                            csf_mixing_coefficients(jj_csf_index+level_mixing_offset)
                        jj_weight_sum = jj_weight_sum + jj_component_weight
                        do  component_rank = 1,999
                            if (jj_component_weight > ranked_component_values(component_rank)) then
                                ranked_component_values(component_rank+1:1000) = ranked_component_values(component_rank:999)
                                ranked_component_values(component_rank)       = jj_component_weight
                                ranked_csf_indices(component_rank+1:1000)      = ranked_csf_indices(component_rank:999)
                                ranked_csf_indices(component_rank)            = jj_csf_index - first_csf_index + 1
                                exit
                            end if
                        end do
                    end if
                end do
                call profile_emit("jj_rank",phase_start,symmetry_block_index,level_index)
                if(selection_index == 1) then
                    write (output_unit, *)  " "
                    write (output_unit, "(a)") repeat(" . ", 26)
                    write (output_unit, "(a,i0)") " Block                       = ", symmetry_block_index, &
                        " Eigenvectors                = ", level_counts_by_block(symmetry_block_index), &
                        " CSFs (jj-coupling)          = ", transition_csf_counts_by_block(symmetry_block_index), &
                        " CSFs (LS-coupling)          = ", asf_set_ls%csf_set_ls%ls_csf_count
                else
                    write (output_unit, *)  " "
                    write(output_unit,"(A)") " .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  ."
                    write(output_unit,"(A)") " The new level is under investigation."
                end if
                ! perform the transformation
                if(selection_index == 1) then
                    write(output_unit,*)                                              &
                        "The program generates a list of transformation matrix"
                    phase_start=profile_time()
                    call transform_asf_to_ls                                             &
                        (ranked_csf_indices(1),retained_csf_mask,level_counts_by_block(symmetry_block_index), &
                            symmetry_block_index,selected_global_levels,&
                        first_csf_index,last_csf_index,transformation_output_mode)
                    call profile_emit("transform",phase_start,symmetry_block_index)
                    allocate(rankings(level_counts_by_block(symmetry_block_index)))
                    post_worker_count_used=post_worker_count(level_counts_by_block(symmetry_block_index))
                    phase_start=profile_time()
!$omp parallel do default(none) schedule(static) num_threads(post_worker_count_used) if(post_worker_count_used>1) &
!$omp shared(rankings,level_counts_by_block,symmetry_block_index,selected_global_levels, &
!$omp& asf_set_LS) private(post_selection_index,ranking_start)
                    do post_selection_index=1,level_counts_by_block(symmetry_block_index)
                        ranking_start=profile_time()
                        call rank_ls_components(asf_set_ls%asf(selected_global_levels(symmetry_block_index, &
                            post_selection_index))%eigenvector, &
                            & rankings(post_selection_index))
                        rankings(post_selection_index)%ranking_seconds=profile_time()-ranking_start
                    end do
!$omp end parallel do
                    call profile_emit("ls_rank_wall",phase_start,symmetry_block_index,items=post_worker_count_used)
                    do post_selection_index=1,level_counts_by_block(symmetry_block_index)
                        call profile_emit("ls_rank_asf",phase_start,symmetry_block_index, &
                            selected_global_levels(symmetry_block_index,post_selection_index), &
                            asf_set_ls%csf_set_ls%ls_csf_count,elapsed=rankings(post_selection_index)%ranking_seconds)
                    end do
                end if
                ! output to the screen jj- coupling
                phase_start=profile_time()
                write (output_unit, *)  "Weights of major contributors to ASF in jj-coupling:"
                write (output_unit, *)  " "
                write (output_unit, *)  " Level  J Parity      CSF contributions"
                write (output_unit, *)  " "
                if (level_index > 1   .and.   dabs(jj_weight_sum) > 1.0001_real64) then
                    write (output_unit, "(a,t18,a,i0,/,a,t18,a,g0)") "  level_index", "= ", level_index, &
                        "  jj_weight_sum", "= ", jj_weight_sum
                    stop "run_ls_coupling_conversion(): program stop A."
                end if
                displayed_jj_count = 5
                do component_rank = 1,5
                    if(abs(ranked_component_values(component_rank)) < 0.00001_real64) then
                        displayed_jj_count = component_rank - 1
                        exit
                    end if
                end do
                if(csf_parity_code(ranked_csf_indices(1)+first_csf_index-1) == -1) then
                    asf_set_ls%asf(level_index)%parity = "-"
                else if(csf_parity_code(ranked_csf_indices(1)+first_csf_index-1) == 1) then
                    asf_set_ls%asf(level_index)%parity = "+"
                else
                    stop "run_ls_coupling_conversion: program stop D."
                end if
                asf_set_ls%asf(level_index)%two_j = csf_total_j_code(ranked_csf_indices(1)+first_csf_index-1) - 1
                call format_half_integer(asf_set_ls%asf(level_index)%two_j,j_text,j_text_length)
                write (output_unit, &
                    '(1x,i4,1x,2a4,2x,100(2(3x,f8.5," of ",i0),:,/,16x))')  &
                    active_level_indices(level_index),j_text(1:j_text_length),               &
                    asf_set_ls%asf(level_index)%parity,(ranked_component_values(component_rank), &
                        ranked_csf_indices(component_rank),component_rank=1,displayed_jj_count)
                write (output_unit, '(1x,a,1x,es0.16e3)') "              Total sum over  weight (in jj) is:",jj_weight_sum
                write (output_unit, *)  " "
                write (output_unit, *)  "Definition of leading CSF:"
                write (output_unit, *)  " "
                ! CGG            call prCSFjj(-1,iw(1))
                call write_jj_csf(ranked_csf_indices(1)+first_csf_index-1,ranked_csf_indices(1))
                ! output to the screen LS- coupling
                write (output_unit, *)  " "
                write (output_unit, *)  " "
                write (output_unit, *)  "Weights of major contributors to ASF in LS-coupling:"
                write (output_unit, *)  " "
                write (output_unit, *)  " Level  J Parity      CSF contributions"
                write (output_unit, *)  " "
                call profile_emit("jj_stdout",phase_start,symmetry_block_index,level_index)
                phase_start=profile_time()
                displayed_ls_count = 0
                ranked_component_values = zero;  ranked_ls_weights = zero;  ranked_csf_indices = 0;  ls_weight_sum = zero
                ls_weight_sum=rankings(selection_index)%squared_norm
                do ls_rank_index=1,asf_set_ls%csf_set_ls%ls_csf_count
                    ranked_csf_indices(ls_rank_index)=rankings(selection_index)%component_order(ls_rank_index)
                    ranked_component_values(ls_rank_index)=asf_set_ls%asf(level_index)%eigenvector(ranked_csf_indices &
                        (ls_rank_index))
                    ranked_ls_weights(ls_rank_index)=ranked_component_values(ls_rank_index)*ranked_component_values(ls_rank_index)
                end do
                call profile_emit("ls_rank_gather",phase_start,symmetry_block_index,level_index,asf_set_ls%csf_set_ls%ls_csf_count)
                phase_start=profile_time()
                if(limit_omitted_weight == 1) then
                    if (level_index > 1 .and. (ls_weight_sum*100.0_real32+dabs(max_omitted_percent)) <= 100.0_real32) then
                        write (error_unit,"(A,F5.0,A)")   &
                            "Attention!!!  The program not reach the accuracy",max_omitted_percent," %"
                        write (error_unit, '(1x,a,i0,1x,es0.16e3)') "level, sum of weights in LSJ = ",level_index,ls_weight_sum
                        write (error_unit, *) ""
                    end if
                else
                    if (level_index > 1 .and. abs(ls_weight_sum) > 1.001_real64) then
                        write (error_unit, *) "Attention!!!  The sum of weights is bigger then 1.0001"
                        write (error_unit, '(1x,a,i0,1x,es0.16e3)') "level, sum of weights in LSJ = ",level_index,ls_weight_sum
                    end if
                    if (level_index > 1 .and.  abs(ls_weight_sum) < 0.998_real64) then
                        write (error_unit, *) "Attention!!!  The sum of weights is little then .998"
                        write (error_unit, '(1x,a,i0,1x,es0.16e3)') "level, sum of weights in LSJ = ",level_index,ls_weight_sum
                    end if
                end if
                reported_ls_count = ls_csf_count;   leading_ls_count = 0
                do component_rank = 1,ls_csf_count
                    if(dabs(ranked_ls_weights(component_rank)) < dabs(reporting_weight_threshold)) then
                        reported_ls_count = component_rank - 1
                        exit
                    end if
                    leading_ls_count = leading_ls_count + 1
                    reported_ls_csf_indices(leading_ls_count) = ranked_csf_indices(component_rank)
                end do
                leading_ls_csf_indices(level_index) = ranked_csf_indices(1)
                displayed_ls_count = displayed_ls_count + reported_ls_count
                if (reported_ls_count <= 0) then
                    stop "run_ls_coupling_conversion(): program stop C."
                end if
                call profile_emit("candidate_select",phase_start,symmetry_block_index,level_index,reported_ls_count)
                phase_start=profile_time()
                call format_half_integer(asf_set_ls%csf_set_ls%csf(ranked_csf_indices(1))%two_j,j_text,j_text_length)
                write (output_unit, &
                    '(1x,i4,1x,2a4,2x,100(2(3x,f8.5," of ",i0),:,/,16x))')  &
                    asf_set_ls%asf(level_index)%level_number,j_text(1:j_text_length), &
                    asf_set_ls%csf_set_ls%csf(ranked_csf_indices(1))%parity,                   &
                    (ranked_ls_weights(component_rank),ranked_csf_indices(component_rank),component_rank=1,5)
                write (output_unit, '(1x,a,1x,es0.16e3)') "              Total sum over  weight (in LSJ) is:",ls_weight_sum
                write (output_unit, *)  " "
                write (output_unit, *)  "Definition of leading CSF:"
                write (output_unit, *)  " "
                if(displayed_ls_count > 5) displayed_ls_count = 5
                do  ls_csf_index = 1,csf_count
                    do  component_rank = 1, displayed_ls_count
                        if (ls_csf_index == ranked_csf_indices(component_rank)) then
                            call write_ls_csf (output_unit,asf_set_ls%csf_set_ls,reported_ls_csf_indices(component_rank))
                            exit
                        end if
                    end do
                end do
                ! Output the LSJ label report.
                call profile_emit("ls_stdout",phase_start,symmetry_block_index,level_index)
                phase_start=profile_time()
                format_seconds=0.0_real64
                if(wrote_first_level == 0) then
                    wrote_first_level = 1
                else if(selection_index == 1 .and. wrote_first_level == 1) then
                    write(lsj_label_unit,"(A1)") " "
                end if
                do component_rank = 1,reported_ls_count
                    format_start=profile_time()
                    call pack_ls_csf_label(asf_set_ls%csf_set_ls,ranked_csf_indices(component_rank),component_label)
                    format_seconds=format_seconds+(profile_time()-format_start)
                    if(component_rank == 1) then
                        write(lsj_label_unit,"(I3,1X,A4,5X,A1,8X,F16.9,5X,F7.3,A)")        &
                            asf_set_ls%asf(level_index)%level_number,j_text(1:j_text_length),&
                            asf_set_ls%csf_set_ls%csf(ranked_csf_indices(1))%parity,               &
                            asf_set_ls%asf(level_index)%energy,ls_weight_sum*100,"%"
                        leading_level_labels(level_index) = component_label
                    end if
                    label_length = len_trim(component_label)
                    write(lsj_label_unit,"(7X,F12.8,3X,F11.8,3X,A)") ranked_component_values(component_rank), &
                        ranked_ls_weights(component_rank),component_label(1:label_length)
                end do
                call profile_emit("label_format",phase_start,symmetry_block_index,level_index,reported_ls_count, &
                    elapsed=format_seconds)
                call profile_emit("label_write",phase_start,symmetry_block_index,level_index, &
                    elapsed=profile_time()-phase_start-format_seconds)
                phase_start=profile_time()
                ! Write the optional LS expansion.
                if(write_ls_expansion == 1) then
                    if(selection_index == 1) then
                        write (ls_expansion_unit, "(//A8,I4,2X,A8,I4)" ) "  2*J = ",       &
                            asf_set_ls%asf(level_index)%two_j,"NUMBER =",level_counts_by_block(symmetry_block_index)
                    end if
                    label_length = len_trim(leading_level_labels(level_index))
                    write(ls_expansion_unit,"(3(A8,F15.10))") "Ssms=", reported_sms, "g_J=",reported_g_j, "g_JLS=", reported_ls_g_j
                    write(ls_expansion_unit,"(I6,F16.9,2X,A)")                                &
                        leading_ls_csf_indices(level_index),asf_set_ls%asf(level_index)%energy, &
                            leading_level_labels(level_index)(1:label_length)
                    write(ls_expansion_unit,"(7F11.8)")                                       &
                        (asf_set_ls%asf(level_index)%eigenvector(ls_csf_index), ls_csf_index=1,asf_set_ls%csf_set_ls%ls_csf_count)
                end if
                call profile_emit("vector_write",phase_start,symmetry_block_index,level_index)
            end do
            phase_start=profile_time()
            call release_ls_expansion(asf_set_ls)
            deallocate(ranked_component_values)
            deallocate(ranked_ls_weights)
            deallocate(ranked_csf_indices)
            deallocate(reported_ls_csf_indices)
            deallocate(rankings)
            call profile_emit("release",phase_start,symmetry_block_index)
        end do
        if (transformation_output_mode /= 0) call close_transformation_cache(transformation_output_mode)
        deallocate(retained_csf_mask)
        if(write_csf_list == 1) call profile_file_size("csf_bytes",ls_csf_output_unit)
        if (ls_csf_output_unit /= -1) close(ls_csf_output_unit)
        ls_csf_output_unit = -1
        ! 2017
        if (write_unique_labels == 1) then
            phase_start=profile_time()
            call assign_unique_lsj_labels(lsj_label_unit, unique_summary_unit, unique_label_unit)
            call profile_emit("unique_total",phase_start)
            call profile_file_size("unique_summary_bytes",unique_summary_unit)
            call profile_file_size("unique_label_bytes",unique_label_unit)
            close(unique_summary_unit)
            close(unique_label_unit)
        end if
        ! 2017
        call profile_file_size("label_bytes",lsj_label_unit)
        close(lsj_label_unit)
        if(write_ls_expansion == 1) write(ls_expansion_unit,"(A)") "**"
        if(write_ls_expansion == 1) call profile_file_size("vector_bytes",ls_expansion_unit)
        if (ls_expansion_unit /= -1) close(ls_expansion_unit)
        ls_expansion_unit = -1
        deallocate(jj_intermediate_two_j)
        return
    end subroutine run_ls_coupling_conversion

    !     Encording all CSF in LS - coupling.
    !
    !     Rules for encoding
    !        1. All blanks deleted
    !        2. If Qi=1, omit Qi
    !        3. If Qi=1 or Qi>=4l+1, omit ALFAi
    !        4. If i=1 or (Qi=4l+2 and i<>m), insert '.'; else _BETAi.
    !
    subroutine pack_ls_csf_label(csf_set_ls,csf_index,packed_csf_label)
        ! Procedure interfaces
        use, intrinsic :: iso_fortran_env, only: output_unit
        use ls_jj_subshell_terms, only: subshell_term_ls
        use pack_ls_subshell_label_interface, only: pack_ls_subshell_label
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        type(csf_basis_ls), intent(in) :: csf_set_ls
        integer, intent(in)            :: csf_index
        character(len=164), intent(out) :: packed_csf_label
        integer                                 :: occupied_shell_index, shell_index, occupied_shell_count, &
            source_shell_index, subshell_term_count
        integer, pointer          :: occupied_shell_indices(:)
        type(subshell_term_ls)    :: subshell_terms(120)
        integer                   :: shell_occupations(18)
        character(len=4)                        :: shell_term_label, intermediate_term_label
        character(len=4),pointer  :: shell_term_labels(:), intermediate_term_labels(:)
        character(len=3)         :: coupling_labels(35)
        character(len=3)          :: subshell_labels(18)
        character(len=2)                        :: principal_n_text
        character(len=164)                       :: packed_label
        character(len=3), pointer :: nl_labels(:)
        character(len=1)       :: orbital_letters(0:20)

        ! Initial values
        data orbital_letters /"s","p","d","f","g","h","i","k","l","m","n", &
            "o","q","r","t","u","v","w","x","y","z"/
        occupied_shell_count = 0
        allocate(occupied_shell_indices(csf_set_ls%shell_count))
        allocate(shell_term_labels(csf_set_ls%shell_count))
        allocate(intermediate_term_labels(csf_set_ls%shell_count))
        do shell_index = csf_set_ls%closed_shell_count+1, csf_set_ls%shell_count
            if (csf_set_ls%csf(csf_index)%occupation(shell_index) > 0) then
                occupied_shell_count = occupied_shell_count +1;        occupied_shell_indices(occupied_shell_count) = shell_index
                call format_ls_csf_label(csf_index,shell_index,shell_term_label,intermediate_term_label)
                shell_term_labels(occupied_shell_count)  = shell_term_label;    intermediate_term_labels(occupied_shell_count) &
                    = intermediate_term_label
            end if
        end do
        allocate(nl_labels(occupied_shell_count))
        do occupied_shell_index = 1,occupied_shell_count
            write(principal_n_text,"(I2)")csf_set_ls%shell(occupied_shell_indices(occupied_shell_index))%n
            nl_labels(occupied_shell_index)(1:2) = principal_n_text(1:2)
            nl_labels(occupied_shell_index)(3:3) = orbital_letters(csf_set_ls%shell(occupied_shell_indices(occupied_shell_index))%l)
        end do
        if(occupied_shell_count > 18) then
            write (output_unit,"(A,I0)") "  occupied_peel_shell_count = ",occupied_shell_count
            stop "pack_ls_csf_label: A"
        end if
        do occupied_shell_index = 1,occupied_shell_count
            source_shell_index = occupied_shell_indices(occupied_shell_index)
            coupling_labels(occupied_shell_index)(1:3) = shell_term_labels(occupied_shell_index)(1:3)
            if(occupied_shell_index > 1) then
                coupling_labels(occupied_shell_index+occupied_shell_count-1)(1:3) = &
                    intermediate_term_labels(occupied_shell_index)(1:3)
            end if
            shell_occupations(occupied_shell_index) = csf_set_ls%csf(csf_index)%occupation(source_shell_index)
            if (occupied_shell_count == 1 .and. coupling_labels(occupied_shell_index)(3:3) /= " ") then
                ! Count allowed terms with the same L and S, even if the output lists only one.
                call enumerate_ls_subshell_terms(csf_set_ls%shell(source_shell_index)%l, shell_occupations(occupied_shell_index), &
                                                subshell_terms, subshell_term_count)
                if (count(subshell_terms(:subshell_term_count)%subshell_two_l == &
                    csf_set_ls%csf(csf_index)%shell_two_l(source_shell_index) .and. &
                    subshell_terms(:subshell_term_count)%subshell_two_s == &
                    csf_set_ls%csf(csf_index)%shell_two_s(source_shell_index)) == 1) coupling_labels(occupied_shell_index)(3:3 &
                        ) = " "
            end if
            subshell_labels(occupied_shell_index)(1:3) = nl_labels(occupied_shell_index)(1:3)
        end do
        call pack_ls_subshell_label(occupied_shell_count,subshell_labels,shell_occupations,coupling_labels,packed_label)
        packed_csf_label = packed_label
        deallocate(nl_labels)
        deallocate(occupied_shell_indices)
        deallocate(shell_term_labels)
        deallocate(intermediate_term_labels)
    end subroutine pack_ls_csf_label

    !     Print all information about the single CSF scheme csf_set in
    !     a nead format on stream.
    !
    subroutine write_jj_csf(csf_index,csf_number_local)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use orbital_csf_basis,           only: orbital_count, orbital_principal_n, orbital_kappa
        use csf_pair_angular_state,             only: core_orbital_count
        use csf_quantum_queries, only: csf_total_j_code, csf_occupation, csf_subshell_quantum_code
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in) :: csf_index, csf_number_local
        integer                                 :: occupied_orbital_index, orbital_index, occupied_orbital_count, text_length
        integer, pointer          :: occupied_orbital_indices(:)
        character(len=4), pointer :: shell_j_labels(:), intermediate_j_labels(:)
        character(len=4)                        :: formatted_j
        character(len=2)                        :: principal_n_text
        character(len=4), pointer ::  orbital_labels(:)
        character(len=1)       :: orbital_letters(0:20)
        integer :: orbital_l

        ! Initial values
        data orbital_letters /"s","p","d","f","g","h","i","k","l","m","n", &
            "o","q","r","t","u","v","w","x","y","z"/
        occupied_orbital_count = 0
        allocate(occupied_orbital_indices(orbital_count))
        allocate(shell_j_labels(orbital_count))
        allocate(intermediate_j_labels(orbital_count))
        do orbital_index = core_orbital_count+1, orbital_count
            if (csf_occupation(orbital_index,csf_index) > 0) then
                occupied_orbital_count = occupied_orbital_count +1
                occupied_orbital_indices(occupied_orbital_count) = orbital_index
                if (csf_subshell_quantum_code(3,orbital_index,csf_index)-1 == 0) then
                    shell_j_labels(occupied_orbital_count) = "    "
                else
                    call format_half_integer(csf_subshell_quantum_code(3,orbital_index,csf_index)-1,formatted_j,text_length)
                    shell_j_labels(occupied_orbital_count) = formatted_j(1:text_length)
                end if
                if (jj_intermediate_two_j(orbital_index,csf_index) == 0) then
                    intermediate_j_labels(occupied_orbital_count) = "     "
                else
                    call format_half_integer(jj_intermediate_two_j(orbital_index,csf_index),formatted_j,text_length)
                    intermediate_j_labels(occupied_orbital_count) =  formatted_j(1:text_length)
                end if
            end if
        end do
        allocate(orbital_labels(occupied_orbital_count))
        do occupied_orbital_index = 1,occupied_orbital_count
            write(principal_n_text,"(I2)")orbital_principal_n(occupied_orbital_indices(occupied_orbital_index))
            orbital_labels(occupied_orbital_index)(1:2) = principal_n_text(1:2)
            orbital_l = ((iabs(orbital_kappa(occupied_orbital_indices(occupied_orbital_index)))*2)-1+    &
                orbital_kappa(occupied_orbital_indices(occupied_orbital_index))/iabs(orbital_kappa(occupied_orbital_indices &
                    (occupied_orbital_index))))/2
            orbital_labels(occupied_orbital_index)(3:3) = orbital_letters(orbital_l)
            if(orbital_kappa(occupied_orbital_indices(occupied_orbital_index)) <= 0) then
                orbital_labels(occupied_orbital_index)(4:4) = " "
            else
                orbital_labels(occupied_orbital_index)(4:4) = "-"
            end if
        end do
        write(output_unit,'(4x,i9,")",6(a4,"(",i2,")",2x),:,/,(14x,6(a4,"(",i2,")",2x)))') &
                csf_number_local,(orbital_labels(occupied_orbital_index), &
            csf_occupation(occupied_orbital_indices(occupied_orbital_index),csf_index),occupied_orbital_index=1, &
                occupied_orbital_count)
        write(output_unit,'(12x,6(6x,a4),:,/,(12x,6(6x,a4)))')(shell_j_labels(occupied_orbital_index), &
            occupied_orbital_index=1,occupied_orbital_count)
        call format_half_integer(csf_total_j_code(csf_index)-1,formatted_j,text_length)
        write(output_unit,'(31x,a4,4(6x,a5),:,/,(24x,5(6x,a5)))') &
                (intermediate_j_labels(occupied_orbital_index),occupied_orbital_index=2, &
            occupied_orbital_count-1),formatted_j(1:text_length)
        deallocate(occupied_orbital_indices)
        deallocate(shell_j_labels)
        deallocate(intermediate_j_labels)
    end subroutine write_jj_csf

    !     Print all information about the single CSF scheme csf_set in
    !     a nead format on stream.
    !
    subroutine write_ls_csf(destination_unit,csf_set_ls,csf_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)            :: destination_unit, csf_index
        type(csf_basis_ls), intent(in) :: csf_set_ls
        integer                                 :: occupied_shell_index, shell_index, occupied_shell_count, text_length
        integer, pointer          :: occupied_shell_indices(:)
        character(len=4)                        :: shell_term_label, intermediate_term_label
        character(len=4),pointer  :: shell_term_labels(:), intermediate_term_labels(:)
        character(len=4)                        :: formatted_j
        character(len=2)                        :: principal_n_text
        character(len=3), pointer :: nl_labels(:)
        character(len=1)       :: orbital_letters(0:20)

        ! Initial values
        data orbital_letters /"s","p","d","f","g","h","i","k","l","m","n", &
            "o","q","r","t","u","v","w","x","y","z"/
        occupied_shell_count = 0
        allocate(occupied_shell_indices(csf_set_ls%shell_count))
        allocate(shell_term_labels(csf_set_ls%shell_count))
        allocate(intermediate_term_labels(csf_set_ls%shell_count))
        do shell_index = csf_set_ls%closed_shell_count+1, csf_set_ls%shell_count
            if (csf_set_ls%csf(csf_index)%occupation(shell_index) > 0) then
                occupied_shell_count = occupied_shell_count +1;        occupied_shell_indices(occupied_shell_count) = shell_index
                call format_ls_csf(csf_index,shell_index,shell_term_label,intermediate_term_label)
                shell_term_labels(occupied_shell_count)  = shell_term_label;    intermediate_term_labels(occupied_shell_count) &
                    = intermediate_term_label
            end if
        end do
        allocate(nl_labels(occupied_shell_count))
        do occupied_shell_index = 1,occupied_shell_count
            write(principal_n_text,"(I2)")csf_set_ls%shell(occupied_shell_indices(occupied_shell_index))%n
            nl_labels(occupied_shell_index)(1:2) = principal_n_text(1:2)
            nl_labels(occupied_shell_index)(3:3) = orbital_letters(csf_set_ls%shell(occupied_shell_indices(occupied_shell_index))%l)
        end do
        if (destination_unit == output_unit) then
            write(destination_unit,'(i10,")",4x,7(a3,"(",i2,")",2x),:,/,(15x,7(a3,"(",i2,")",2x)))') &
                csf_index,(nl_labels(occupied_shell_index), &
                csf_set_ls%csf(csf_index)%occupation(occupied_shell_indices(occupied_shell_index)),occupied_shell_index=1, &
                    occupied_shell_count)
            call format_half_integer(csf_set_ls%csf(csf_index)%two_j,formatted_j,text_length)
            write(destination_unit,'(14x,7(5x,a4),:,/,(14x,7(5x,a4)))') &
                (shell_term_labels(occupied_shell_index),occupied_shell_index=1, &
                occupied_shell_count),(intermediate_term_labels(occupied_shell_index),occupied_shell_index=2,occupied_shell_count),&
                formatted_j(1:text_length)
        else
            write(destination_unit,'(8(1x,a3,"(",i2,")"))')(nl_labels(occupied_shell_index),                         &
                csf_set_ls%csf(csf_index)%occupation(occupied_shell_indices(occupied_shell_index)),occupied_shell_index=1, &
                    occupied_shell_count)
            call format_half_integer(csf_set_ls%csf(csf_index)%two_j,formatted_j,text_length)
            write(destination_unit,'(1x,15(a4))')(shell_term_labels(occupied_shell_index),occupied_shell_index=1, &
                occupied_shell_count),(intermediate_term_labels(occupied_shell_index),occupied_shell_index=2,occupied_shell_count)
        end if
        deallocate(nl_labels)
        deallocate(occupied_shell_indices)
        deallocate(shell_term_labels)
        deallocate(intermediate_term_labels)
    end subroutine write_ls_csf

    ! Print all information about the CSF scheme csf_set in a nead
    ! format on stream.
    !
    subroutine write_ls_csf_list(output_unit,csf_set_ls,wrote_first_level)
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)            :: output_unit
        type(csf_basis_ls), intent(in) :: csf_set_ls
        integer, intent(in)            :: wrote_first_level
        integer                                  :: core_shell_index, label_index
        character (len=2)                        :: principal_n_text
        character (len=3), pointer :: core_shell_labels(:)
        character (len=1)       :: orbital_letters(0:20)

        integer :: ls_csf_index
        ! Initial values
        data orbital_letters /"s","p","d","f","g","h","i","k","l","m","n", &
            "o","q","r","t","u","v","w","x","y","z"/
        if(wrote_first_level == 0) then
            write(output_unit,*) " "
            allocate(core_shell_labels(csf_set_ls%closed_shell_count))
            do core_shell_index = 1,csf_set_ls%closed_shell_count
                write(principal_n_text,"(I2)")csf_set_ls%shell(core_shell_index)%n
                core_shell_labels(core_shell_index)(1:2) = principal_n_text(1:2)
                core_shell_labels(core_shell_index)(3:3) = orbital_letters(csf_set_ls%shell(core_shell_index)%l)
            end do
            write(output_unit,'(18(1x,a3))')(core_shell_labels(label_index),label_index=1,csf_set_ls%closed_shell_count)
            deallocate(core_shell_labels)
        end if
        do ls_csf_index = 1,csf_set_ls%ls_csf_count
            call write_ls_csf(output_unit,csf_set_ls,ls_csf_index)
        end do
        write(output_unit,*) "*"
    end subroutine write_ls_csf_list

    !     This subroutine fills up the variable asf_set_LS%csf_set_LS
    !     with data generated using the one from asf_set%csf_set.
    !
    !     This subroutine contains the following internal subroutines:
    !          * subroutine            setLS_action
    !          * subroutine            setLS_add_quantum_numbers
    !          * recursive subroutine  setLS_job_count
    !          * function              setLS_equivalent_csfs
    !
    subroutine build_ls_basis(retained_csf_mask,first_csf_index,last_csf_index)
        ! Module dependencies
        use atomic_calculation_state,           only: electron_count
        use orbital_csf_basis,           only: orbital_count, orbital_principal_n, orbital_kappa, csf_count
        use csf_pair_angular_state,             only: core_orbital_count
        use csf_quantum_queries, only: csf_total_j_code, csf_occupation
        implicit none (type, external)

        ! Arguments and local declarations
        save  ! Preserve the legacy serial controller workspace.
        integer, intent(in)  :: retained_csf_mask(:)
        integer, intent(in)  :: first_csf_index, last_csf_index
        type(nonrelativistic_subshell_label), pointer :: unique_shell_labels(:)
        integer, pointer  :: ls_nl_codes(:), jj_nl_codes(:)
        type(lsj_list)                  :: representative_csfs
        integer :: ls_shell_index, comparison_orbital_index, jj_csf_index, earlier_jj_csf_index, representative_csf_index, &
            next_ls_csf_index
        integer :: generated_csf_count, basis_action
        logical :: is_new_entry, found_parent_minus, found_parent_plus
        integer, pointer :: ls_occupations(:)
        integer, pointer :: shell_two_l(:), shell_two_s(:), coupled_two_l(:), coupled_two_s(:), shell_term_indices(:), &
            shell_two_quasispin(:)
        integer                        :: target_two_j
        integer :: jj_orbital_index, representative_list_index, allocated_ls_csf_index
        asf_set_ls%csf_set_ls%number_of_electrons = electron_count
        ! 1. define  nl, parent
        allocate(unique_shell_labels(orbital_count));  allocate(ls_nl_codes(orbital_count));  allocate(jj_nl_codes(orbital_count))
        jj_nl_codes = 0;  ls_nl_codes = 0
        asf_set_ls%csf_set_ls%shell_count = 0
        do jj_orbital_index = 1, orbital_count, 1
            jj_nl_codes(jj_orbital_index) = orbital_principal_n(jj_orbital_index)*100 +                              &
                ((iabs(orbital_kappa(jj_orbital_index))*2)-1+orbital_kappa(jj_orbital_index)/iabs &
                    (orbital_kappa(jj_orbital_index)))/2
            is_new_entry = .true.
            do comparison_orbital_index = 1, jj_orbital_index-1, 1
                if(jj_nl_codes(jj_orbital_index) == jj_nl_codes(comparison_orbital_index)) is_new_entry = .false.
            end do
            if(is_new_entry) then
                asf_set_ls%csf_set_ls%shell_count = asf_set_ls%csf_set_ls%shell_count + 1
                unique_shell_labels(asf_set_ls%csf_set_ls%shell_count)%n = orbital_principal_n(jj_orbital_index)
                unique_shell_labels(asf_set_ls%csf_set_ls%shell_count)%l=                &
                    ((iabs(orbital_kappa(jj_orbital_index))*2)-1+orbital_kappa(jj_orbital_index)/iabs &
                        (orbital_kappa(jj_orbital_index)))/2
                ls_nl_codes(asf_set_ls%csf_set_ls%shell_count) = jj_nl_codes(jj_orbital_index)
            end if
        end do
        allocate(asf_set_ls%csf_set_ls%shell(asf_set_ls%csf_set_ls%shell_count))
        allocate(asf_set_ls%csf_set_ls%parent(asf_set_ls%csf_set_ls%shell_count))
        do ls_shell_index=1, asf_set_ls%csf_set_ls%shell_count, 1
            asf_set_ls%csf_set_ls%shell(ls_shell_index) = unique_shell_labels(ls_shell_index)
        end do
        deallocate(unique_shell_labels)
        ! begin find parent
        do ls_shell_index = 1, asf_set_ls%csf_set_ls%shell_count, 1
            found_parent_minus = .false.;  found_parent_plus = .false.
            do comparison_orbital_index = 1, orbital_count, 1
                if(ls_nl_codes(ls_shell_index) == jj_nl_codes(comparison_orbital_index)) then
                    if(orbital_kappa(comparison_orbital_index) > 0) then
                        found_parent_minus = .true.
                        asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_minus = comparison_orbital_index
                    else
                        found_parent_plus = .true.
                        asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_plus  = comparison_orbital_index
                    end if
                end if
            end do
            if(.not.found_parent_plus)  &
                asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_plus = 0
            if(.not.found_parent_minus)  &
                asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_minus = 0
        end do
        ! end find parent  --------------------
        !
        ! 2. define the number of "core" shells
        !    (the LS shell is supposed to be "core" if:
        !    1. l=0 and corresponding jj subshell is "core"
        !    2. l<>0 l+ and l - "core" subshells            )
        asf_set_ls%csf_set_ls%closed_shell_count=0
        do ls_shell_index=1, asf_set_ls%csf_set_ls%shell_count, 1
            if(asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_minus <= core_orbital_count &
                .and.                                                       &
                asf_set_ls%csf_set_ls%parent(ls_shell_index)%parent_plus <= core_orbital_count) &
                asf_set_ls%csf_set_ls%closed_shell_count = asf_set_ls%csf_set_ls%closed_shell_count+1
        end do
        ! 3. form the list of "nonequivalent" csfs_jj
        !    (i.e. csfs_jj different in J,parity, or
        !     some l's occupation numbers Ni = N_(i+) + N_(i-))
        allocate(representative_csfs%items(csf_count))
        representative_csfs%list_size = 0
        do jj_csf_index = first_csf_index, last_csf_index
            is_new_entry = .true.
            if(retained_csf_mask(jj_csf_index) == 1) then
                do earlier_jj_csf_index = first_csf_index , jj_csf_index - 1
                    if(retained_csf_mask(earlier_jj_csf_index) == 1) then
                        if(are_ls_csfs_equivalent(jj_csf_index,earlier_jj_csf_index)) then
                            is_new_entry = .false.
                            exit
                        end if
                    end if
                end do
                if(is_new_entry) then
                    representative_csfs%list_size = representative_csfs%list_size + 1
                    representative_csfs%items(representative_csfs%list_size) = jj_csf_index
                end if
            end if
        end do
        ! 4. for each nonequivalent csf_jj find all the csfs_LS
        !
        !     To avoid the dependency on the number of subshells
        !     the recursive subroutine is used
        allocate(shell_two_l(asf_set_ls%csf_set_ls%shell_count))
        allocate(coupled_two_l(asf_set_ls%csf_set_ls%shell_count))
        allocate(shell_two_s(asf_set_ls%csf_set_ls%shell_count))
        allocate(coupled_two_s(asf_set_ls%csf_set_ls%shell_count))
        allocate(shell_two_quasispin(asf_set_ls%csf_set_ls%shell_count))
        allocate(shell_term_indices(asf_set_ls%csf_set_ls%shell_count))
        allocate(ls_occupations(asf_set_ls%csf_set_ls%shell_count))
        ! 4.1 - find the number of csfs_LS
        asf_set_ls%csf_set_ls%ls_csf_count = 0
        do representative_list_index=1, representative_csfs%list_size, 1
            ! set the variable for conviniency ...
            representative_csf_index = representative_csfs%items(representative_list_index)
            target_two_j = csf_total_j_code(representative_csf_index)-1
            ! define the occupation numbers
            do ls_shell_index = 1, asf_set_ls%csf_set_ls%shell_count, 1
                ls_occupations(ls_shell_index) = 0
                do comparison_orbital_index = 1, orbital_count, 1
                    if(ls_nl_codes(ls_shell_index) == jj_nl_codes(comparison_orbital_index))       &
                        ls_occupations(ls_shell_index)=ls_occupations(ls_shell_index)+csf_occupation(comparison_orbital_index, &
                            representative_csf_index)
                end do  !isubc2
            end do  !isubc
            generated_csf_count = 0;    basis_action = 1
            call count_ls_basis_jobs(1, generated_csf_count)
            asf_set_ls%csf_set_ls%ls_csf_count=asf_set_ls%csf_set_ls%ls_csf_count + generated_csf_count
        end do
        ! 4.2 - fill up the csf_LS arrays with the corresponding quantum numbers
        ! 4.2.1  allocate the arrays
        allocate(asf_set_ls%csf_set_ls%csf(asf_set_ls%csf_set_ls%ls_csf_count))
        do allocated_ls_csf_index = 1, asf_set_ls%csf_set_ls%ls_csf_count, 1
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%occupation(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%seniority(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%w(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%shell_two_l(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%shell_two_s(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%intermediate_two_l(asf_set_ls%csf_set_ls%shell_count))
            allocate(asf_set_ls%csf_set_ls%csf(allocated_ls_csf_index)%intermediate_two_s(asf_set_ls%csf_set_ls%shell_count))
        end do
        ! 4.2.2 - fill them with quantum numbers
        next_ls_csf_index = 0
        do representative_list_index=1, representative_csfs%list_size, 1
            ! set the variable for conveniency ...
            representative_csf_index = representative_csfs%items(representative_list_index)
            target_two_j = csf_total_j_code(representative_csf_index)-1
            do ls_shell_index = 1, asf_set_ls%csf_set_ls%shell_count, 1
                ls_occupations(ls_shell_index)=0
                do comparison_orbital_index = 1, orbital_count, 1
                    if(ls_nl_codes(ls_shell_index) == jj_nl_codes(comparison_orbital_index))            &
                        ls_occupations(ls_shell_index)=ls_occupations(ls_shell_index)+csf_occupation(comparison_orbital_index, &
                            representative_csf_index)
                end do  !isubc2
            end do  !isubc
            basis_action = 2
            call count_ls_basis_jobs(1, generated_csf_count)
        end do
        deallocate(representative_csfs%items)
        deallocate(ls_nl_codes);  deallocate(jj_nl_codes)
        deallocate(shell_two_quasispin);   deallocate(shell_term_indices);    deallocate(ls_occupations)
        deallocate(shell_two_l);  deallocate(coupled_two_l);  deallocate(shell_two_s)
        deallocate(coupled_two_s)
    contains

        ! The subroutine defines the "action" of subroutine
        ! setLS_job_count: whether it counts the number
        ! of csfs_LS (asf_set_LS%csf_set_LS%novcsf) or fills the
        ! arrays of wave functions in LS coupling with
        ! asf_set_LS%csf_set_LS%csf(...) with the corresponding
        ! quantum nubers.
        !
        subroutine apply_ls_basis_action(basis_action,generated_csf_count)
            implicit none (type, external)

            ! Local declarations
            save  ! Preserve the legacy serial controller workspace.

            ! Arguments
            integer :: basis_action, generated_csf_count
            if (basis_action == 1) then
                generated_csf_count = generated_csf_count + 1
            else
                call add_ls_quantum_numbers()
            end if
        end subroutine apply_ls_basis_action

        !     The subroutine adds quantum numbers stored in temprorary arrays
        !     Li, Si, L_i, S_i, w, Q to the corresponding arrays
        !     of asf_set_LS%csf_set_LS%csf() (i.e. to the arrays of
        !     corresponding quantum numbers of the wave function in LS
        !     coupling).
        !
        subroutine add_ls_quantum_numbers()
            ! Module dependencies
            use csf_quantum_queries, only: csf_parity_code
            implicit none (type, external)

            ! Local declarations
            save  ! Preserve the legacy serial controller workspace.
            integer :: shell_index
            next_ls_csf_index = next_ls_csf_index + 1
            if(next_ls_csf_index  >  asf_set_ls%csf_set_ls%ls_csf_count) then
                stop "add_ls_quantum_numbers(): program stop A."
            end if
            asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%two_j = target_two_j
            if (csf_parity_code(representative_csf_index) == 1) then
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%parity = "+"
            else if (csf_parity_code(representative_csf_index) == -1) then
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%parity = "-"
            end if
            do shell_index = 1, asf_set_ls%csf_set_ls%shell_count, 1
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%occupation(shell_index) =        &
                    ls_occupations(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%shell_two_l(shell_index)  = shell_two_l(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%shell_two_s(shell_index)  = shell_two_s(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%intermediate_two_l(shell_index) = coupled_two_l(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%intermediate_two_s(shell_index) = coupled_two_s(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%w(shell_index)       = shell_term_indices(shell_index)
                asf_set_ls%csf_set_ls%csf(next_ls_csf_index)%seniority(shell_index) =         &
                    2*asf_set_ls%csf_set_ls%shell(shell_index)%l + 1 - shell_two_quasispin(shell_index)
            end do
        end subroutine add_ls_quantum_numbers

        !     Recursive subroutine for the calculation of the
        !     number of csfs_LS and corresponding quantum numbers.
        !
        recursive subroutine count_ls_basis_jobs(shell_index, generated_csf_count)
            ! Module dependencies
            use, intrinsic :: iso_fortran_env, only: output_unit
            use ls_jj_subshell_terms, only: subshell_term_ls
            use angular_triangle_and_parity, only: satisfies_angular_triangle_and_parity
            implicit none (type, external)

            ! Arguments
            integer :: shell_index, generated_csf_count

            ! Local declarations
            type(subshell_term_ls) :: ls_terms(120)
            integer :: term_index
            integer :: allowed_term_count, refreshed_term_count
            integer :: max_coupled_two_l,min_coupled_two_l,max_coupled_two_s,min_coupled_two_s,trial_two_s,trial_two_l
            integer :: l_shell, subshell_occupation
            if(shell_index>(asf_set_ls%csf_set_ls%shell_count) .or. shell_index<1) then
                write (output_unit,"(A,I0)") "  ls_shell_index = ",shell_index
                stop "count_ls_basis_jobs(): program stop A."
            end if
            if(shell_index<=asf_set_ls%csf_set_ls%shell_count) then
                if(ls_occupations(shell_index)==0) then
                    if(shell_index>1) then
                        shell_two_l(shell_index)  = 0;          coupled_two_l(shell_index) = coupled_two_l(shell_index-1)
                        shell_two_s(shell_index)  = 0;          coupled_two_s(shell_index) = coupled_two_s(shell_index-1)
                        if(shell_index < asf_set_ls%csf_set_ls%shell_count) then
                            call count_ls_basis_jobs(shell_index + 1, generated_csf_count)
                        else
                            if(satisfies_angular_triangle_and_parity(coupled_two_s(shell_index),coupled_two_l(shell_index), &
                                target_two_j)==1) &
                                call apply_ls_basis_action(basis_action, generated_csf_count) !rez=rez+1
                        end if
                    else
                        shell_two_l(shell_index)  = 0;          coupled_two_l(shell_index) = 0
                        shell_two_s(shell_index)  = 0;          coupled_two_s(shell_index) = 0
                        !  Modification for configurations with empty 1s subshell
                        call count_ls_basis_jobs(shell_index + 1, generated_csf_count)
                    end if
                else
                    subshell_occupation = ls_occupations(shell_index)
                    l_shell = asf_set_ls%csf_set_ls%shell(shell_index)%l
                    call enumerate_ls_subshell_terms(l_shell,subshell_occupation,ls_terms,allowed_term_count)
                    do term_index=1, allowed_term_count, 1
                        subshell_occupation = ls_occupations(shell_index)
                        l_shell = asf_set_ls%csf_set_ls%shell(shell_index)%l
                        call enumerate_ls_subshell_terms(l_shell,subshell_occupation,ls_terms,refreshed_term_count)
                        shell_two_l(shell_index)  = ls_terms(term_index)%subshell_two_l
                        shell_two_s(shell_index)  = ls_terms(term_index)%subshell_two_s
                        shell_term_indices(shell_index)   = ls_terms(term_index)%term_index
                        shell_two_quasispin(shell_index)   = ls_terms(term_index)%subshell_two_quasispin
                        if(shell_index==1) then
                            coupled_two_l(shell_index) = ls_terms(term_index)%subshell_two_l
                            coupled_two_s(shell_index) = ls_terms(term_index)%subshell_two_s
                            if(asf_set_ls%csf_set_ls%shell_count>1) then
                                call count_ls_basis_jobs(shell_index + 1, generated_csf_count)
                            else
                                if(satisfies_angular_triangle_and_parity(coupled_two_s(shell_index), &
                                    coupled_two_l(shell_index),target_two_j)==1) &
                                    call apply_ls_basis_action(basis_action, generated_csf_count) !rez=rez+1
                            end if
                        else
                            max_coupled_two_l=coupled_two_l(shell_index-1)+shell_two_l(shell_index)
                            min_coupled_two_l=abs(coupled_two_l(shell_index-1)-shell_two_l(shell_index))
                            max_coupled_two_s=coupled_two_s(shell_index-1)+shell_two_s(shell_index)
                            min_coupled_two_s=abs(coupled_two_s(shell_index-1)-shell_two_s(shell_index))
                            do trial_two_l = min_coupled_two_l, max_coupled_two_l, 2
                                coupled_two_l(shell_index) = trial_two_l
                                do trial_two_s = min_coupled_two_s, max_coupled_two_s, 2
                                    coupled_two_s(shell_index) = trial_two_s
                                    if(shell_index<asf_set_ls%csf_set_ls%shell_count) then
                                        call count_ls_basis_jobs(shell_index+1,generated_csf_count)
                                    else
                                        if(satisfies_angular_triangle_and_parity(coupled_two_s(shell_index), &
                                            coupled_two_l(shell_index),target_two_j)==1) &
                                            call apply_ls_basis_action(basis_action, generated_csf_count) ! rez=rez+1
                                    end if
                                end do   ! tempS
                            end do      ! tempL
                        end if
                    end do            ! iterm
                end if
            end if
        end subroutine count_ls_basis_jobs

        !     This subroutine defines the "equivalency" of two csfs_jj
        !     in the sence of generation of csfs_LS
        !     number of csfs_LS and corresponding quantum numbers.
        !
        function are_ls_csfs_equivalent(first_csf_index,second_csf_index)         result(equivalent)
            ! Module dependencies
            use orbital_csf_basis,           only: orbital_count
            use csf_quantum_queries, only: csf_parity_code
            implicit none (type, external)

            ! Arguments
            integer :: first_csf_index, second_csf_index
            logical :: equivalent

            ! Local declarations
            integer :: ls_shell_index, orbital_index, first_ls_occupation, second_ls_occupation
            equivalent= .true.
            if(csf_total_j_code(first_csf_index) /= csf_total_j_code(second_csf_index)) then
                equivalent = .false.
            else if (csf_parity_code(first_csf_index) /= csf_parity_code(second_csf_index)) then
                equivalent = .false.
            else
                do ls_shell_index = asf_set_ls%csf_set_ls%closed_shell_count + 1,  &
                    asf_set_ls%csf_set_ls%shell_count, 1
                    first_ls_occupation = 0;   second_ls_occupation = 0
                    do orbital_index = 1, orbital_count, 1
                        if(ls_nl_codes(ls_shell_index) == jj_nl_codes(orbital_index)) then
                            first_ls_occupation = first_ls_occupation + csf_occupation(orbital_index,first_csf_index)
                            second_ls_occupation = second_ls_occupation + csf_occupation(orbital_index,second_csf_index)
                        end if
                    end do
                    if(first_ls_occupation/=second_ls_occupation) then
                        equivalent=.false.
                        return
                    end if
                end do
            end if
        end function are_ls_csfs_equivalent
    end subroutine build_ls_basis

    !     This procedure return the value of the transformation matrix
    !     from jj- to LS-coupling scheme in the case of any number of
    !     open shells.
    !
    recursive function ls_jj_csf_overlap(jj_csf_index,ls_csf_index)          result(coefficient_value)
        ! Module dependencies
        use orbital_csf_basis,           only: orbital_kappa
        use numeric_constants,          only: zero
        use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: jj_csf_index,ls_csf_index
        real(real64)        :: coefficient_value

        ! Local declarations
        integer :: peel_shell_count, shell_number, lower_j_orbital_index, upper_j_orbital_index, &
            lower_orbital_two_j, lower_occupation, lower_two_quasispin, lower_term_two_j,                 &
            upper_orbital_two_j, upper_occupation, upper_two_quasispin, upper_term_two_j, first_peel_coupled_two_j,                &
            l_shell, ls_occupation, ls_term_index, ls_two_quasispin, ls_term_two_l, ls_term_two_s
        shell_number=asf_set_ls%csf_set_ls%closed_shell_count+1
        lower_j_orbital_index=asf_set_ls%csf_set_ls%parent(shell_number)%parent_minus
        upper_j_orbital_index =asf_set_ls%csf_set_ls%parent(shell_number)%parent_plus
        if (lower_j_orbital_index+1 /= upper_j_orbital_index .and.  &
            lower_j_orbital_index*upper_j_orbital_index  /= 0) then
            stop "ls_jj_csf_overlap(): program stop A."
        end if
        if (lower_j_orbital_index == 0) then
            lower_orbital_two_j = iabs(orbital_kappa(upper_j_orbital_index))*2 - 3
            lower_occupation  = 0;    lower_term_two_j = 0;   lower_two_quasispin = (lower_orbital_two_j + 1)/2
        else
            lower_orbital_two_j  = iabs(orbital_kappa(lower_j_orbital_index))*2 - 1
            lower_occupation   = csf_occupation(lower_j_orbital_index,jj_csf_index)
            lower_two_quasispin   = (lower_orbital_two_j +1)/2 - csf_subshell_quantum_code(1,lower_j_orbital_index,jj_csf_index)
            lower_term_two_j = csf_subshell_quantum_code(3,lower_j_orbital_index,jj_csf_index)-1
            first_peel_coupled_two_j       = jj_intermediate_two_j(lower_j_orbital_index,jj_csf_index)
        end if
        if (upper_j_orbital_index == 0) then
            upper_orbital_two_j = iabs(orbital_kappa(lower_j_orbital_index))*2 + 1
            upper_occupation  = 0;    upper_term_two_j = 0;   upper_two_quasispin = (upper_orbital_two_j + 1)/2
        else
            upper_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            upper_occupation   = csf_occupation(upper_j_orbital_index,jj_csf_index)
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,upper_j_orbital_index,jj_csf_index)
            upper_term_two_j = csf_subshell_quantum_code(3,upper_j_orbital_index,jj_csf_index)-1
            first_peel_coupled_two_j       = jj_intermediate_two_j(upper_j_orbital_index,jj_csf_index)
        end if
        l_shell=asf_set_ls%csf_set_ls%shell(shell_number)%l
        ls_occupation   =asf_set_ls%csf_set_ls%csf(ls_csf_index)%occupation(shell_number)
        ls_term_index    =asf_set_ls%csf_set_ls%csf(ls_csf_index)%w(shell_number)
        ls_two_quasispin    =2*l_shell+1-                                              &
            asf_set_ls%csf_set_ls%csf(ls_csf_index)%seniority(shell_number)
        ls_term_two_l     = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_l(shell_number)
        ls_term_two_s     = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_s(shell_number)
        coefficient_value = ls_jj_recoupling_coefficient(l_shell,ls_occupation,ls_term_index,ls_two_quasispin,ls_term_two_l, &
            ls_term_two_s,first_peel_coupled_two_j, &
            lower_orbital_two_j,lower_occupation,lower_two_quasispin,lower_term_two_j,   &
            upper_orbital_two_j,upper_two_quasispin,upper_term_two_j)
        if (abs(coefficient_value) > coefficient_threshold) then
            peel_shell_count =                                                 &
                asf_set_ls%csf_set_ls%shell_count - asf_set_ls%csf_set_ls%closed_shell_count
            if (peel_shell_count == 1) then
                coefficient_value = coefficient_value
            else if (peel_shell_count >= 2) then
                do shell_number = asf_set_ls%csf_set_ls%closed_shell_count + 2,         &
                    asf_set_ls%csf_set_ls%shell_count
                    if (abs(coefficient_value) > coefficient_threshold) then
                        coefficient_value = coefficient_value * ls_jj_shell_recoupling_factor(shell_number,jj_csf_index, &
                            & ls_csf_index)
                    end if
                end do
            else
                coefficient_value = zero
            end if
        else
            coefficient_value = zero
        end if
    end function ls_jj_csf_overlap

    !     Return the value of main part of the transformation matrix from
    !     jj- to LS-coupling scheme in the case of any number of open
    !     shells.
    !
    recursive function ls_jj_shell_recoupling_factor(shell_number,jj_csf_index,ls_csf_index)   result(coefficient_value)
        ! Module dependencies
        use orbital_csf_basis,           only: orbital_kappa
        use numeric_constants,          only: zero, one
        use wigner_6j_triangle_selection, only: allows_wigner_6j_triangles
        use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code
        use wigner_9j, only: wigner_9j_value
        use wigner_6j, only: wigner_6j_value
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: shell_number,jj_csf_index,ls_csf_index
        real(real64)        :: coefficient_value

        ! Local declarations
        real(real64) :: recoupling_sum, wigner_6j_coefficient, wigner_9j_coefficient
        integer      :: triangles_allowed, lower_j_orbital_index, upper_j_orbital_index,   &
            previous_last_jj_orbital,                        &
            lower_orbital_two_j, lower_occupation, lower_two_quasispin,           &
            upper_orbital_two_j, upper_occupation, upper_two_quasispin,              &
            min_shell_two_j, max_shell_two_j, lower_term_two_j,          &
            upper_term_two_j, shell_two_j, through_shell_two_j, through_lower_two_j, previous_shell_two_j, &
            l_shell, ls_occupation, ls_term_index, ls_two_quasispin, shell_two_l, shell_two_s,    &
            through_shell_two_l, through_shell_two_s, previous_shell_two_l, previous_shell_two_s
        coefficient_value     = zero;      recoupling_sum = zero
        lower_j_orbital_index = asf_set_ls%csf_set_ls%parent(shell_number)%parent_minus
        upper_j_orbital_index  = asf_set_ls%csf_set_ls%parent(shell_number)%parent_plus
        if (lower_j_orbital_index+1 /= upper_j_orbital_index .and.  &
            lower_j_orbital_index*upper_j_orbital_index  /= 0) then
            stop "tranLSjjmp(): program stop A."
        end if
        previous_last_jj_orbital=asf_set_ls%csf_set_ls%parent(shell_number-1)%parent_plus
        if (previous_last_jj_orbital == 0) then
            previous_last_jj_orbital =                                            &
                asf_set_ls%csf_set_ls%parent(shell_number-1)%parent_minus
        end if
        if (lower_j_orbital_index == 0) then
            lower_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            lower_occupation   = 0;    lower_term_two_j = 0;    lower_two_quasispin = (lower_orbital_two_j + 1)/2
            through_lower_two_j    = jj_intermediate_two_j(previous_last_jj_orbital,jj_csf_index)
        else
            lower_orbital_two_j  = iabs(orbital_kappa(lower_j_orbital_index))*2 - 1
            lower_occupation   = csf_occupation(lower_j_orbital_index,jj_csf_index)
            lower_two_quasispin   = (lower_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,lower_j_orbital_index,jj_csf_index)
            lower_term_two_j = csf_subshell_quantum_code(3,lower_j_orbital_index,jj_csf_index)-1
            through_lower_two_j    = jj_intermediate_two_j(lower_j_orbital_index,jj_csf_index)
        end if
        if (upper_j_orbital_index == 0) then
            upper_orbital_two_j  = iabs(orbital_kappa(lower_j_orbital_index))*2 - 1
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2
            upper_occupation   = 0;         upper_term_two_j = 0;         through_shell_two_j   = through_lower_two_j
        else
            upper_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            upper_occupation   = csf_occupation(upper_j_orbital_index,jj_csf_index)
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,upper_j_orbital_index,jj_csf_index)
            upper_term_two_j = csf_subshell_quantum_code(3,upper_j_orbital_index,jj_csf_index)-1
            through_shell_two_j     = jj_intermediate_two_j(upper_j_orbital_index,jj_csf_index)
        end if
        min_shell_two_j = iabs(lower_term_two_j - upper_term_two_j);   max_shell_two_j = lower_term_two_j + upper_term_two_j
        l_shell = asf_set_ls%csf_set_ls%shell(shell_number)%l
        ls_occupation    = asf_set_ls%csf_set_ls%csf(ls_csf_index)%occupation(shell_number)
        ls_term_index     = asf_set_ls%csf_set_ls%csf(ls_csf_index)%w(shell_number)
        ls_two_quasispin     = 2 * l_shell + 1 -                                          &
            asf_set_ls%csf_set_ls%csf(ls_csf_index)%seniority(shell_number)
        if (ls_occupation == lower_occupation + upper_occupation .and. ls_occupation == 0) then
            coefficient_value = one
        else if (ls_occupation == lower_occupation + upper_occupation .and. ls_occupation /= 0) then
            shell_two_l = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_l(shell_number)
            shell_two_s = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_s(shell_number)
            through_shell_two_l = asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_l(shell_number)
            through_shell_two_s = asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_s(shell_number)
            if (shell_number == 2) then
                previous_shell_two_j = jj_intermediate_two_j(previous_last_jj_orbital,jj_csf_index)
                previous_shell_two_l =asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_l(shell_number-1)
                previous_shell_two_s =asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_s(shell_number-1)
            else
                previous_shell_two_j =jj_intermediate_two_j(previous_last_jj_orbital,jj_csf_index)
                previous_shell_two_l =asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_l(shell_number-1)
                previous_shell_two_s =asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_s(shell_number-1)
            end if
            do shell_two_j = min_shell_two_j, max_shell_two_j, 2
                triangles_allowed = allows_wigner_6j_triangles(lower_term_two_j,upper_term_two_j,shell_two_j, &
                    through_shell_two_j,previous_shell_two_j,through_lower_two_j)
                if (triangles_allowed /= 0) then
                    call wigner_9j_value(previous_shell_two_l,previous_shell_two_s,previous_shell_two_j,shell_two_l, &
                        shell_two_s,shell_two_j,through_shell_two_l,through_shell_two_s,through_shell_two_j, &
                        1,triangles_allowed,wigner_9j_coefficient)
                    if (triangles_allowed /= 0) then
                        call wigner_6j_value(lower_term_two_j,upper_term_two_j,shell_two_j,through_shell_two_j, &
                            previous_shell_two_j,through_lower_two_j,0,wigner_6j_coefficient)
                        call wigner_9j_value(previous_shell_two_l,previous_shell_two_s,previous_shell_two_j,shell_two_l, &
                            shell_two_s,shell_two_j,through_shell_two_l,through_shell_two_s,through_shell_two_j,&
                            0,triangles_allowed,wigner_9j_coefficient)
                        recoupling_sum = recoupling_sum + (shell_two_j + one) * wigner_6j_coefficient * wigner_9j_coefficient * &
                            ls_jj_recoupling_coefficient(l_shell,ls_occupation,ls_term_index,ls_two_quasispin,shell_two_l, &
                                shell_two_s,shell_two_j, &
                            lower_orbital_two_j,lower_occupation,lower_two_quasispin,lower_term_two_j,    &
                            upper_orbital_two_j,upper_two_quasispin,upper_term_two_j)
                    end if
                end if
            end do
            coefficient_value = recoupling_sum * sqrt((through_lower_two_j+one)*(previous_shell_two_j+one)* &
                (through_shell_two_l+one)*(through_shell_two_s+one))
            if (mod(lower_term_two_j+upper_term_two_j+previous_shell_two_j+through_shell_two_j,4) /= 0) coefficient_value = &
                - coefficient_value
        else
            coefficient_value = zero
        end if
    end function ls_jj_shell_recoupling_factor

    ! Assign unique spectroscopic labels to the saved energy levels.
    !
    subroutine assign_unique_lsj_labels(lsj_label_unit, unique_summary_unit, unique_label_unit)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: iostat_end, error_unit, output_unit
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use input_error_handling, only: fail_input_io
        use iso_fortran_env, only: int32
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: lsj_label_unit, unique_summary_unit, unique_label_unit

        ! Local declarations
        save  ! Preserve the legacy serial controller workspace.

        ! Local constants
        !     The maximum number of levels in the list
        integer, parameter :: level_capacity = 10000
        ! The maximum number of mixing coefficients per ASF expansion
        integer, parameter :: component_capacity = 10000

        ! Local declarations
        character(len=256), pointer :: component_labels(:, :)
        real(real64), pointer       :: component_weights(:, :), component_amplitudes(:, :)
        character(len=3), pointer     :: level_number_text(:)
        character(len=5), pointer     :: level_j_text(:)
        character(len=1), pointer     :: level_parity_text(:)
        character(len=256), pointer   :: assigned_labels(:)
        character(len=256), pointer   :: reordered_labels(:)
        real(real64), pointer         :: level_energies(:), level_weight_percentages(:)
        real(real64), pointer         :: reordered_weights(:), reordered_amplitudes(:)
        integer, pointer           :: level_component_counts(:), unassigned_level_flags(:), level_component_rank_offsets(:)
        character    :: report_header*53
        character    :: record_prefix*7
        character(len=512) :: input_record
        integer :: component_index
        real(real64) :: phase_start
        real(real64) :: largest_leading_weight
        integer      :: io_status, component_count, block_level_count, level_index, candidate_level_index, &
            assigned_label_index, reordered_component_count
        integer      :: unused_component_index, assigned_component_rank, assigned_label_count, chosen_level_index, last_block_flag
        allocate(component_labels(component_capacity,level_capacity))
        allocate(component_weights(component_capacity,level_capacity))
        allocate(component_amplitudes(component_capacity,level_capacity))
        allocate(level_number_text(level_capacity))
        allocate(level_j_text(level_capacity))
        allocate(level_parity_text(level_capacity))
        allocate(reordered_labels(component_capacity))
        allocate(assigned_labels(level_capacity))
        allocate(level_energies(level_capacity))
        allocate(level_weight_percentages(level_capacity))
        allocate(reordered_weights(component_capacity))
        allocate(reordered_amplitudes(component_capacity))
        allocate(level_component_counts(level_capacity))
        allocate(unassigned_level_flags(level_capacity))
        allocate(level_component_rank_offsets(level_capacity))
        rewind(lsj_label_unit,iostat=io_status)
        if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: rewind labels")
        read (lsj_label_unit, "(1A53)", iostat=io_status) report_header
        if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: label header")
        if (len_trim(report_header) == 0) call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: empty label header")
        write(unique_label_unit, "(1A53)") report_header
        last_block_flag = 0
        do while (last_block_flag < 1)
            phase_start=profile_time()
            block_level_count = 0
            last_block_flag = 1
            do
                block_level_count = block_level_count + 1
                if(block_level_count > level_capacity) then
                    write (output_unit,"(A,I0)") "  level_capacity = ",level_capacity
                    call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: level capacity exceeded")
                end if
                read(lsj_label_unit,"(A)",iostat=io_status) input_record
                if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: level record")
                if (len_trim(input_record) < 50) call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: short level record")
                read(input_record,"(A3,A5,5X,A1,8X,F16.9,5X,F7.3)",iostat=io_status)level_number_text(block_level_count), &
                    level_j_text(block_level_count),level_parity_text(block_level_count),level_energies(block_level_count), &
                        level_weight_percentages(block_level_count)
                if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: level fields")
                if (.not. ieee_is_finite(level_energies(block_level_count)) .or. &
                    .not. ieee_is_finite(level_weight_percentages(block_level_count))) &
                    call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: nonfinite level fields")
                component_count = 0
                do
                    component_count = component_count + 1
                    if(component_count > component_capacity) then
                        write (output_unit,"(A,I0)") "  component_capacity = ",component_capacity
                        call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: component capacity exceeded")
                    end if
                    read(lsj_label_unit,"(A)",iostat=io_status) input_record
                    if (io_status == iostat_end) then
                        level_component_counts(block_level_count) = component_count - 1
                        exit
                    end if
                    if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: component record")
                    record_prefix = input_record(1:7)
                    if(record_prefix /= "       ") then
                        backspace(lsj_label_unit,iostat=io_status)
                        if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit, &
                            "assign_unique_lsj_labels: next level backspace")
                        level_component_counts(block_level_count) = component_count - 1
                        exit
                    else if (len_trim(input_record) == 0) then
                        level_component_counts(block_level_count) = component_count - 1
                        last_block_flag = 0
                        exit
                    end if
                    if (len_trim(input_record) < 37) call fail_input_io(0,lsj_label_unit, &
                        "assign_unique_lsj_labels: short component record")
                    read(input_record,"(A7,F12.8,3X,F11.8,3X,A)",iostat=io_status)record_prefix, &
                        component_amplitudes(component_count,block_level_count),component_weights(component_count, &
                            block_level_count),component_labels(component_count,block_level_count)
                    if (io_status /= 0) call fail_input_io(io_status,lsj_label_unit,"assign_unique_lsj_labels: component fields")
                    if (.not. ieee_is_finite(component_amplitudes(component_count,block_level_count)) .or. &
                        .not. ieee_is_finite(component_weights(component_count,block_level_count))) &
                        call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: nonfinite component")
                    if (component_weights(component_count,block_level_count) < 0.0_real64) call fail_input_io(0,lsj_label_unit, &
                        "assign_unique_lsj_labels: negative component weight")
                end do
                if (io_status == iostat_end .or. last_block_flag == 0) exit
            end do
            do level_index = 1, block_level_count
                if (level_component_counts(level_index) < 1) call fail_input_io(0,lsj_label_unit, &
                    "assign_unique_lsj_labels: level without components")
                if (component_weights(1,level_index) <= 0.0_real64) call fail_input_io(0,lsj_label_unit, &
                    "assign_unique_lsj_labels: nonpositive leading weight")
            end do
            call profile_emit("unique_read",phase_start,items=block_level_count)
            phase_start=profile_time()
            assigned_label_count = 0
            unassigned_level_flags = 1
            level_component_rank_offsets = 1
            write(unique_summary_unit,"(A)")                                                &
                "          Composition  Serial No.         Coupling"
            write(unique_summary_unit,"(A)") "                       of compos."
            write(unique_summary_unit,"(A5,A)") " J = ",trim(level_j_text(block_level_count))
            write(unique_summary_unit,"(A)")                                                &
                "--------------------------------------------------"
            do while (assigned_label_count < block_level_count)
                largest_leading_weight = 0.0
                chosen_level_index = 0
                do candidate_level_index = 1, block_level_count
                    if(unassigned_level_flags(candidate_level_index) == 0) cycle
                    if(component_weights(1,candidate_level_index) > largest_leading_weight) then
                        chosen_level_index = candidate_level_index
                        largest_leading_weight = component_weights(1,candidate_level_index)
                    end if
                end do
                if (chosen_level_index == 0) call fail_input_io(0,lsj_label_unit, &
                    "assign_unique_lsj_labels: no positive remaining component")
                assigned_label_count = assigned_label_count + 1
                unassigned_level_flags(chosen_level_index) = 0
                unused_component_index = 1
                if(assigned_label_count == 1) then
                    unused_component_index = 1
                else
                    assigned_label_index = 1
                    do while (assigned_label_index < assigned_label_count)
                        if(trim(assigned_labels(assigned_label_index))==trim(component_labels(unused_component_index, &
                            chosen_level_index)))then
                            unused_component_index = unused_component_index + 1
                            if(unused_component_index > level_component_counts(chosen_level_index)) then
                                call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: no unused component label")
                            end if
                            assigned_label_index = 1
                        else
                            assigned_label_index = assigned_label_index + 1
                        end if
                    end do
                end if
                level_component_rank_offsets(chosen_level_index) = unused_component_index + level_component_rank_offsets &
                    (chosen_level_index) - 1
                if(level_component_rank_offsets(chosen_level_index) > level_component_counts(chosen_level_index) &
                    .and. level_component_rank_offsets(chosen_level_index) /= 1) then
                    write (error_unit, *)                                                     &
                        "The program is not able perform the identification for", &
                        " level = ",chosen_level_index
                    call fail_input_io(0,lsj_label_unit,"assign_unique_lsj_labels: no unique identification")
                end if
                if(unused_component_index == 1) then
                    assigned_labels(assigned_label_count) = component_labels(unused_component_index,chosen_level_index)
                    assigned_component_rank = level_component_rank_offsets(chosen_level_index)
                    write(unique_summary_unit,"(A,I4,2X,F12.9,I5,3X,A,A,I4)")"Pos",chosen_level_index,     &
                        component_weights(unused_component_index,chosen_level_index),assigned_component_rank, &
                            trim(assigned_labels(assigned_label_count))
                    if(assigned_component_rank > 1) then
                        reordered_amplitudes = 0
                        reordered_weights = 0
                        reordered_labels = ""
                        reordered_component_count = level_component_counts(chosen_level_index)
                        reordered_amplitudes(2:assigned_component_rank)          = &
                            component_amplitudes(reordered_component_count-assigned_component_rank+2:reordered_component_count &
                            ,chosen_level_index)
                        reordered_amplitudes(assigned_component_rank+1:reordered_component_count)       = &
                            component_amplitudes(2:reordered_component_count-assigned_component_rank+1,chosen_level_index)
                        component_amplitudes(2:reordered_component_count,chosen_level_index)        = &
                            reordered_amplitudes(2:reordered_component_count)
                        reordered_weights(2:assigned_component_rank)         = component_weights(reordered_component_count- &
                            assigned_component_rank+2:reordered_component_count,chosen_level_index)
                        reordered_weights(assigned_component_rank+1:reordered_component_count)      = &
                            component_weights(2:reordered_component_count-assigned_component_rank+1,chosen_level_index)
                        component_weights(2:reordered_component_count,chosen_level_index)       = &
                            reordered_weights(2:reordered_component_count)
                        reordered_labels(2:assigned_component_rank)    = component_labels(reordered_component_count- &
                            assigned_component_rank+2:reordered_component_count,chosen_level_index)
                        reordered_labels(assigned_component_rank+1:reordered_component_count) = &
                            component_labels(2:reordered_component_count-assigned_component_rank+1,chosen_level_index)
                        component_labels(2:reordered_component_count,chosen_level_index)  = &
                            reordered_labels(2:reordered_component_count)
                    end if
                end if
                if(unused_component_index > 1) then
                    reordered_amplitudes = 0
                    reordered_weights = 0
                    reordered_labels = ""
                    reordered_component_count = level_component_counts(chosen_level_index)
                    reordered_amplitudes(1:1) = component_amplitudes(unused_component_index:unused_component_index, &
                        chosen_level_index)
                    reordered_amplitudes(reordered_component_count-unused_component_index+2:reordered_component_count)      = &
                        component_amplitudes(1:unused_component_index-1,chosen_level_index)
                    reordered_amplitudes(2:reordered_component_count-unused_component_index+1)       = &
                        component_amplitudes(unused_component_index+1:reordered_component_count,chosen_level_index)
                    component_amplitudes(1:reordered_component_count,chosen_level_index)         = &
                        reordered_amplitudes(1:reordered_component_count)
                    reordered_weights(1:1)             = component_weights(unused_component_index:unused_component_index, &
                        chosen_level_index)
                    reordered_weights(reordered_component_count-unused_component_index+2:reordered_component_count)     = &
                        component_weights(1:unused_component_index-1,chosen_level_index)
                    reordered_weights(2:reordered_component_count-unused_component_index+1)      = &
                        component_weights(unused_component_index+1:reordered_component_count,chosen_level_index)
                    component_weights(1:reordered_component_count,chosen_level_index)        = &
                        reordered_weights(1:reordered_component_count)
                    reordered_labels(1:1)         = component_labels(unused_component_index:unused_component_index, &
                        chosen_level_index)
                    reordered_labels(reordered_component_count-unused_component_index+2:reordered_component_count) = &
                        component_labels(1:unused_component_index-1,chosen_level_index)
                    reordered_labels(2:reordered_component_count-unused_component_index+1)  = &
                        component_labels(unused_component_index+1:reordered_component_count,chosen_level_index)
                    component_labels(1:reordered_component_count,chosen_level_index)    = &
                        reordered_labels(1:reordered_component_count)
                    unassigned_level_flags(chosen_level_index) = 1
                    assigned_label_count = assigned_label_count - 1
                end if
            end do
            write(unique_summary_unit,"(A)")                                                &
                "--------------------------------------------------"
            write(unique_summary_unit,"(A)")""
            call profile_emit("unique_assign_summary",phase_start,items=block_level_count)
            phase_start=profile_time()
            do level_index = 1, block_level_count
                write(unique_label_unit,"(A3,A5,5X,A1,8X,F16.9,5X,F7.3,A)")                 &
                    level_number_text(level_index),level_j_text(level_index),level_parity_text(level_index), &
                        level_energies(level_index),level_weight_percentages(level_index),"%"
                do component_index = 1, level_component_counts(level_index)
                    write(unique_label_unit,"(A7,F12.8,3X,F11.8,3X,A)")                       &
                        record_prefix,component_amplitudes(component_index,level_index),component_weights(component_index, &
                            level_index),trim(component_labels(component_index,level_index))
                end do
            end do
            if(last_block_flag < 1) write(unique_label_unit,"(A)") " "
            call profile_emit("unique_write",phase_start,items=block_level_count)
        end do
        deallocate(component_labels,component_weights,component_amplitudes,level_number_text,level_j_text,level_parity_text, &
            reordered_labels,assigned_labels, &
            level_energies,level_weight_percentages,reordered_weights,reordered_amplitudes,level_component_counts, &
                unassigned_level_flags,level_component_rank_offsets)
    end subroutine assign_unique_lsj_labels
end module jj2lsj_conversion
