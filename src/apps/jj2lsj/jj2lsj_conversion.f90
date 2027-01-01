! Transform jj-coupled CSF expansions into LSJ expansions and write spectroscopic labels.
module jj2lsj_conversion
    use input_error_handling, only: open_required_file, close_output
    use terminal_output, only: write_line
    use jj2lsj_report, only: conversion_run
    use jj2lsj_basis_blocks, only: mixing_block, max_symmetry_blocks
    use read_mixing_blocks_interface, only: mixing_blocks, release_mixing_blocks
    use jj2lsj_nine_j, only: nine_j_table, prepare_nine_j, worker_table, evaluate_nine_j
    use jj2lsj_configurations, only: row_candidates, prepare_candidates
    use csf_progress, only: csf_progress_reporter
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use jj2lsj_postprocessing, only: ls_ranking, post_worker_count, rank_ls_components
    implicit none (type, external)

    ! Module interface
    private :: mixing_block, mixing_blocks, release_mixing_blocks
    private :: nine_j_table, prepare_nine_j, worker_table, evaluate_nine_j
    private :: row_candidates, prepare_candidates, finite_columns, needs_full_row
    private :: open_required_file, close_output
    private :: real64, write_line, conversion_run, csf_progress_reporter
    character(1), parameter, private :: orbital_letters(0:20) = [ &
        "s","p","d","f","g","h","i","k","l","m","n", &
            "o","q","r","t","u","v","w","x","y","z" ]
    ! R o u t i n e s
    public  :: transform_asf_to_ls, collect_retained_csfs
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
    public  :: allocate_ls_vectors, release_ls_expansion
    public  :: format_ls_csf
    ! A spectroscopic notation of shell in LS coupling is return.
    public  :: format_ls_csf_label
    ! A spectroscopic notation of shell in LS coupling is return.
    private :: intermediate_two_j
    public  :: enumerate_ls_subshell_terms
    ! This procedure return all allowed subshell terms
    ! (l, w, Q, L, S) for given l^N which must be 0, 1, 2 or 3.
    public  :: read_ls_conversion_options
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

    ! Derived types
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
        type(row_candidates) :: candidates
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
        integer :: asf_count = 0  ! Selected roots. The ASF slots retain global file numbering.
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
    type(asf_basis_ls), public, target :: asf_set_ls
    integer, private :: limit_omitted_weight, d_shell_label_convention
    real(real64) :: coefficient_threshold, max_omitted_percent

    ! Module constants
    character(len=1), private, parameter :: term_letters(0:20) =&
        [ "S","P","D","F","G","H","I","K","L","M","N","O","Q",   &
        "R","T","U","V","W","X","Y","Z" ]
    public :: max_symmetry_blocks
    integer, parameter :: max_selected_levels = 100000
    ! Module state
    integer, private :: ls_csf_output_unit = -1
    integer, private :: lsj_label_unit = -1
    integer, private :: ls_expansion_unit = -1
    integer, private :: unique_summary_unit = -1
    integer, private :: unique_label_unit = -1

    integer, private, parameter :: jj_rank_limit=999, jj_rank_slots=jj_rank_limit+1, display_limit=5
    ! First-shell terms are numbered in first-use order within one transformation.
    type, private :: first_shell_table
        ! Components
        integer, allocatable :: slot(:), representative(:)
        real(real64), allocatable :: factor(:,:)
    end type

    type, private :: conversion_job
        type(conversion_run) :: run
        integer :: block, slot, level, first, leading, count, reported
        integer :: write_list, write_expansion, write_unique, wrote_first=0, j_length
        integer :: counts(max_symmetry_blocks)
        integer, allocatable :: levels(:,:), retained(:), order(:)
        real(real64), allocatable :: components(:), weights(:)
        real(real64) :: threshold, jj_sum, ls_sum
        type(ls_ranking), allocatable :: rankings(:)
        character(4) :: j_text
        character(164) :: leading_label
    end type

    interface
        module subroutine run_ls_coupling_conversion()
            implicit none (type, external)
        end subroutine
    end interface
    private :: plan_first_shell, first_shell_factor, finish_overlap
    private :: initialize_conversion, screen_block, require_ls_rows, prepare_levels, rank_jj, report_level
    private :: report_jj, gather_ls, select_labels, report_ls, start_labels
    private :: write_component, write_expansion, release_block, close_conversion, transform_block

contains
    ! Preserve the global jj indices within each mixing vector, in summation order.
    subroutine collect_retained_csfs(first_csf_index, block_mask, retained_csfs)
        ! Module dependencies
        use iso_fortran_env, only: int64

        ! Arguments
        integer, intent(in) :: first_csf_index, block_mask(:)
        integer, allocatable, intent(out) :: retained_csfs(:)

        ! Local declarations
        integer(int64) :: block_start, position, retained_count

        block_start = int(first_csf_index, int64) - 1_int64
        if (block_start < 0 .or. block_start + size(block_mask, kind=int64) > huge(first_csf_index)) &
            error stop "JJ2LSJ block exceeds the global CSF index range"
        allocate(retained_csfs(count(block_mask == 1, kind=int64)))
        retained_count = 0
        do position = 1, size(block_mask, kind=int64)
            if (block_mask(position) /= 1) cycle
            retained_count = retained_count + 1
            retained_csfs(retained_count) = int(block_start + position)
        end do
    end subroutine collect_retained_csfs

    ! Omitting a zero product must never hide Inf*0 or NaN*0.
    logical function finite_columns(part, retained, levels) result(finite)
        ! Module dependencies
        use iso_fortran_env, only: int64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        ! Arguments
        type(mixing_block), intent(in) :: part
        integer, intent(in) :: retained(:), levels(:)

        ! Local declarations
        integer :: level
        integer(int64) :: position

        finite = .false.
        if (.not. ieee_is_finite(coefficient_threshold)) return
        if (coefficient_threshold < 0.0_real64) return
        do level = 1, size(levels)
            do position = 1, size(retained, kind=int64)
                if (.not. ieee_is_finite(part%values(retained(position),levels(level)))) return
            end do
        end do
        finite = .true.
    end function

    ! A skipped +0 could turn a negative zero into +0. Replay before committing
    ! that row, including exceptional results, with the original sequence of terms.
    recursive logical function needs_full_row(amplitudes)
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_class, ieee_negative_zero, ieee_is_finite, operator(==)

        ! Arguments
        real(real64), intent(in) :: amplitudes(:)

        needs_full_row = any(ieee_class(amplitudes) == ieee_negative_zero) .or. .not. all(ieee_is_finite(amplitudes))
    end function

    ! Rows share a factor only for the same first peel shell and LS term.
    ! The retained position fixes the jj column, including both partners and 2J.
    subroutine plan_first_shell(table, retained, parity_index, start_row, batch_rows, levels, byte_limit, remaining)
        ! Module dependencies
        use iso_fortran_env, only: int64
        use memory_settings, only: growth_room
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code

        ! Arguments
        type(first_shell_table), intent(out) :: table
        integer, intent(in) :: retained(:), parity_index, start_row, batch_rows, levels
        integer(int64), optional, intent(in) :: byte_limit
        integer(int64), intent(out) :: remaining

        ! Local declarations
        integer(int64), parameter :: int_bytes = storage_size(0)/8, real_bytes = storage_size(0.0_real64)/8
        ! Avoid a memory sample and a directory for small direct transforms.
        integer(int64), parameter :: min_pairs = 65536_int64
        integer(int64) :: rows, columns, available, reserved, per_term
        integer :: shell, l, i, j, n, eligible, status, two_j
        character :: parity
        integer, allocatable :: slot(:), representative(:)

        remaining = 0
        associate (basis => asf_set_ls%csf_set_ls)
            rows = basis%ls_csf_count
            columns = size(retained,kind=int64)
            shell = basis%closed_shell_count+1
            if (shell >= basis%shell_count .or. columns == 0) return
            if ((rows-start_row+1)*columns < min_pairs) return
            l = basis%shell(shell)%l
            if (l < 1) return
            two_j = csf_total_j_code(retained(1))-1
            if (abs(csf_parity_code(parity_index)) /= 1) return
            parity = merge("+","-",csf_parity_code(parity_index)==1)
            do i = 2,size(retained)
                if (csf_total_j_code(retained(i))-1 /= two_j) return
            end do

            ! Only first-shell occupations above one can enter the table. The
            ! structural-zero selector always leaves these rows on the full list.
            eligible = 0
            do i = start_row,basis%ls_csf_count
                if (reusable(basis%csf(i))) eligible = eligible+1
            end do
            if (eligible*columns < min_pairs) return

            ! Reserve the batch, ranking buffers and both maps before allocating factors.
            ! Ranking of the LS vectors starts after this local table goes out of scope.
            reserved = real_bytes*(int(batch_rows,int64)+1)*levels + int_bytes*levels + &
                (storage_size(.true.)/8)*batch_rows + (int_bytes+real_bytes)*max(int(jj_rank_slots,int64),rows+1) + &
                real_bytes*max(int(display_limit,int64),rows) + int_bytes*(rows+eligible)
            per_term = real_bytes*columns
            available = growth_room()
            if (present(byte_limit)) available = min(available,byte_limit)
            if (available < reserved+per_term) return
            allocate(slot(rows),representative(eligible),stat=status)
            if (status /= 0) return
            slot = 0
            n = 0
            do i = start_row,basis%ls_csf_count
                associate (row => basis%csf(i))
                    if (.not. reusable(row)) cycle
                    ! Consecutive LS rows usually differ only beyond this shell.
                    do j = n,1,-1
                        associate (other => basis%csf(representative(j)))
                            if (row%occupation(shell) /= other%occupation(shell)) cycle
                            if (row%w(shell) /= other%w(shell)) cycle
                            if (row%seniority(shell) /= other%seniority(shell)) cycle
                            if (row%shell_two_l(shell) /= other%shell_two_l(shell)) cycle
                            if (row%shell_two_s(shell) == other%shell_two_s(shell)) exit
                        end associate
                    end do
                    if (j == 0) then
                        n = n+1
                        representative(n) = i
                        j = n
                    end if
                    slot(i) = j
                end associate
            end do
        end associate
        ! Require at least two eligible rows per distinct term on average.
        if (n == 0 .or. eligible/2 < n) return
        if (n > (available-reserved)/per_term) return
        allocate(table%factor(columns,n),stat=status)
        if (status /= 0) return
        call move_alloc(slot,table%slot)
        call move_alloc(representative,table%representative)
        remaining = available-reserved-per_term*n
    contains
        ! Exclude cheap factors before reading any term fields of an empty shell.
        logical function reusable(row)
            ! Arguments
            type(cs_function_ls), intent(in) :: row

            ! Local declarations
            integer :: occupation

            occupation = row%occupation(shell)
            reusable = min(occupation,4*l+2-occupation) >= 2 .and. row%two_j == two_j .and. row%parity == parity
        end function reusable
    end subroutine plan_first_shell

    ! Serial runs compute one row on demand. Only parallel runs may compute ahead.
    subroutine transform_asf_to_ls(parity_reference_index,retained_csfs,selected_level_count,symmetry_block_index, &
        selected_global_levels,max_threads,first_shell_byte_limit,prepared_terms,nine_j_byte_limit)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, int64
        use selected_level_indices, only: active_level_indices
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: parity_reference_index, selected_level_count, symmetry_block_index, max_threads
        integer, intent(in) :: retained_csfs(:), selected_global_levels(max_symmetry_blocks,max_selected_levels)

        ! Optional bounds and diagnostics for the block-local tables.
        integer(int64), optional, intent(in) :: first_shell_byte_limit
        integer, optional, intent(out) :: prepared_terms
        integer(int64), optional, intent(in) :: nine_j_byte_limit

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: ls_rows_per_batch, first_ls_row, last_ls_row, batch_row_index, ls_csf_index, selection_index, &
            level_index
        integer, allocatable :: batch_level_indices(:)
        real(real64), allocatable :: batch_amplitudes(:,:), cumulative_weights(:)
        logical, allocatable :: batch_row_active(:)
        logical :: parallel_rows, weight_target_reached
        type(first_shell_table) :: first_shell
        type(nine_j_table), allocatable, target :: tables(:)
        integer :: start_row, ready, needed, term
        integer(int64) :: position, remaining

        if (present(prepared_terms)) prepared_terms = 0

        if (symmetry_block_index < 1 .or. symmetry_block_index > max_symmetry_blocks) &
            error stop "JJ2LSJ invalid transform block"
        if (selected_level_count < 0 .or. selected_level_count > max_selected_levels) &
            error stop "JJ2LSJ invalid selected level count"
        associate (part => mixing_blocks(symmetry_block_index), &
            levels => selected_global_levels(symmetry_block_index,1:selected_level_count))
            if (.not.associated(part%values)) error stop "JJ2LSJ unloaded mixing block"
            if (any(levels < part%first_level .or. levels > part%last_level)) &
                error stop "JJ2LSJ level outside mixing block"
            if (any(retained_csfs < part%first_csf .or. retained_csfs > part%last_csf)) &
                error stop "JJ2LSJ CSF outside mixing block"
            if (asf_set_ls%csf_set_ls%candidates%enabled()) then
                if (.not. finite_columns(part,retained_csfs,levels)) call asf_set_ls%csf_set_ls%candidates%clear()
            end if
        end associate
        if (selected_level_count == 0) return
        if (asf_set_ls%csf_set_ls%ls_csf_count <= 0) then
            call report_ls_rows(symmetry_block_index, 0)
            return
        end if

        parallel_rows = max_threads > 1
        ls_rows_per_batch = 1
        if (parallel_rows) then
            ! Each full row stays contiguous. Bound the amplitude buffer to 8 MiB.
            ls_rows_per_batch = min(256, 4*min(max_threads,64))
            ls_rows_per_batch = min(ls_rows_per_batch, max(1,1048576/selected_level_count))
            ls_rows_per_batch = min(ls_rows_per_batch, asf_set_ls%csf_set_ls%ls_csf_count)
            write (output_unit, "(2x,a,t21,a,i0)") "LS rows per batch", "= ", ls_rows_per_batch
        end if
        allocate(batch_amplitudes(selected_level_count,ls_rows_per_batch), batch_row_active(ls_rows_per_batch))
        allocate(cumulative_weights(selected_level_count), batch_level_indices(selected_level_count))
        batch_level_indices = selected_global_levels(symmetry_block_index,1:selected_level_count)
        cumulative_weights = 0.0_real64
        weight_target_reached = .false.

        ! An early stop in the first batch needs no table or memory sample.
        start_row = 1
        if (limit_omitted_weight == 1) start_row = 1+ls_rows_per_batch
        ready = 0
        do first_ls_row = 1, asf_set_ls%csf_set_ls%ls_csf_count, ls_rows_per_batch
            last_ls_row = min(first_ls_row+ls_rows_per_batch-1,asf_set_ls%csf_set_ls%ls_csf_count)
            if (first_ls_row == start_row) then
                call plan_first_shell(first_shell,retained_csfs,parity_reference_index,start_row, &
                    ls_rows_per_batch,selected_level_count,first_shell_byte_limit,remaining)
                ! Reuse only in large blocks with repeated terms. Share the first-shell
                ! allowance after accounting for its directory, payload and live buffers.
                if (present(nine_j_byte_limit)) remaining = min(remaining,nine_j_byte_limit)
                if (remaining > 0) call prepare_nine_j(tables,max_threads,remaining)
            end if
            ! First-use order makes the new slots a contiguous suffix. Never fill
            ! terms beyond the current batch, even for a full expansion.
            needed = ready
            if (allocated(first_shell%slot)) needed = max(ready,maxval(first_shell%slot(first_ls_row:last_ls_row)))
            if (needed > ready) then
!$omp parallel do default(none) if(parallel_rows) collapse(2) schedule(static) &
!$omp shared(first_shell,retained_csfs,ready,needed) private(term,position)
                do term = ready+1,needed
                    do position = 1,size(retained_csfs,kind=int64)
                        first_shell%factor(position,term) = first_shell_factor(retained_csfs(position), &
                            first_shell%representative(term))
                    end do
                end do
!$omp end parallel do
                ready = needed
            end if
            if (parallel_rows) then
!$omp parallel do default(none) schedule(dynamic,1) &
!$omp shared(first_ls_row,last_ls_row,parity_reference_index,retained_csfs,batch_level_indices,first_shell,tables, &
!$omp& batch_amplitudes,batch_row_active,mixing_blocks,symmetry_block_index) private(batch_row_index,ls_csf_index)
                do ls_csf_index = first_ls_row, last_ls_row
                    batch_row_index = ls_csf_index-first_ls_row+1
                    call transform_ls_row(mixing_blocks(symmetry_block_index),ls_csf_index,parity_reference_index, &
                        retained_csfs,batch_level_indices,batch_amplitudes(:,batch_row_index),batch_row_active(batch_row_index), &
                        first_shell,tables)
                end do
!$omp end parallel do
            end if

            ! One ordered commit path for both backends. Never commit speculative rows
            ! after the first row at which every selected level exceeds the target.
            do ls_csf_index = first_ls_row, last_ls_row
                call progress%report("LS rows", symmetry_block_index, ls_csf_index, asf_set_ls%csf_set_ls%ls_csf_count)
                batch_row_index = ls_csf_index-first_ls_row+1
                if (.not. parallel_rows) then
                    call transform_ls_row(mixing_blocks(symmetry_block_index),ls_csf_index,parity_reference_index, &
                        retained_csfs,batch_level_indices,batch_amplitudes(:,1),batch_row_active(1),first_shell,tables)
                end if
                if (.not. batch_row_active(batch_row_index)) cycle
                do selection_index = 1,selected_level_count
                    level_index = batch_level_indices(selection_index)
                    cumulative_weights(selection_index) = batch_amplitudes(selection_index,batch_row_index)* &
                        batch_amplitudes(selection_index,batch_row_index)+cumulative_weights(selection_index)
                    asf_set_ls%asf(level_index)%eigenvector(ls_csf_index) = batch_amplitudes(selection_index,batch_row_index)
                    asf_set_ls%asf(level_index)%level_number = active_level_indices(level_index)
                end do
                if (limit_omitted_weight == 1) then
                    weight_target_reached = .not. any(cumulative_weights*100.0_real64+abs(max_omitted_percent) <= 100.0_real64)
                    if (weight_target_reached) exit
                end if
            end do
            if (weight_target_reached) exit
        end do
        if (present(prepared_terms)) prepared_terms = ready
        call report_ls_rows(symmetry_block_index, ls_csf_index)
        deallocate(batch_amplitudes,batch_row_active,cumulative_weights,batch_level_indices)
    end subroutine transform_asf_to_ls

    recursive subroutine transform_ls_row(part,ls_csf_index,parity_reference_index,retained_csfs,batch_level_indices, &
        ls_amplitudes,row_matches_parity,first_shell,tables)
        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use, intrinsic :: iso_fortran_env, only: int64
        implicit none (type, external)

        ! Arguments
        type(mixing_block), intent(in) :: part
        integer, intent(in) :: ls_csf_index, parity_reference_index
        integer, intent(in) :: batch_level_indices(:)
        integer, target, intent(in) :: retained_csfs(:)
        integer, pointer :: columns(:)
        real(real64), intent(out) :: ls_amplitudes(:)
        logical, intent(out) :: row_matches_parity
        type(first_shell_table), intent(in), optional :: first_shell
        type(nine_j_table), target, optional, intent(inout) :: tables(:)

        ! Local declarations
        type(nine_j_table), pointer :: cache
        integer :: jj_csf_index, selection_index, reference_parity_sign, term
        integer(int64) :: retained_position
        real(real64) :: transformation_coefficient

        ls_amplitudes = 0.0_real64
        reference_parity_sign = csf_parity_code(parity_reference_index)
        row_matches_parity = (asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity == "+" .and. reference_parity_sign == 1) .or. &
            (asf_set_ls%csf_set_ls%csf(ls_csf_index)%parity == "-" .and. reference_parity_sign == -1)
        if (.not. row_matches_parity) return
        call asf_set_ls%csf_set_ls%candidates%select_columns(ls_csf_index, retained_csfs, columns)
        nullify(cache)
        if (present(tables)) cache => worker_table(tables)
        term = 0
        if (present(first_shell)) then
            if (allocated(first_shell%slot) .and. associated(columns,retained_csfs)) term = first_shell%slot(ls_csf_index)
        end if
        do
            ls_amplitudes = 0.0_real64
            do retained_position = 1, size(columns, kind=int64)
                jj_csf_index = columns(retained_position)
                if (asf_set_ls%csf_set_ls%csf(ls_csf_index)%two_j /= csf_total_j_code(jj_csf_index)-1) cycle
                if (term > 0) then
                    transformation_coefficient = finish_overlap(jj_csf_index,ls_csf_index, &
                        first_shell%factor(retained_position,term),cache)
                else
                    transformation_coefficient = ls_jj_csf_overlap(jj_csf_index,ls_csf_index,cache)
                end if
                do selection_index = 1,size(batch_level_indices)
                    ls_amplitudes(selection_index) = ls_amplitudes(selection_index) + &
                        part%values(jj_csf_index,batch_level_indices(selection_index))*transformation_coefficient
                end do
            end do
            if (size(columns) == size(retained_csfs)) exit
            if (.not. needs_full_row(ls_amplitudes)) exit
            columns => retained_csfs
        end do
    end subroutine transform_ls_row

    ! Only rows committed in scalar order count. Discarded speculative rows are not reported.
    subroutine report_ls_rows(block, last_row)
        ! Module dependencies
        use iso_fortran_env, only: output_unit

        ! Arguments
        integer, intent(in) :: block, last_row

        ! Local declarations
        integer :: count

        count = asf_set_ls%csf_set_ls%ls_csf_count
        write(output_unit, "(a,i0,a,i0,a,i0)") "  LS rows processed in block ", block, ": ", min(last_row,count), "/", count
    end subroutine

    !     Returns the value of the LS-jj transformation matrix for a given *
    !     set of quantum numbers form an array LS_jj_*_*.
    !
    !     Note that all (generalized) angular momentum quantum numbers
    !     except for l_shell are supplied as twice the physical value.
    !
    recursive function ls_jj_recoupling_coefficient(l_shell, subshell_occupation, ls_term_index, two_ls_quasispin, &
        & two_ls_term_l, two_ls_term_s, two_ls_term_j, lower_partner_orbital_two_j, lower_j_partner_occupation, &
        & lower_j_partner_two_quasispin, lower_j_partner_two_term_j, upper_partner_orbital_two_j, &
        & upper_j_partner_two_quasispin, upper_j_partner_two_term_j,cache) result(coefficient_value)
        ! Module dependencies
        use numeric_constants,          only: zero, one
        implicit none (type, external)

        ! Arguments
        type(nine_j_table), optional, intent(inout) :: cache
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
                effective_occupation = subshell_occupation
                lower_effective_occupation = lower_j_partner_occupation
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
                            & lower_partner_orbital_two_j,lower_partner_orbital_two_j,cache)
                    else if (lower_effective_occupation == 1 .and. upper_effective_occupation == 1) then
                        coefficient_value = single_partner_ls_jj_coefficient(l_shell,two_ls_term_l,two_ls_term_s,two_ls_term_j, &
                            & lower_partner_orbital_two_j,upper_partner_orbital_two_j,cache)
                    else if (lower_effective_occupation == 0 .and. upper_effective_occupation == 2) then
                        coefficient_value = single_partner_ls_jj_coefficient(l_shell,two_ls_term_l,two_ls_term_s,two_ls_term_j, &
                            & upper_partner_orbital_two_j,upper_partner_orbital_two_j,cache)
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
        second_orbital_two_j,cache)   result(coefficient_value)
        ! Module dependencies
        use numeric_constants,          only: zero, one
        use wigner_9j, only: wigner_9j_value
        implicit none (type, external)

        ! Arguments
        type(nine_j_table), optional, intent(inout) :: cache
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
                call evaluate_nine_j([2*l_shell,2*l_shell,two_term_l,1,1,two_term_s,first_orbital_two_j,second_orbital_two_j, &
                    two_term_j], &
                    triangles_allowed,wigner_9j_coefficient,cache)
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
        use jj2lsj_f_index, only: find_f_record
        use ls_jj_subshell_terms, only: ls_jj_me, ls_jj_number_d10, ls_jj_number_d3, ls_jj_number_d4, ls_jj_number_d5, &
            ls_jj_number_d6, ls_jj_number_d7, ls_jj_number_d8, ls_jj_number_d9, ls_jj_number_f3, ls_jj_number_f4, &
            ls_jj_number_p3, ls_jj_number_p4, ls_jj_number_p5, ls_jj_number_p6
        use ls_jj_coefficients_low_j, only: ls_jj_d_10, ls_jj_d_3, ls_jj_d_4, ls_jj_d_5, ls_jj_d_6, ls_jj_d_7, ls_jj_d_8, &
            ls_jj_d_9, ls_jj_f_3, ls_jj_f_4, ls_jj_p_3, ls_jj_p_4, ls_jj_p_5, ls_jj_p_6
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
        type(ls_jj_me) :: entry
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
            case(5:7)
                call find_f_record(subshell_occupation, &
                    [ls_term_index,two_ls_quasispin,two_ls_term_l,two_ls_term_s,two_ls_term_j], &
                    [lower_j_partner_occupation,lower_j_partner_two_quasispin,lower_j_partner_two_term_j, &
                    upper_j_partner_two_quasispin,upper_j_partner_two_term_j],table_entry_index,entry)
                if (table_entry_index == 0) return
                ! Keep each table's original binary64 evaluation order.
                if (subshell_occupation == 7) then
                    coefficient_value = one * entry%coefficient_prefactor * sqrt(one*entry%ratio_numerator) / &
                        sqrt(one*entry%ratio_denominator)
                else
                    coefficient_value = entry%coefficient_prefactor * sqrt(one*entry%ratio_numerator/entry%ratio_denominator)
                end if
            case default
                stop "lookup_ls_jj_subshell_coefficient: program stop C."
            end select
        else
            stop "lookup_ls_jj_subshell_coefficient: program stop D."
        end if
    end function lookup_ls_jj_subshell_coefficient

    ! Keep global metadata slots, but own a full, zero-filled LS vector only for each selected root.
    subroutine allocate_ls_vectors(expansion, level_count, selected_levels)
        ! Arguments
        type(asf_basis_ls), intent(inout) :: expansion
        integer, intent(in) :: level_count, selected_levels(:)

        ! Local declarations
        integer :: i, level, status

        if (associated(expansion%asf)) error stop "JJ2LSJ LS vectors already allocated"
        if (any(selected_levels < 1 .or. selected_levels > level_count)) error stop "JJ2LSJ invalid LS vector index"
        allocate(expansion%asf(level_count), stat=status)
        if (status == 0) then
            do i = 1, size(selected_levels)
                level = selected_levels(i)
                if (associated(expansion%asf(level)%eigenvector)) error stop "JJ2LSJ duplicate LS vector index"
                allocate(expansion%asf(level)%eigenvector(expansion%csf_set_ls%ls_csf_count), stat=status)
                if (status /= 0) exit
                ! Rows after an early stop must retain positive zero.
                expansion%asf(level)%eigenvector = 0.0_real64
            end do
        end if
        if (status /= 0) then
            call release_ls_expansion(expansion)
            error stop "JJ2LSJ cannot allocate selected LS vectors"
        end if
        expansion%asf_count = size(selected_levels)
    end subroutine allocate_ls_vectors

    subroutine release_ls_expansion(expansion)
        ! Arguments
        type(asf_basis_ls), intent(inout) :: expansion

        ! Local declarations
        integer :: i

        ! A skipped block or a failed allocation may leave some or all slots empty.
        if (associated(expansion%asf)) then
            do i = lbound(expansion%asf,1), ubound(expansion%asf,1)
                if (associated(expansion%asf(i)%eigenvector)) deallocate(expansion%asf(i)%eigenvector)
            end do
            deallocate(expansion%asf)
        end if
        expansion%asf_count = 0
        associate (basis => expansion%csf_set_ls)
            call basis%candidates%clear()
            if (associated(basis%shell)) deallocate(basis%shell)
            if (associated(basis%parent)) deallocate(basis%parent)
            if (associated(basis%csf)) then
                do i = lbound(basis%csf,1), ubound(basis%csf,1)
                    associate (row => basis%csf(i))
                        if (associated(row%occupation)) deallocate(row%occupation)
                        if (associated(row%seniority)) deallocate(row%seniority)
                        if (associated(row%w)) deallocate(row%w)
                        if (associated(row%shell_two_l)) deallocate(row%shell_two_l)
                        if (associated(row%shell_two_s)) deallocate(row%shell_two_s)
                        if (associated(row%intermediate_two_l)) deallocate(row%intermediate_two_l)
                        if (associated(row%intermediate_two_s)) deallocate(row%intermediate_two_s)
                    end associate
                end do
                deallocate(basis%csf)
            end if
            basis%ls_csf_count = 0
        end associate
    end subroutine release_ls_expansion

    !     The spectroscopic notation of a shell in LS coupling is returned.*
    !
    subroutine format_ls_csf(csf_index,shell_index,shell_term_label, intermediate_term_label)
        ! Module dependencies
        use half_integer_format, only: format_half_integer
        implicit none (type, external)

        ! Arguments and local declarations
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
        integer, intent(in)           :: csf_index,shell_index
        character(len=4), intent(out) :: shell_term_label, intermediate_term_label
        integer          :: formatted_length, term_index, shell_two_l, shell_two_s, seniority
        character(len=1) :: spin_multiplicity_text, term_suffix
        character(len=4) :: formatted_number
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text = formatted_number(1:formatted_length)
        if (asf_set_ls%csf_set_ls%shell(shell_index)%l < 2) then
            ! s and p terms have no index suffix.
            term_index = 0
        else if (asf_set_ls%csf_set_ls%shell(shell_index)%l == 2) then
            if (d_shell_label_convention == 0) then
                term_index = asf_set_ls%csf_set_ls%csf(csf_index)%seniority(shell_index)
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
            end if
        else
            term_index = asf_set_ls%csf_set_ls%csf(csf_index)%w(shell_index)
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
                call format_half_integer(2*term_index, formatted_number, formatted_length)
                term_suffix = formatted_number(1:formatted_length)
                shell_term_label = spin_multiplicity_text //                                   &
                    term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%shell_two_l(    &
                    shell_index)/2)//term_suffix
            end if
        end if
        call                                                            &
            format_half_integer(2*(1+asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_s(shell_index)),&
            formatted_number,formatted_length)
        spin_multiplicity_text =  formatted_number(1:formatted_length)
        intermediate_term_label = spin_multiplicity_text //                                        &
            term_letters(asf_set_ls%csf_set_ls%csf(csf_index)%intermediate_two_l(shell_index)/2)
    end subroutine format_ls_csf_label

    ! The compact orbital and global CSF indices address a stored 2J+1 code.
    recursive integer function intermediate_two_j(orbital_index, csf_index) result(two_j)
        ! Module dependencies
        use csf_quantum_queries, only: csf_cumulative_coupling
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index, csf_index

        two_j = csf_cumulative_coupling(orbital_index, csf_index) - 1
    end function intermediate_two_j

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

    ! Resolve the current TOML table against the loaded block and level counts.
    subroutine read_ls_conversion_options(reporting_weight_threshold,selected_global_levels,level_counts_by_block, &
        write_csf_list,write_ls_expansion,write_unique_labels,run)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use jj2lsj_input, only: read_conversion_basis
        use selected_level_indices,          only: active_level_count
        use numeric_constants,          only: angular_tolerance, zero
        use csf_basis_blocks, only: basis_block_count
        use application_config, only: cfg_source, cfg_real, cfg_int, cfg_text, cfg_flag, &
            cfg_item, config_error
        use level_selection_parser, only: parse_positions => parse_level_selection
        use atomic_calculation_state, only: requested_level_indices
        use calculation_state_files, only: state_name_length, lsj_label_path, lsj_output_stem
        use atomic_calculation_state,           only: nuclear_charge, electron_count

        implicit none (type, external)

        ! Arguments and local declarations
        type(conversion_run), intent(out) :: run
        integer, intent(out)      :: write_csf_list,write_ls_expansion,write_unique_labels
        real(real64), intent(out) :: reporting_weight_threshold
        integer, intent(out) :: level_counts_by_block(max_symmetry_blocks)
        integer, intent(out) :: selected_global_levels(max_symmetry_blocks, max_selected_levels)
        integer            :: block_index, block_level_index, mixing_file_kind, io_status
        integer :: requested_level_count, position
        character(:), allocatable :: item_key, selection
        logical, allocatable :: chosen(:)
        logical            :: all_levels
        character(state_name_length+1) :: state_name
        character(:), allocatable :: report_stem, csf_list_path, expansion_path, label_path, unique_label_path, unique_summary_path
        basis_block_count = 0
        state_name = cfg_text("conf")
        ! Load the configuration state functions from the descriptor pair.
        mixing_file_kind = merge(0,1,cfg_source())
        report_stem = lsj_output_stem(state_name, mixing_file_kind == 0)
        label_path = lsj_label_path(state_name, mixing_file_kind == 0)
        csf_list_path = report_stem//".csf-list"
        expansion_path = report_stem//".expansion"
        unique_label_path = report_stem//".unique-labels"
        unique_summary_path = unique_label_path//".summary"
        write_unique_labels = merge(1,0,cfg_flag("unique_labeling",.true.))
        call read_conversion_basis(state_name,mixing_file_kind)
        all_levels = cfg_flag("all_levels",.true.)
        if (.not.all_levels) then
            if (cfg_int("levels_by_block")/=basis_block_count) &
                call config_error("levels_by_block","expected one entry per mixing block")
            level_counts_by_block = 0
            do block_index=1,basis_block_count
                item_key = cfg_item("levels_by_block",block_index)
                selection = cfg_text(item_key)
                if (selection=="") cycle
                associate (part => mixing_blocks(block_index))
                    requested_level_count = 0
                    call parse_positions(requested_level_count,size(part%values,2),selection,io_status)
                    if (io_status/=0.or.requested_level_count<1) call config_error(item_key,"invalid stored ASF position")
                    if (any(requested_level_indices(:requested_level_count)>max_selected_levels-(part%first_level-1))) &
                        call config_error(item_key,"label capacity exceeded")
                    ! Each stored ASF is converted once, in its original block order.
                    allocate(chosen(maxval(requested_level_indices(:requested_level_count))),source=.false.)
                    do position=1,requested_level_count
                        chosen(requested_level_indices(position)) = .true.
                    end do
                    level_counts_by_block(block_index) = count(chosen)
                    selected_global_levels(block_index,:level_counts_by_block(block_index)) = &
                        pack([(part%first_level-1+position,position=1,size(chosen))],chosen)
                    deallocate(chosen)
                end associate
            end do
        end if
        max_omitted_percent = cfg_real("max_omitted_percent",1.0_real64)
        reporting_weight_threshold = cfg_real("reporting_weight_threshold",0.001_real64)
        d_shell_label_convention = cfg_int("d_shell_label_convention",1)
        if (max_omitted_percent>zero) then
            limit_omitted_weight = 1
            coefficient_threshold = cfg_real("coefficient_threshold",0.005_real64)
            write_csf_list = merge(1,0,cfg_flag("write_csf_list"))
            write_ls_expansion = merge(1,0,cfg_flag("write_ls_expansion"))
        else
            limit_omitted_weight = 0
            coefficient_threshold = angular_tolerance**2
            write_csf_list = 1
            write_ls_expansion = 1
        end if
        if (all_levels) then
            if (active_level_count > max_selected_levels) error stop "JJ2LSJ mixing level count exceeds label capacity"
            do block_index = 1, basis_block_count
                associate (part => mixing_blocks(block_index))
                    level_counts_by_block(block_index) = size(part%values,2)
                    do block_level_index = 1, level_counts_by_block(block_index)
                        selected_global_levels(block_index,block_level_index) = part%first_level-1 + block_level_index
                    end do
                end associate
            end do
        end if
        run%labels = label_path
        if (write_csf_list == 1) run%csf_list = csf_list_path
        if (write_ls_expansion == 1) run%expansion = expansion_path
        if (write_unique_labels == 1) then
            run%unique_labels = unique_label_path
            run%unique_summary = unique_summary_path
        end if
        call run%begin_conversion()
        if(write_csf_list == 1) then
            call open_required_file(ls_csf_output_unit, csf_list_path, &
                action="write", status="unknown", position="rewind")
        end if
        ! Open the source-specific LSJ label report.
        call open_required_file(lsj_label_unit, label_path, &
            action="readwrite", status="unknown", position="rewind")
        if (write_unique_labels == 1) then
            call open_required_file(unique_label_unit, unique_label_path, &
                action="write", status="unknown", position="rewind")
            call open_required_file(unique_summary_unit, unique_summary_path, &
                action="write", status="unknown", position="rewind")
        end if
        write(lsj_label_unit,"(A53)") " Pos   J   Parity      Energy Total      Comp. of ASF"
        if(write_ls_expansion == 1) then
            call open_required_file(ls_expansion_unit, expansion_path, &
                action="write", status="unknown", position="rewind")
            write (ls_expansion_unit,"(2X,A6,A,F5.1,A,I3,A,I7)" )    &
                trim(state_name),"  Z = ",nuclear_charge ,"  NEL = ",electron_count,"   NCFG ="
        end if
    end subroutine read_ls_conversion_options

    subroutine initialize_conversion(job)
        type(conversion_job), intent(out) :: job

        allocate(job%levels(max_symmetry_blocks, max_selected_levels))
        call read_ls_conversion_options(job%threshold,job%levels,job%counts, &
            job%write_list,job%write_expansion,job%write_unique,job%run)
    end subroutine initialize_conversion

    subroutine screen_block(job)
        use numeric_constants, only: zero
        use run_report, only: stage_lsj
        type(conversion_job), intent(inout) :: job
        integer :: last_csf_index, jj_csf_index, selection_index, level_index
        integer, allocatable :: retained_csf_mask(:)
        real(real64) :: sum_absolute_coefficients
        character(128) :: screening_error

        job%first = mixing_blocks(job%block)%first_csf
        last_csf_index = mixing_blocks(job%block)%last_csf
        allocate(retained_csf_mask(job%first:last_csf_index))
        retained_csf_mask = 0
        do  jj_csf_index = job%first, last_csf_index
            sum_absolute_coefficients = zero
            do  selection_index = 1, job%counts(job%block)
                level_index = job%levels(job%block,selection_index)
                sum_absolute_coefficients = sum_absolute_coefficients + &
                    abs(mixing_blocks(job%block)%values(jj_csf_index,level_index))
            end do
            if(abs(sum_absolute_coefficients) >= abs(coefficient_threshold)) retained_csf_mask(jj_csf_index) = 1
        end do
        call collect_retained_csfs(job%first, retained_csf_mask, job%retained)
        deallocate(retained_csf_mask)
        if (size(job%retained) == 0) then
            write(screening_error, "(a,i0)") "No jj-CSFs retained in block ", job%block
            call job%run%report%error(stage_lsj, screening_error)
            error stop 1
        end if
    end subroutine screen_block

    ! A selected block must have a basis before any of its rows or labels are written.
    subroutine require_ls_rows(job)
        use run_report, only: stage_lsj

        ! Arguments and local declarations
        type(conversion_job), intent(inout) :: job
        character(128) :: message

        if (asf_set_ls%csf_set_ls%ls_csf_count > 0) return
        write(message, "(a,i0)") "No LS-CSFs generated in block ", job%block
        call job%run%report%error(stage_lsj, message)
        error stop 1
    end subroutine require_ls_rows

    subroutine prepare_levels(job)
        use iso_fortran_env, only: int64
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues
        use selected_level_indices, only: active_level_count
        type(conversion_job), intent(inout) :: job
        integer :: selection_index, level_index
        integer(int64) :: shared_capacity

        call allocate_ls_vectors(asf_set_ls, active_level_count, &
            job%levels(job%block,1:job%counts(job%block)))
        do selection_index = 1, job%counts(job%block)
            level_index = job%levels(job%block,selection_index)
            asf_set_ls%asf(level_index)%level_number = level_index
            asf_set_ls%asf(level_index)%energy = hamiltonian_energy_shift+shifted_eigenvalues(level_index)
        end do
        job%count = asf_set_ls%csf_set_ls%ls_csf_count
        ! A slot holds a rank. Insertion shifts the last jj entry one slot past the limit.
        shared_capacity = max(int(jj_rank_slots,int64), int(job%count,int64)+1)
        allocate(job%components(shared_capacity), job%order(shared_capacity))
        allocate(job%weights(max(display_limit,job%count)))
    end subroutine prepare_levels

    subroutine rank_jj(job)
        use iso_fortran_env, only: int64
        use numeric_constants, only: zero
        use run_report, only: stage_lsj
        type(conversion_job), intent(inout) :: job
        integer(int64) :: retained_position
        integer :: jj_csf_index, component_rank
        real(real64) :: jj_component_weight
        character(128) :: screening_error

        job%components(:jj_rank_slots) = zero
        job%order(:jj_rank_slots) = 0
        job%jj_sum = zero
        do retained_position = 1, size(job%retained, kind=int64)
            jj_csf_index = job%retained(retained_position)
            associate (coefficient => mixing_blocks(job%block)%values(jj_csf_index,job%level))
                jj_component_weight = coefficient*coefficient
            end associate
            job%jj_sum = job%jj_sum + jj_component_weight
            do component_rank = 1,jj_rank_limit
                if (jj_component_weight > job%components(component_rank)) then
                    job%components(component_rank+1:jj_rank_slots) = &
                        job%components(component_rank:jj_rank_limit)
                    job%components(component_rank)       = jj_component_weight
                    job%order(component_rank+1:jj_rank_slots) = job%order(component_rank:jj_rank_limit)
                    job%order(component_rank)            = jj_csf_index - job%first + 1
                    exit
                end if
            end do
        end do
        if (job%order(1) == 0) then
            write(screening_error, "(a,i0,a,i0)") "No leading jj-CSF in block ", job%block, &
                " for level ", job%level
            call job%run%report%error(stage_lsj, screening_error)
            error stop 1
        end if
        job%leading = (job%first - 1) + job%order(1)
    end subroutine rank_jj

    subroutine report_level(job)
        use iso_fortran_env, only: output_unit
        type(conversion_job), intent(in) :: job

        if(job%slot == 1) then
            write (output_unit, *)  " "
            write (output_unit, "(a)") repeat(" . ", 26)
            write (output_unit, "(a,i0)") " Block                       = ", job%block, &
                " Eigenvectors                = ", job%counts(job%block), &
                " CSFs (jj-coupling)          = ", size(mixing_blocks(job%block)%values,1), &
                " CSFs (LS-coupling)          = ", asf_set_ls%csf_set_ls%ls_csf_count
        else
            write (output_unit, *)  " "
            write(output_unit,"(A)") " .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  ."
            write(output_unit,"(A)") " The new level is under investigation."
        end if
    end subroutine report_level

    subroutine transform_block(job)
        use iso_fortran_env, only: output_unit
        type(conversion_job), intent(inout) :: job

        write(output_unit,*)                                              &
            "The program generates a list of transformation matrix"
        call transform_asf_to_ls(job%leading, job%retained, job%counts(job%block), &
            job%block, job%levels, job%run%row_threads)
        allocate(job%rankings(job%counts(job%block)))
    end subroutine transform_block

    subroutine report_jj(job)
        use iso_fortran_env, only: output_unit
        use selected_level_indices, only: active_level_indices
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use half_integer_format, only: format_half_integer
        type(conversion_job), intent(inout) :: job
        integer :: component_rank, displayed_jj_count

        write (output_unit, *)  "Weights of major contributors to ASF in jj-coupling:"
        write (output_unit, *)  " "
        write (output_unit, *)  " Level  J Parity      CSF contributions"
        write (output_unit, *)  " "
        if (job%level > 1   .and.   abs(job%jj_sum) > 1.0001_real64) then
            write (output_unit, "(a,t18,a,i0,/,a,t18,a,g0)") "  level_index", "= ", job%level, &
                "  jj_weight_sum", "= ", job%jj_sum
            stop "run_ls_coupling_conversion(): program stop A."
        end if
        displayed_jj_count = display_limit
        do component_rank = 1,display_limit
            if(abs(job%components(component_rank)) < 0.00001_real64) then
                displayed_jj_count = component_rank - 1
                exit
            end if
        end do
        if(csf_parity_code(job%leading) == -1) then
            asf_set_ls%asf(job%level)%parity = "-"
        else if(csf_parity_code(job%leading) == 1) then
            asf_set_ls%asf(job%level)%parity = "+"
        else
            stop "run_ls_coupling_conversion: program stop D."
        end if
        asf_set_ls%asf(job%level)%two_j = csf_total_j_code(job%leading) - 1
        call format_half_integer(asf_set_ls%asf(job%level)%two_j,job%j_text,job%j_length)
        write (output_unit, &
            '(1x,i4,1x,2a4,2x,100(2(3x,f8.5," of ",i0),:,/,16x))')  &
            active_level_indices(job%level),job%j_text(1:job%j_length),               &
            asf_set_ls%asf(job%level)%parity,(job%components(component_rank), &
                job%order(component_rank),component_rank=1,displayed_jj_count)
        write (output_unit, '(1x,a,1x,es0.16e3)') "              Total sum over  weight (in jj) is:",job%jj_sum
        write (output_unit, *)  " "
        write (output_unit, *)  "Definition of leading CSF:"
        write (output_unit, *)  " "
        call write_jj_csf(job%leading,job%order(1))
        ! output to the screen LS- coupling
        write (output_unit, *)  " "
        write (output_unit, *)  " "
        write (output_unit, *)  "Weights of major contributors to ASF in LS-coupling:"
        write (output_unit, *)  " "
        write (output_unit, *)  " Level  J Parity      CSF contributions"
        write (output_unit, *)  " "
    end subroutine report_jj

    subroutine gather_ls(job)
        use numeric_constants, only: zero
        type(conversion_job), intent(inout) :: job
        integer :: ls_rank_index

        ! Gathering overwrites every LS rank. Only the fixed-width terminal report reads beyond the last row.
        if (job%count < display_limit) then
            job%order(job%count+1:display_limit) = 0
            job%weights(job%count+1:display_limit) = zero
        end if
        job%ls_sum=job%rankings(job%slot)%squared_norm
        do ls_rank_index=1,job%count
            job%order(ls_rank_index)=job%rankings(job%slot)%component_order(ls_rank_index)
            job%components(ls_rank_index)=asf_set_ls%asf(job%level)%eigenvector(job%order &
                (ls_rank_index))
            job%weights(ls_rank_index)=job%components(ls_rank_index)*job%components(ls_rank_index)
        end do
    end subroutine gather_ls

    subroutine select_labels(job)
        type(conversion_job), intent(inout) :: job
        integer :: component_rank

        if (job%level > 1) then
            if (limit_omitted_weight == 1) then
                if (job%ls_sum*100.0_real64+abs(max_omitted_percent) <= 100.0_real64) &
                    call job%run%weight_warning("Omitted weight exceeds the requested limit", job%level, job%ls_sum)
            else if (abs(job%ls_sum) > 1.001_real64) then
                call job%run%weight_warning("Absolute weight sum exceeds 1.001", job%level, job%ls_sum)
            else if (abs(job%ls_sum) < 0.998_real64) then
                call job%run%weight_warning("Absolute weight sum below 0.998", job%level, job%ls_sum)
            end if
        end if
        job%reported = job%count
        do component_rank = 1,job%count
            if(abs(job%weights(component_rank)) < abs(job%threshold)) then
                job%reported = component_rank - 1
                exit
            end if
        end do
        if (job%reported <= 0) then
            stop "run_ls_coupling_conversion(): program stop C."
        end if
    end subroutine select_labels

    subroutine report_ls(job)
        use iso_fortran_env, only: output_unit
        use orbital_csf_basis, only: csf_count
        use half_integer_format, only: format_half_integer
        type(conversion_job), intent(inout) :: job
        integer :: component_rank, displayed_ls_count, ls_csf_index

        call format_half_integer(asf_set_ls%csf_set_ls%csf(job%order(1))%two_j,job%j_text,job%j_length)
        write (output_unit, &
            '(1x,i4,1x,2a4,2x,100(2(3x,f8.5," of ",i0),:,/,16x))')  &
            asf_set_ls%asf(job%level)%level_number,job%j_text(1:job%j_length), &
            asf_set_ls%csf_set_ls%csf(job%order(1))%parity,                   &
            (job%weights(component_rank),job%order(component_rank),component_rank=1,display_limit)
        write (output_unit, '(1x,a,1x,es0.16e3)') "              Total sum over  weight (in LSJ) is:",job%ls_sum
        write (output_unit, *)  " "
        write (output_unit, *)  "Definition of leading CSF:"
        write (output_unit, *)  " "
        displayed_ls_count = min(display_limit,job%reported)
        do  ls_csf_index = 1,csf_count
            do  component_rank = 1, displayed_ls_count
                if (ls_csf_index == job%order(component_rank)) then
                    call write_ls_csf(output_unit,asf_set_ls%csf_set_ls,ls_csf_index)
                    exit
                end if
            end do
        end do
    end subroutine report_ls

    subroutine start_labels(job)
        type(conversion_job), intent(inout) :: job

        if(job%wrote_first == 0) then
            job%wrote_first = 1
        else if(job%slot == 1 .and. job%wrote_first == 1) then
            write(lsj_label_unit,"(A1)") " "
        end if
    end subroutine start_labels

    subroutine write_component(job,component_rank,component_label)
        type(conversion_job), intent(inout) :: job
        integer, intent(in) :: component_rank
        character(*), intent(in) :: component_label
        integer :: label_length

        if(component_rank == 1) then
            write(lsj_label_unit,"(I3,1X,A4,5X,A1,8X,F16.9,5X,F7.3,A)")        &
                asf_set_ls%asf(job%level)%level_number,job%j_text(1:job%j_length),&
                asf_set_ls%csf_set_ls%csf(job%order(1))%parity,               &
                asf_set_ls%asf(job%level)%energy,job%ls_sum*100,"%"
            job%leading_label = component_label
        end if
        label_length = len_trim(component_label)
        write(lsj_label_unit,"(7X,F12.8,3X,F11.8,3X,A)") job%components(component_rank), &
            job%weights(component_rank),component_label(1:label_length)
    end subroutine write_component

    subroutine write_expansion(job)
        use numeric_constants, only: zero
        type(conversion_job), intent(in) :: job
        integer :: ls_csf_index,label_length

        if(job%write_expansion == 1) then
            if(job%slot == 1) then
                write (ls_expansion_unit, "(//A8,I4,2X,A8,I4)" ) "  2*J = ",       &
                    asf_set_ls%asf(job%level)%two_j,"NUMBER =",job%counts(job%block)
            end if
            label_length = len_trim(job%leading_label)
            write(ls_expansion_unit,"(3(A8,F15.10))") "Ssms=", zero, "g_J=",zero, "g_JLS=", zero
            write(ls_expansion_unit,"(I6,F16.9,2X,A)")                                &
                job%order(1),asf_set_ls%asf(job%level)%energy, &
                    job%leading_label(1:label_length)
            write(ls_expansion_unit,"(7F11.8)")                                       &
                (asf_set_ls%asf(job%level)%eigenvector(ls_csf_index), ls_csf_index=1,asf_set_ls%csf_set_ls%ls_csf_count)
        end if
    end subroutine write_expansion

    subroutine release_block(job)
        type(conversion_job), intent(inout) :: job

        call release_ls_expansion(asf_set_ls)
        deallocate(job%components)
        deallocate(job%weights)
        deallocate(job%order)
        deallocate(job%rankings, job%retained)
    end subroutine release_block

    subroutine close_conversion(job)
        type(conversion_job), intent(in) :: job

        if (job%write_unique == 1) then
            call close_output(unique_summary_unit, "JJ2LSJ unique summary unit")
            call close_output(unique_label_unit, "JJ2LSJ unique label unit")
        end if
        call close_output(lsj_label_unit, "JJ2LSJ lsj label unit")
        if (ls_expansion_unit /= -1) call close_output(ls_expansion_unit, "JJ2LSJ ls expansion unit")
        ls_expansion_unit = -1
    end subroutine close_conversion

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
        integer, intent(in) :: csf_index, csf_number_local
        integer                                 :: occupied_orbital_index, orbital_index, occupied_orbital_count, text_length
        integer :: coupled_two_j
        integer, pointer          :: occupied_orbital_indices(:)
        character(len=4), pointer :: shell_j_labels(:), intermediate_j_labels(:)
        character(len=4)                        :: formatted_j
        character(len=2)                        :: principal_n_text
        character(len=4), allocatable :: orbital_labels(:)
        integer :: orbital_l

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
                coupled_two_j = intermediate_two_j(orbital_index, csf_index)
                if (coupled_two_j == 0) then
                    intermediate_j_labels(occupied_orbital_count) = ""
                else
                    call format_half_integer(coupled_two_j,formatted_j,text_length)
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
        write(output_unit,'(3x,i10,")",6(a4,"(",i2,")",2x),:,/,(14x,6(a4,"(",i2,")",2x)))') &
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
        integer, intent(in)            :: destination_unit, csf_index
        type(csf_basis_ls), intent(in) :: csf_set_ls
        integer                                 :: occupied_shell_index, shell_index, occupied_shell_count, text_length
        integer, pointer          :: occupied_shell_indices(:)
        character(len=4)                        :: shell_term_label, intermediate_term_label
        character(len=4),pointer  :: shell_term_labels(:), intermediate_term_labels(:)
        character(len=4)                        :: formatted_j
        character(len=2)                        :: principal_n_text
        character(len=3), pointer :: nl_labels(:)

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
        integer, intent(in)            :: output_unit
        type(csf_basis_ls), intent(in) :: csf_set_ls
        integer, intent(in)            :: wrote_first_level
        integer                                  :: core_shell_index, label_index
        character (len=2)                        :: principal_n_text
        character (len=3), pointer :: core_shell_labels(:)

        integer :: ls_csf_index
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
    subroutine build_ls_basis(retained_csfs, index_byte_limit)
        ! Module dependencies
        use iso_fortran_env, only: int64
        use jj2lsj_configurations, only: configuration_groups, index_configurations, shell_occupations
        use jj2lsj_f_index, only: prepare_f_index
        use atomic_calculation_state,           only: electron_count
        use orbital_csf_basis,           only: orbital_count, orbital_principal_n, orbital_kappa
        use csf_pair_angular_state,             only: core_orbital_count
        use csf_quantum_queries, only: csf_total_j_code, csf_occupation
        implicit none (type, external)

        ! Arguments and local declarations
        integer, intent(in) :: retained_csfs(:)
        integer(int64), optional, intent(in) :: index_byte_limit
        type(configuration_groups) :: groups
        ! Single-shell crossover measured in Plan 0023-6 section 5.5, in LS-row / retained-jj pairs.
        integer(int64), parameter :: min_f_index_pairs = 240_int64
        logical :: prepare_f_tables
        integer(int64) :: budget, total_rows
        integer :: orbital_shell(orbital_count)
        integer(int64) :: retained_position, earlier_position
        type(nonrelativistic_subshell_label), pointer :: unique_shell_labels(:)
        integer, pointer  :: ls_nl_codes(:), jj_nl_codes(:)
        type(lsj_list)                  :: representative_csfs
        integer :: ls_shell_index, comparison_orbital_index, jj_csf_index, representative_csf_index, next_ls_csf_index
        integer(int64) :: generated_csf_count
        integer :: basis_action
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
                    orbital_shell(comparison_orbital_index) = ls_shell_index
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
        ! 3. Group by symmetry and total occupation of each non-core shell.
        allocate(representative_csfs%items(size(retained_csfs)))
        budget = huge(0_int64)
        if (present(index_byte_limit)) budget = index_byte_limit
        call index_configurations(retained_csfs, orbital_shell, asf_set_ls%csf_set_ls%shell_count, &
            asf_set_ls%csf_set_ls%closed_shell_count, budget, representative_csfs%items, &
            representative_csfs%list_size, groups)
        if (.not. allocated(groups%occupation)) then
            ! Use the original search if the optional index cannot be built.
            representative_csfs%list_size = 0
            do retained_position = 1, size(retained_csfs, kind=int64)
                jj_csf_index = retained_csfs(retained_position)
                is_new_entry = .true.
                ! Compare all earlier retained columns in jj order, just as in the mask scan.
                do earlier_position = 1, retained_position - 1
                    if (are_ls_csfs_equivalent(jj_csf_index, retained_csfs(earlier_position))) then
                        is_new_entry = .false.
                        exit
                    end if
                end do
                if (is_new_entry) then
                    representative_csfs%list_size = representative_csfs%list_size + 1
                    representative_csfs%items(representative_csfs%list_size) = jj_csf_index
                end if
            end do
        end if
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
        ! Count rows in first-representative order, including groups with no allowed LS term.
        total_rows = 0
        prepare_f_tables = .false.
        basis_action = 1
        do representative_list_index = 1, representative_csfs%list_size
            call select_representative(representative_list_index)
            generated_csf_count = 0
            call count_ls_basis_jobs(1, generated_csf_count)
            if (generated_csf_count > huge(next_ls_csf_index) - total_rows) &
                error stop "JJ2LSJ LS basis exceeds the row index range"
            total_rows = total_rows + generated_csf_count
            if (allocated(groups%row_offset)) groups%row_offset(representative_list_index) = total_rows
        end do
        asf_set_ls%csf_set_ls%ls_csf_count = int(total_rows)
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
        basis_action = 2
        ! Defer construction for small single-shell blocks. A directory built earlier remains usable.
        prepare_f_tables = total_rows > 0 .and. &
            (asf_set_ls%csf_set_ls%shell_count-asf_set_ls%csf_set_ls%closed_shell_count > 1 .or. &
            total_rows*size(retained_csfs,kind=int64) >= min_f_index_pairs)
        do representative_list_index = 1, representative_csfs%list_size
            call select_representative(representative_list_index)
            call count_ls_basis_jobs(1, generated_csf_count)
            if (allocated(groups%row_offset)) then
                if (next_ls_csf_index /= groups%row_offset(representative_list_index)) &
                    error stop "JJ2LSJ configuration row count changed during LS basis construction"
            end if
        end do
        if (next_ls_csf_index /= total_rows) error stop "JJ2LSJ incomplete LS basis"
        ! Only prune when every mapped orbital is represented by the overlap kernel.
        if (allocated(groups%occupation)) then
            do jj_orbital_index = 1, orbital_count
                ls_shell_index = orbital_shell(jj_orbital_index)
                associate (parent => asf_set_ls%csf_set_ls%parent(ls_shell_index))
                    if (jj_orbital_index /= parent%parent_minus .and. jj_orbital_index /= parent%parent_plus) exit
                    if (parent%parent_minus /= 0 .and. parent%parent_plus /= 0 .and. &
                        parent%parent_minus+1 /= parent%parent_plus) exit
                end associate
            end do
            if (jj_orbital_index > orbital_count) call prepare_candidates(groups, &
                asf_set_ls%csf_set_ls%closed_shell_count+1, asf_set_ls%csf_set_ls%candidates)
        end if
        deallocate(representative_csfs%items)
        deallocate(ls_nl_codes);  deallocate(jj_nl_codes)
        deallocate(shell_two_quasispin);   deallocate(shell_term_indices);    deallocate(ls_occupations)
        deallocate(shell_two_l);  deallocate(coupled_two_l);  deallocate(shell_two_s)
        deallocate(coupled_two_s)
    contains
        ! Both recursion passes consume the same full occupation, including closed shells.
        subroutine select_representative(group)
            ! Arguments
            integer, intent(in) :: group

            representative_csf_index = representative_csfs%items(group)
            target_two_j = csf_total_j_code(representative_csf_index) - 1
            if (allocated(groups%occupation)) then
                ls_occupations = groups%occupation(:,group)
            else
                call shell_occupations(representative_csf_index, orbital_shell, ls_occupations)
            end if
        end subroutine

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

            ! Arguments
            integer :: basis_action
            integer(int64) :: generated_csf_count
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
            integer :: shell_index
            integer(int64) :: generated_csf_count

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
                    if (prepare_f_tables .and. l_shell == 3) &
                        call prepare_f_index(min(subshell_occupation,14-subshell_occupation))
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
            integer, intent(in) :: first_csf_index, second_csf_index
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
    recursive function ls_jj_csf_overlap(jj_csf_index,ls_csf_index,cache)          result(coefficient_value)
        ! Arguments and result
        type(nine_j_table), optional, intent(inout) :: cache
        integer, intent(in) :: jj_csf_index, ls_csf_index
        real(real64) :: coefficient_value

        coefficient_value = finish_overlap(jj_csf_index,ls_csf_index,first_shell_factor(jj_csf_index,ls_csf_index),cache)
    end function ls_jj_csf_overlap

    ! Preserve the signed result, including particle-hole phase, before thresholding.
    recursive function first_shell_factor(jj_csf_index,ls_csf_index) result(coefficient_value)
        ! Module dependencies
        use orbital_csf_basis,           only: orbital_kappa
        use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: jj_csf_index,ls_csf_index
        real(real64)        :: coefficient_value

        ! Local declarations
        integer :: shell_number, lower_j_orbital_index, upper_j_orbital_index, &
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
        end if
        if (upper_j_orbital_index == 0) then
            first_peel_coupled_two_j = intermediate_two_j(lower_j_orbital_index, jj_csf_index)
            upper_orbital_two_j = iabs(orbital_kappa(lower_j_orbital_index))*2 + 1
            upper_occupation  = 0;    upper_term_two_j = 0;   upper_two_quasispin = (upper_orbital_two_j + 1)/2
        else
            upper_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            upper_occupation   = csf_occupation(upper_j_orbital_index,jj_csf_index)
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,upper_j_orbital_index,jj_csf_index)
            upper_term_two_j = csf_subshell_quantum_code(3,upper_j_orbital_index,jj_csf_index)-1
            first_peel_coupled_two_j = intermediate_two_j(upper_j_orbital_index, jj_csf_index)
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
    end function first_shell_factor

    recursive function finish_overlap(jj_csf_index,ls_csf_index,first,cache) result(coefficient_value)
        ! Module dependencies
        use numeric_constants, only: zero

        ! Arguments and result
        type(nine_j_table), optional, intent(inout) :: cache
        integer, intent(in) :: jj_csf_index, ls_csf_index
        real(real64), intent(in) :: first
        real(real64) :: coefficient_value

        ! Local declarations
        integer :: peel_shell_count, shell_number

        coefficient_value = first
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
                            & ls_csf_index,cache)
                    end if
                end do
            else
                coefficient_value = zero
            end if
        else
            coefficient_value = zero
        end if
    end function finish_overlap

    !     Return the value of main part of the transformation matrix from
    !     jj- to LS-coupling scheme in the case of any number of open
    !     shells.
    !
    recursive function ls_jj_shell_recoupling_factor(shell_number,jj_csf_index,ls_csf_index,cache)   result(coefficient_value)
        ! Module dependencies
        use orbital_csf_basis,           only: orbital_kappa
        use numeric_constants,          only: zero, one
        use wigner_6j_triangle_selection, only: allows_wigner_6j_triangles
        use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code
        use wigner_9j, only: wigner_9j_value
        use wigner_6j, only: wigner_6j_value
        implicit none (type, external)

        ! Arguments
        type(nine_j_table), optional, intent(inout) :: cache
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
        if (lower_j_orbital_index == 0) then
            lower_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            lower_occupation   = 0;    lower_term_two_j = 0;    lower_two_quasispin = (lower_orbital_two_j + 1)/2
        else
            lower_orbital_two_j  = iabs(orbital_kappa(lower_j_orbital_index))*2 - 1
            lower_occupation   = csf_occupation(lower_j_orbital_index,jj_csf_index)
            lower_two_quasispin   = (lower_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,lower_j_orbital_index,jj_csf_index)
            lower_term_two_j = csf_subshell_quantum_code(3,lower_j_orbital_index,jj_csf_index)-1
        end if
        if (upper_j_orbital_index == 0) then
            upper_orbital_two_j  = iabs(orbital_kappa(lower_j_orbital_index))*2 - 1
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2
            upper_occupation   = 0;         upper_term_two_j = 0
        else
            upper_orbital_two_j  = iabs(orbital_kappa(upper_j_orbital_index))*2 - 1
            upper_occupation   = csf_occupation(upper_j_orbital_index,jj_csf_index)
            upper_two_quasispin   = (upper_orbital_two_j + 1)/2 - csf_subshell_quantum_code(1,upper_j_orbital_index,jj_csf_index)
            upper_term_two_j = csf_subshell_quantum_code(3,upper_j_orbital_index,jj_csf_index)-1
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
            ! A missing partner carries forward the coupling of the last existing orbital.
            previous_last_jj_orbital = asf_set_ls%csf_set_ls%parent(shell_number-1)%parent_plus
            if (previous_last_jj_orbital == 0) then
                previous_last_jj_orbital = asf_set_ls%csf_set_ls%parent(shell_number-1)%parent_minus
            end if
            previous_shell_two_j = intermediate_two_j(previous_last_jj_orbital, jj_csf_index)
            through_lower_two_j = previous_shell_two_j
            if (lower_j_orbital_index /= 0) through_lower_two_j = intermediate_two_j(lower_j_orbital_index, jj_csf_index)
            through_shell_two_j = through_lower_two_j
            if (upper_j_orbital_index /= 0) through_shell_two_j = intermediate_two_j(upper_j_orbital_index, jj_csf_index)

            shell_two_l = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_l(shell_number)
            shell_two_s = asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_s(shell_number)
            through_shell_two_l = asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_l(shell_number)
            through_shell_two_s = asf_set_ls%csf_set_ls%csf(ls_csf_index)%intermediate_two_s(shell_number)
            if (shell_number == 2) then
                previous_shell_two_l =asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_l(shell_number-1)
                previous_shell_two_s =asf_set_ls%csf_set_ls%csf(ls_csf_index)%shell_two_s(shell_number-1)
            else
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
                        call evaluate_nine_j([previous_shell_two_l,previous_shell_two_s,previous_shell_two_j,shell_two_l, &
                            shell_two_s,shell_two_j,through_shell_two_l,through_shell_two_s,through_shell_two_j], &
                            triangles_allowed,wigner_9j_coefficient,cache)
                        recoupling_sum = recoupling_sum + (shell_two_j + one) * wigner_6j_coefficient * wigner_9j_coefficient * &
                            ls_jj_recoupling_coefficient(l_shell,ls_occupation,ls_term_index,ls_two_quasispin,shell_two_l, &
                                shell_two_s,shell_two_j, &
                            lower_orbital_two_j,lower_occupation,lower_two_quasispin,lower_term_two_j,    &
                            upper_orbital_two_j,upper_two_quasispin,upper_term_two_j,cache)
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

end module jj2lsj_conversion
