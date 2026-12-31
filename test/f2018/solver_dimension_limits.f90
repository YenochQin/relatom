! Use dimensions alone. No large vectors, matrices, restart files or collective buffers.
program solver_dimension_limits
    use application_config, only: load_config, cfg_text
    use solver_dimensions, only: davidson_options, read_davidson_options, davidson_workspace_size, block_offsets
    use block_level_selection, only: read_block_level_selection
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block, &
        eigenvector_counts_by_block, highest_selected_level_by_block
    implicit none (type, external)

    type(davidson_options) :: options, compact
    integer :: limit, invalid, total, rows(12), kept(12), csfs(3), levels(3), mixing(3), buffer(0:14), i
    character(8) :: labels(12)
    character(32) :: mode

    mode = ""
    if (command_argument_count()>0) then
        call load_config("mcdhf")
        mode = cfg_text("conf")
    end if
    if (len_trim(mode) > 0) then
        call read_davidson_options(options)
        symmetry_block_count = merge(12,1,mode == "mixing")
        if (mode == "multiple") symmetry_block_count = 3
        allocate(csf_counts_by_block(0:symmetry_block_count), eigenvector_counts_by_block(symmetry_block_count), &
            highest_selected_level_by_block(symmetry_block_count))
        csf_counts_by_block(0) = 0
        labels = "0+"
        if (mode == "mixing") then
            csf_counts_by_block(1:) = 6000000
            call read_block_level_selection(labels,options,.true.)
        else if (mode == "single" .or. mode == "multiple") then
            csf_counts_by_block(1:) = 1
            if (mode == "multiple") csf_counts_by_block(1:) = [2,3,5]
            call read_block_level_selection(labels,options,.true.)
            print *, "retained", sum(eigenvector_counts_by_block), "highest", maxval(highest_selected_level_by_block)
        else
            csf_counts_by_block(1:) = merge(7669438,7669439,mode == "boundary")
            if (mode == "highest") csf_counts_by_block(1:) = 2001
            if (mode == "compact") csf_counts_by_block(1:) = 10737312
            if (mode == "over_compact") csf_counts_by_block(1:) = 10737313
            call read_block_level_selection(labels,options,.false.)
            print *, "retained", eigenvector_counts_by_block, "highest", highest_selected_level_by_block
        end if
        stop
    end if

    if (options%direct_diagonalization_limit /= 2000 .or. options%initial_submatrix_order /= 2000) &
        error stop "default leading block"
    if (options%initial_order(1999) /= 1999 .or. options%initial_order(2001) /= 2000 .or. &
        options%subspace_limit(2000,1) /= 0 .or. options%subspace_limit(2001,1) /= 82) error stop "direct boundary"
    if (options%ci_iteration_limit(4279,3) /= 600 .or. options%ci_iteration_limit(10000,3) /= 1000 .or. &
        options%mcdhf_iteration_limit(4169,1) /= 200 .or. options%mcdhf_iteration_limit(4169,30) /= 4169) &
        error stop "iteration budgets"
    if (options%expansion_width(3,.false.) /= 1 .or. options%expansion_width(3,.true.) /= 3) &
        error stop "memory/disk width"
    compact = davidson_options(extra_subspace_columns=40)
    limit = options%subspace_limit(7669438,30)
    if (limit /= 140 .or. davidson_workspace_size(7669438,30,limit) /= 2147483410 .or. &
        davidson_workspace_size(7669439,30,limit) /= 0) error stop "default workspace boundary"
    limit = compact%subspace_limit(10737312,30)
    if (limit /= 100 .or. davidson_workspace_size(10737312,30,limit) /= 2147483530 .or. &
        davidson_workspace_size(10737313,30,limit) /= 0) error stop "compact workspace boundary"
    ! Retain the original Plan 0021 B reproducer with the old 120-column limit.
    limit = 120
    if (davidson_workspace_size(8947722,30,limit) /= 2147483430) error stop "last valid CI order"
    if (davidson_workspace_size(8947723,30,limit) /= 0) error stop "first invalid CI order"
    if (davidson_workspace_size(huge(0),huge(0),huge(0)) /= 0) error stop "wide product"
    if (davidson_workspace_size(100,2,0) /= 202 .or. davidson_workspace_size(huge(0),1,0) /= 0) &
        error stop "worker result extent"
    if (davidson_workspace_size(100,5,4) /= 0) error stop "invalid root interval"
    if (compact%subspace_limit(6000000,30) /= 100) error stop "compact limit"
    limit = options%subspace_limit(6000000,30)
    if (davidson_workspace_size(6000000,30,limit) /= 1680040770) error stop "MPI single block"

    rows = 6000000
    kept = 30
    call block_offsets(rows,kept(:11),total,invalid)
    if (invalid /= -1 .or. total /= 0) error stop "mismatched block counts"
    call block_offsets(rows,kept,total,invalid)
    if (invalid /= 12 .or. total /= 0) error stop "cumulative overflow"
    call block_offsets([40000000,40000000],[30,30],total,invalid)
    if (invalid /= 2) error stop "original offset reproducer"
    call block_offsets([huge(0)],[1],total,invalid)
    if (invalid /= 0 .or. total /= huge(0)) error stop "last legal offset"
    call block_offsets([huge(0),1],[1,1],total,invalid)
    if (invalid /= 2) error stop "first illegal offset"
    call block_offsets([2,3,5],[1,2,1],total,invalid,csfs,levels,mixing)
    if (invalid /= 0 .or. total /= 13 .or. any(csfs /= [0,2,5]) .or. any(levels /= [0,1,3]) .or. &
        any(mixing /= [0,2,8])) error stop "block prefixes"
    buffer = -1
    buffer(mixing(2)+1:mixing(3)) = [(i,i=1,6)]
    if (any(buffer(:2) /= -1) .or. any(buffer(3:8) /= [(i,i=1,6)]) .or. any(buffer(9:) /= -1)) &
        error stop "adjacent block overwritten"
end program solver_dimension_limits
