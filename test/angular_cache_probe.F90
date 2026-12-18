! Use the serial two-block fixture with synthetic EAL weights and one-record windows.
module angular_cache_callbacks
    use iso_fortran_env, only: real64
    use angular_group_operations, only: channel_scan
    implicit none (type, external)
contains
    real(real64) function clock()
        clock = 0
    end function

    subroutine report(source,orbital,cursor)
        character(*), intent(in) :: source
        integer, intent(in) :: orbital
        type(channel_scan), intent(in) :: cursor
        if (source /= "contraction" .or. orbital /= 0 .or. cursor%block < 1) error stop "scan"
    end subroutine
end module

program angular_cache_probe
    use angular_cache_callbacks, only: clock,report
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_contractions, only: reset_density_epochs, begin_density_epoch, prepare_group_table, &
        density_epoch, contracted_values, contracted_labels, on_demand, table_bytes
    use sparse_density, only: block_density, density_policy, cache_budget
    use orbital_csf_basis, only: orbital_count
    use atomic_calculation_state, only: level_average_weights
    use fixed_orbital_flags, only: is_orbital_fixed
    implicit none (type, external)
#ifdef CACHE_WRAP_MALLOC
    interface
        subroutine fail_allocation(first,bytes) bind(c)
            use iso_c_binding, only: c_size_t
            integer(c_size_t), value :: first,bytes
        end subroutine
    end interface
#endif
    type(block_density) :: density
    integer(int64) :: stored, needed
    logical :: rebuilt
    character(16) :: scenario

    call angular_input%open("case.spin-angular",0,1,2)
    orbital_count = 3
    is_orbital_fixed = .false.
    allocate(level_average_weights(4))
    level_average_weights = [0.1_real64,0.2_real64,0.3_real64,0.4_real64]
    call get_command_argument(1,scenario)
    if (scenario == "fixture") then
        call check_real_density()
        call angular_input%close()
        stop
    end if
    call reset_density_epochs()
    if (density_policy /= "block" .or. cache_budget /= 67108864_int64) error stop "explicit 64 MiB cap"
    ! An oversized directory must select replay before allocating or scanning any group.
    needed = angular_input%file%blocks(1)%group_count
    angular_input%file%blocks(1)%group_count = cache_budget/12 + 1
    call prepare()
    if (.not. on_demand .or. table_bytes /= 0 .or. allocated(contracted_values)) error stop "table budget"
    angular_input%file%blocks(1)%group_count = needed
    call reset_density_epochs()
    call angular_input%select_block(1)
    needed = 8*(angular_input%current%sparse_positions+1)
    call density%prepare(1,.false.,needed)
    if (density%mode /= "block" .or. density%bytes /= needed) error stop "exact budget"
    call density%prepare(1,.false.,needed-1)
    call check_direct()
#ifdef CACHE_WRAP_MALLOC
    ! Fail the second allocation after the values array has been allocated.
    call fail_allocation(needed-8,8_int64)
    call density%prepare(1,.false.,needed)
    call check_direct()
    stored = sum(angular_input%file%blocks%group_count)
    call fail_allocation(4*stored,8*stored)
    call prepare()
    if (.not. on_demand .or. table_bytes /= 0 .or. allocated(contracted_labels) .or. &
        allocated(contracted_values)) error stop "partial table survived"
#endif
    call begin_density_epoch()
    call prepare()
    if (.not. rebuilt .or. stored == 0 .or. on_demand) error stop "first build"
    call prepare()
    if (rebuilt) error stop "cache miss"
    is_orbital_fixed(3) = .true.
    call prepare()
    if (.not. rebuilt) error stop "stale coverage"
    call begin_density_epoch()
    if (density_epoch /= 2 .or. allocated(contracted_values)) error stop "stale epoch"
    call prepare()
    if (.not. rebuilt) error stop "missing rebuild"
    call reset_density_epochs()
    if (density_epoch /= 0 .or. allocated(contracted_values)) error stop "reentry"
    call begin_density_epoch()
    call prepare()
    if (.not. rebuilt .or. density_epoch /= 1) error stop "reentry build"
    call reset_density_epochs()
    call check_bitmap()
    call angular_input%close()
    deallocate(level_average_weights)
contains
    subroutine check_real_density()
        use contraction_budget, only: measure_cache, cache_requirements, apply_cache_grant, allocate_group_storage
        use angular_contractions, only: density_peak_bytes, release_contractions
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block
        use symmetry_block_offsets, only: eigenvalue_offsets_by_block, mixing_offsets_by_block
        use eigenstate_expansions, only: csf_mixing_coefficients
        use memory_budget, only: mib, unknown
        type(cache_requirements) :: needs
        integer, parameter :: grants(*) = [152,151,136,135,120,119,0]
        integer :: i
        integer(int64) :: expected(2),bytes
        integer(int64), allocatable :: bounds(:,:,:)
        integer, allocatable :: labels(:)
        real(real64), allocatable :: values(:)
        logical :: success
        real(real64) :: off_diagonal(2)
        allocate(csf_counts_by_block(2),eigenvector_counts_by_block(2))
        allocate(eigenvalue_offsets_by_block(2),mixing_offsets_by_block(2))
        csf_counts_by_block = 2
        eigenvector_counts_by_block = 2
        eigenvalue_offsets_by_block = [0,2]
        mixing_offsets_by_block = [0,4]
        csf_mixing_coefficients = [0.5_real64,0.25_real64,-0.5_real64,0.5_real64, &
            0.25_real64,-0.5_real64,0.125_real64,0.25_real64]
        level_average_weights = [0.125_real64,0.25_real64,0.5_real64,0.125_real64]
        off_diagonal = [0.125_real64*0.125_real64-0.25_real64*0.25_real64, &
            -0.125_real64*0.5_real64+0.03125_real64*0.125_real64]
        expected = transfer(off_diagonal*0.75_real64,expected)
        call reset_density_epochs(parallel=.true.)
        call measure_cache(1,needs)
        if (needs%table /= 120 .or. needs%workspace <= 0) error stop "cache sizes"
        do i = 1,size(grants)
            call begin_density_epoch()
            call apply_cache_grant(needs,int(grants(i),int64),"synthetic")
            call prepare_group_table(.true.,1,.false.,1,clock,report,rebuilt,stored)
            if (allocated(angular_input%column_by_position)) error stop "column map leak"
            if (grants(i) < 120) then
                if (.not. on_demand .or. rebuilt .or. allocated(contracted_values)) error stop "replay"
                cycle
            end if
            if (stored /= 2 .or. .not. rebuilt) error stop "incomplete group table"
            if (any(transfer(contracted_values,expected) /= expected)) error stop "EOL contraction changed"
            if (density_peak_bytes+table_bytes > grants(i)) error stop "over budget"
            if (density_policy == "direct" .and. density_peak_bytes > 16) error stop "direct precomputed"
        end do
        call release_contractions()
#ifdef CACHE_WRAP_MALLOC
        ! Force a map allocation failure after creating the one-entry column window.
        call angular_input%select_block(1)
        call begin_density_epoch()
        call apply_cache_grant(needs,136_int64,"map_failure")
        ! Arm after the 2 x 3 x 2 int64 bounds, past the 12-byte demand mask.
        call fail_allocation(96_int64,12_int64)
        call prepare_group_table(.true.,1,.false.,1,clock,report,rebuilt,stored)
        if (any(transfer(contracted_values,expected) /= expected)) error stop "map fallback changed EOL bits"
        if (allocated(angular_input%column_by_position)) error stop "failed map survived"
        print *, "map fault injected"
        call release_contractions()
#endif
        ! Exercise the production allocator with synthetic counts, without reading dummy groups.
        angular_input%file%blocks(1)%group_count = 5600000
        call measure_cache(1,needs)
        call apply_cache_grant(needs,unknown,"unknown_headroom")
        call allocate_group_storage(needs,labels,values,bounds,success)
        if (success .or. cache_budget /= 0) error stop "unknown table allowance"
        call apply_cache_grant(needs,64*mib,"synthetic")
        call allocate_group_storage(needs,labels,values,bounds,success)
        if (success .or. allocated(labels) .or. allocated(values) .or. allocated(bounds)) error stop "limited table"
        call apply_cache_grant(needs,128*mib,"synthetic")
        call allocate_group_storage(needs,labels,values,bounds,success)
        if (.not. success) error stop "large table allocation"
        labels = 217
        values = 0.25_real64
        bounds = 0
        bytes = 4*size(labels,kind=int64)+8*size(values,kind=int64)+8*size(bounds,kind=int64)
        if (bytes /= needs%table .or. bytes <= 64*mib) error stop "actual table bytes"
        print *, "allocated table bytes",bytes
        if (cache_budget <= 64*mib .or. cache_budget /= needs%demand) error stop "old limit"
        print *, "real EOL bits verified"
    end subroutine

    subroutine check_bitmap()
        integer :: i
        logical :: diagonal
        real(real64) :: value

        deallocate(level_average_weights)
        allocate(level_average_weights(65))
        level_average_weights = 1.0_real64
        associate(block=>angular_input%current)
            block%local_columns = 65
            block%sparse_positions = 65
            block%group_count = 1
            block%column_ends = [(i,i=0,65)]
            block%row_indices = [(i,i=1,65)]
        end associate
        call density%prepare(1,.false.,536_int64)
        if (density%mode /= "block" .or. size(density%diagonal) /= 2) error stop "bitmap size"
        do i = 64,65
            call density%lookup(i,value,diagonal)
            if (.not. diagonal .or. value /= 1.0_real64) error stop "bitmap boundary"
        end do
    end subroutine

    subroutine prepare()
        call prepare_group_table(.false.,1,.false.,1,clock,report,rebuilt,stored)
    end subroutine

    subroutine check_direct()
        real(real64) :: value
        logical :: diagonal
        if (density%mode /= "direct" .or. allocated(density%values) .or. allocated(density%diagonal)) &
            error stop "partial density survived"
        call density%lookup(1,value,diagonal)
        if (.not. diagonal .or. value /= level_average_weights(1)) error stop "direct lookup"
    end subroutine

end program
