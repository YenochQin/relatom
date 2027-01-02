! Precomputed rank slices (1,2) and sorted, on-demand Breit integrals (3:6).
module breit_integral_tables
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use breit_kernel_cache, only: clear_kernel_cache, release_kernel_cache
    use breit_rank_offsets, only: valid_breit_order
    use breit_bessel_cache_keys, only: clear_kernel_keys
    use breit_bessel_workspace, only: breit_photon_wave_numbers
    use lookup_breit_radial_integral_interface, only: lookup_breit_radial_integral
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_integral_counts, breit_integral_indices_1, breit_integral_indices_2
    public :: breit_integral_values_1, breit_integral_values_2, breit_key, cached_breit_integral
    public :: release_breit_tables, reset_breit_cache, reset_breit_workspace, rank_slice_value

    ! Counts reported by the matrix builder are local cache misses, not replicated table sizes.
    integer :: breit_integral_counts(6) = 0
    integer, allocatable :: breit_integral_indices_1(:), breit_integral_indices_2(:)
    real(real64), allocatable :: breit_integral_values_1(:), breit_integral_values_2(:)
    type :: integral_cache
        integer(int64), allocatable :: keys(:)
        real(real64), allocatable :: values(:)
    end type integral_cache
    type(integral_cache), public :: cache(3:6)
contains
    subroutine reset_breit_cache()
        integer :: kind_index

        do kind_index = 3, 6
            if (allocated(cache(kind_index)%keys)) deallocate(cache(kind_index)%keys,cache(kind_index)%values)
        end do
        breit_integral_counts = 0
        call reset_breit_workspace()
    end subroutine reset_breit_cache

    ! Pretabulation leaves transient frequency slots behind. Clear them
    ! independently of the ordered type 3-6 tables and their counts.
    subroutine reset_breit_workspace(group)
        integer, optional, intent(in) :: group

        if (present(group)) then
            call clear_kernel_cache(group)
        else
            call release_kernel_cache()
        end if
        call clear_kernel_keys()
        breit_photon_wave_numbers = 0.0_real64
    end subroutine reset_breit_workspace

    subroutine release_breit_tables()
        if (allocated(breit_integral_indices_1)) deallocate(breit_integral_indices_1,breit_integral_values_1)
        if (allocated(breit_integral_indices_2)) deallocate(breit_integral_indices_2,breit_integral_values_2)
        call reset_breit_cache()
    end subroutine release_breit_tables

    ! Ordered digits. The precomputed groups store only a quartet inside a rank slice.
    pure integer(int64) function breit_key(n,a,b,c,d,rank) result(key)
        use grasp_parameters, only: max_orbitals, maximum_orbital_two_j
        integer, intent(in) :: n,a,b,c,d,rank
        integer(int64) :: base

        if (n < 1 .or. n > max_orbitals .or. min(a,b,c,d) < 1 .or. max(a,b,c,d) > n .or. &
            rank < 0 .or. rank > maximum_orbital_two_j+1) error stop "Invalid Breit integral label"
        base = int(n,int64)+1
        key = (((rank*base+a)*base+b)*base+c)*base+d
    end function breit_key

    real(real64) function rank_slice_value(keys,values,offsets,rank,key) result(value)
        integer, intent(in) :: keys(:), offsets(0:), rank, key
        real(real64), intent(in) :: values(:)
        integer :: low, high, mid

        if (rank < 0 .or. rank >= ubound(offsets,1)) error stop "Invalid Breit rank"
        low = offsets(rank)
        high = offsets(rank+1)-1
        if (low < 1 .or. high > size(keys)) error stop "Invalid Breit rank offsets"
        do while (low <= high)
            mid = low+(high-low)/2
            if (keys(mid) == key) then
                value = values(mid)
                return
            else if (keys(mid) < key) then
                low = mid+1
            else
                high = mid-1
            end if
        end do
        error stop "Missing Breit integral in rank slice"
    end function rank_slice_value

    real(real64) function cached_breit_integral(group,a,b,c,d,rank) result(value)
        use orbital_csf_basis, only: orbital_count
        integer, intent(in) :: group,a,b,c,d,rank
        integer(int64) :: key
        integer :: low, high, mid, used, capacity

        if (group < 3 .or. group > 6) error stop "Invalid Breit cache group"
        if (.not.valid_breit_order(group,rank)) error stop "Invalid Breit radial order"
        key = breit_key(orbital_count,a,b,c,d,rank)
        associate(table => cache(group))
            used = breit_integral_counts(group)
            low = 1
            high = used
            do while (low <= high)
                mid = low+(high-low)/2
                if (table%keys(mid) == key) then
                    value = table%values(mid)
                    return
                else if (table%keys(mid) < key) then
                    low = mid+1
                else
                    high = mid-1
                end if
            end do
            if (used == huge(used)) error stop "Breit cache count overflow"
            value = lookup_breit_radial_integral(group,a,b,c,d,rank)
            if (used == 0) then
                allocate(table%keys(10000),table%values(10000))
            else if (used == size(table%keys)) then
                capacity = used+min(used/2,huge(used)-used)
                call grow_cache(table,capacity)
            end if
            if (low <= used) then
                table%keys(low+1:used+1) = table%keys(low:used)
                table%values(low+1:used+1) = table%values(low:used)
            end if
            table%keys(low) = key
            table%values(low) = value
            breit_integral_counts(group) = used+1
        end associate
    end function cached_breit_integral

    subroutine grow_cache(table,capacity)
        type(integral_cache), intent(inout) :: table
        integer, intent(in) :: capacity
        type(integral_cache) :: larger
        integer :: used

        used = size(table%keys)
        allocate(larger%keys(capacity),larger%values(capacity))
        larger%keys(:used) = table%keys
        larger%values(:used) = table%values
        call move_alloc(larger%keys,table%keys)
        call move_alloc(larger%values,table%values)
    end subroutine grow_cache
end module breit_integral_tables
