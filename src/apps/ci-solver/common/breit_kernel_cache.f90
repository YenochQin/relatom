! Optional rank-local backing store. Consumers only see copies in the four original slots.
module breit_kernel_cache
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use memory_arithmetic, only: checked_add, checked_product, aligned_size
    use radial_grid_factors, only: common_minimum, factor_usage, grid_generation
    use radial_grid_state, only: radial_point_count
    use grasp_parameters, only: max_orbitals, max_radial_points
    use breit_bessel_cache_keys, only: kernel_context, wave_tag_bytes
    use breit_bessel_workspace, only: breit_phi_minus_one, breit_psi_minus_one, breit_photon_wave_numbers
    implicit none (type, external)
    private
    public :: prepare_kernel_cache, clear_kernel_cache, release_kernel_cache
    public :: restore_kernel, store_kernel, kernel_storage_bytes

    type :: kernel_entry
        integer(int64) :: key = 0, context(7) = 0
        real(real64) :: wave = 0
    end type
    type :: kernel_storage
        type(kernel_entry), allocatable :: entries(:)
        real(real64), allocatable :: values(:,:,:)
        integer(int64) :: grid = 0
        integer :: group = 0
    end type
    type(kernel_storage) :: active
    type, public :: kernel_account
        integer(int64) :: requested = 0, resident = 0, peak = 0, failures = 0, releases = 0
        integer :: capacity = 0
    end type
    type(kernel_account), protected, public :: kernel_usage
    integer(int64), parameter :: fixed = wave_tag_bytes + &
        (storage_size(active,kind=int64)+storage_size(kernel_usage,kind=int64))/8
    integer(int64), parameter :: entry_bytes = storage_size(kernel_entry(),kind=int64)/8

contains
    pure integer(int64) function kernel_storage_bytes(points,count) result(bytes)
        integer, intent(in) :: points,count
        integer(int64) :: stride

        bytes = 0
        if (count == 0) return
        stride = checked_add(entry_bytes,checked_product(int(points,int64),2*storage_size(0.0_real64,kind=int64)/8))
        bytes = checked_add(aligned_size(fixed,8_int64),checked_product(int(count,int64),stride))
    end function

    subroutine prepare_kernel_cache(enabled,installed,orbitals,limit,agree)
        logical, intent(in) :: enabled,installed(2)
        integer, intent(in) :: orbitals
        integer(int64), intent(in) :: limit
        procedure(common_minimum), optional :: agree
        integer :: n, demand, count, status, success
        integer(int64) :: pairs, overhead, stride, charge

        call release_kernel_cache()
        kernel_usage%requested = 0
        ! The table-hit mask is already collective at this phase boundary.
        if (.not.enabled .or. all(installed)) return
        n = radial_point_count
        if (orbitals < 1 .or. orbitals > max_orbitals .or. n < 1 .or. n > max_radial_points) &
            error stop "Invalid Breit kernel cache dimensions"
        pairs = checked_product(int(orbitals,int64),int(orbitals,int64)+1)/2
        ! One order per pair for group 1, lower and upper orders for group 2.
        demand = int(checked_product(pairs,merge(1_int64,2_int64,installed(2))))
        kernel_usage%requested = kernel_storage_bytes(n,demand)
        ! The experimental envelope includes the concurrent power table and its publication token.
        overhead = checked_add(aligned_size(fixed,8_int64),checked_add(factor_usage%resident,8_int64))
        stride = kernel_storage_bytes(n,1)-aligned_size(fixed,8_int64)
        count = 0
        if (overhead >= 0 .and. limit > overhead .and. stride > 0) &
            count = int(min(int(demand,int64),(limit-overhead)/stride))
        if (present(agree)) call agree(count)
        if (count == 0) return

        charge = kernel_storage_bytes(n,count)
        allocate(active%values(n,2,count),stat=status)
        if (status == 0) then
            kernel_usage%peak = max(kernel_usage%peak,charge-entry_bytes*count)
            allocate(active%entries(count),stat=status)
        end if
        if (status == 0) kernel_usage%peak = max(kernel_usage%peak,charge)
        success = merge(1,0,status == 0)
        if (present(agree)) call agree(success)
        if (success == 0) then
            kernel_usage%failures = kernel_usage%failures+1
            call release_kernel_cache()
            return
        end if
        active%entries%key = 0
        active%grid = grid_generation
        kernel_usage%resident = charge
        kernel_usage%capacity = count
    end subroutine

    subroutine clear_kernel_cache(group)
        integer, intent(in) :: group

        if (allocated(active%entries)) active%entries%key = 0
        active%group = group
    end subroutine

    subroutine release_kernel_cache()
        active%group = 0
        if (allocated(active%entries)) deallocate(active%entries)
        if (allocated(active%values)) deallocate(active%values)
        if (kernel_usage%capacity > 0) kernel_usage%releases = kernel_usage%releases+1
        kernel_usage%capacity = 0
        kernel_usage%resident = 0
    end subroutine

    ! Unordered triangular index. A new order or a collision evicts just this entry.
    integer function location(a,b,slot) result(index)
        integer, intent(in) :: a,b,slot
        integer(int64) :: pair,hi

        index = 0
        if (active%group == 0 .or. kernel_usage%capacity == 0) return
        if (active%grid /= grid_generation .or. size(active%values,1) /= radial_point_count) return
        hi = max(a,b)
        pair = hi*(hi-1)/2 + min(a,b)-1
        if (active%group == 2) pair = 2*pair+slot-1
        index = 1+int(modulo(pair,int(kernel_usage%capacity,int64)))
    end function

    logical function restore_kernel(r,f,key,a,b) result(hit)
        integer, intent(in) :: r,f,key,a,b
        integer :: index,n

        hit = .false.
        index = location(a,b,r)
        if (index == 0) return
        if (active%entries(index)%key /= key) return
        if (any(active%entries(index)%context /= kernel_context(a,b))) return
        n = radial_point_count
        breit_phi_minus_one(r,f,:n) = active%values(:,1,index)
        breit_psi_minus_one(r,f,:n) = active%values(:,2,index)
        breit_photon_wave_numbers(f) = active%entries(index)%wave
        hit = .true.
    end function

    subroutine store_kernel(r,f,key,a,b)
        integer, intent(in) :: r,f,key,a,b
        integer :: index,n

        index = location(a,b,r)
        if (index == 0) return
        n = radial_point_count
        active%entries(index)%key = 0
        active%values(:,1,index) = breit_phi_minus_one(r,f,:n)
        active%values(:,2,index) = breit_psi_minus_one(r,f,:n)
        active%entries(index)%wave = breit_photon_wave_numbers(f)
        active%entries(index)%context = kernel_context(a,b)
        active%entries(index)%key = key
    end subroutine
end module breit_kernel_cache
