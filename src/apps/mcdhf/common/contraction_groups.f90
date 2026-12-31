! Cover the actual Lagrange partners requested by this run. The same
! in-order packing feeds serial and distributed radial calculations.
module contraction_groups
    use iso_fortran_env, only: int64
    use angular_solver_input, only: angular_input
    use angular_group_operations, only: window_result
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels
    implicit none (type, external)
    private
    public :: group_mask, pack_sums
contains
    subroutine group_mask(orbital,both_sides,required)
        integer, intent(in) :: orbital
        logical, intent(in) :: both_sides
        logical, intent(out) :: required(orbital_count)
        integer :: pair,i
        if (orbital < 1 .or. orbital > orbital_count .or. orbital_count /= angular_input%file%header%orbital_count) &
            call fail_file_io("Prepare angular contractions",0,"Orbital outside angular basis")
        required = .not. is_orbital_fixed(:orbital_count)
        if (both_sides .and. associated(lagrange_orbital_pair_labels)) then
            do i = 1,lagrange_multiplier_count
                pair = lagrange_orbital_pair_labels(i)
                required(mod(pair,orbital_index_radix)) = .true.
                required(pair/orbital_index_radix) = .true.
            end do
        end if
        required(orbital) = .true.
    end subroutine

    subroutine pack_sums(block,sums,stored,group_bounds,contracted_labels,contracted_values)
        use iso_fortran_env, only: real64
        integer, intent(in) :: block
        type(window_result), intent(in) :: sums
        integer(int64), intent(inout) :: stored,group_bounds(:,31:,:)
        integer, intent(inout) :: contracted_labels(:)
        real(real64), intent(inout) :: contracted_values(:)
        integer :: channel,g

        associate(b=>angular_input%current)
            do channel=31,ubound(group_bounds,2)
                group_bounds(1,channel,block)=stored+1
                do g=int(b%channel_offsets(channel-30))+1,int(b%channel_offsets(channel-29))
                    if (.not.sums%selected(g)) cycle
                    stored=stored+1
                    contracted_labels(stored)=b%labels(g)
                    contracted_values(stored)=sums%values(g)
                end do
                group_bounds(2,channel,block)=stored
            end do
        end associate
    end subroutine
end module contraction_groups
