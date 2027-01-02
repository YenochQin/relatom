! Replicated slices (0,1,2) are restored collectively. The remaining
! caches contain only raw, ordered, mass-independent local integrals.
module ci_radial_cache
    use iso_fortran_env, only: int64,real64,error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use ci_shared, only: radial_cache
    use ci_cache_io, only: ci_table_size,ci_table_io
    use distributed_slater_integrals, only: local_slater_integral_indices,local_slater_integral_values
    use coulomb_rank_offsets, only: coulomb_integral_offsets_by_rank
    use breit_rank_offsets, only: first_breit_integral_group_offsets,second_breit_integral_group_offsets
    use breit_integral_tables, only: breit_integral_indices_1,breit_integral_indices_2,breit_integral_values_1, &
        breit_integral_values_2,cache,breit_integral_counts
    use kinetic_energy_integral_table
    use vinti_integral_table
    use hamiltonian_correction_flags, only: include_normal_mass_shift,include_specific_mass_shift,include_transverse_interaction
    use orbital_csf_basis, only: orbital_count,orbital_two_j
    implicit none (type,external)
    private
    public :: find_tables,install_tables,save_tables,restore_local
    integer(int64) :: lengths(0:8),directories(0:8)
    logical :: found(0:8)
contains
    subroutine find_tables(hits)
        logical,intent(out)::hits(0:2)
        integer::i,status
        found=.false.
        lengths=0
        directories=0
        if (radial_cache) then
            do i=0,8
                if (i>=1.and.i<=6.and..not.include_transverse_interaction) cycle
                if (i==7.and..not.include_normal_mass_shift) cycle
                if (i==8.and..not.include_specific_mass_shift) cycle
                status=ci_table_size(i,lengths(i),directories(i))
                if (status/=1) cycle
                found(i)=.true.
                if (i==0) found(i)=directories(i)==maxval(orbital_two_j(:orbital_count))+2
                if (i==1) found(i)=directories(i)==size(first_breit_integral_group_offsets)
                if (i==2) found(i)=directories(i)==size(second_breit_integral_group_offsets)
                if (i>2) found(i)=directories(i)==0
            end do
        end if
        hits=found(:2)
    end subroutine

    subroutine transfer_table(k,writing,keys,values,offsets)
        integer,intent(in)::k,writing
        integer,intent(inout)::keys(:),offsets(:)
        real(real64),intent(inout)::values(:)
        integer::status,i,lo,hi
        status=ci_table_io(k,writing,size(values,kind=int64),size(offsets,kind=int64),keys,values,offsets)
        if (status/=0) error stop "CI radial table transfer"
        if (writing/=0) return
        if (offsets(1)/=1.or.offsets(size(offsets))/=size(keys)+1) error stop "CI radial table bounds"
        if (any(.not.ieee_is_finite(values))) error stop "CI nonfinite radial table"
        do i=2,size(offsets)
            lo=offsets(i-1)
            hi=offsets(i)-1
            if (hi<lo-1.or.hi>size(keys)) error stop "CI unordered radial offsets"
            if (hi>lo) then
                if (any(keys(lo+1:hi)<=keys(lo:hi-1))) error stop "CI unordered integral keys"
            end if
        end do
    end subroutine

    subroutine install_tables(hits,jmax)
        logical,intent(in)::hits(0:2)
        integer,intent(out)::jmax
        jmax=maxval(orbital_two_j(:orbital_count))
        if (hits(0)) then
            allocate(local_slater_integral_indices(lengths(0)),local_slater_integral_values(lengths(0)))
            call transfer_table(0,0,local_slater_integral_indices,local_slater_integral_values, &
                coulomb_integral_offsets_by_rank(:jmax+1))
        end if
        if (hits(1)) then
            allocate(breit_integral_indices_1(lengths(1)),breit_integral_values_1(lengths(1)))
            call transfer_table(1,0,breit_integral_indices_1,breit_integral_values_1,first_breit_integral_group_offsets)
        end if
        if (hits(2)) then
            allocate(breit_integral_indices_2(lengths(2)),breit_integral_values_2(lengths(2)))
            call transfer_table(2,0,breit_integral_indices_2,breit_integral_values_2,second_breit_integral_group_offsets)
        end if
        if (radial_cache) write(error_unit,'(a,3(1x,l1))') "CI radial Slater/Breit1/Breit2 hits",hits
    end subroutine

    subroutine local_table(k,writing,keys,values,used,capacity,first)
        integer,intent(in)::k,writing
        integer,allocatable,intent(inout)::keys(:)
        real(real64),allocatable,intent(inout)::values(:)
        integer,intent(inout)::used,capacity
        logical,intent(inout)::first
        integer::status,dummy(1)
        if (writing==0) then
            if (.not.found(k)) return
            used=int(lengths(k))
            if (used==0) return
            capacity=max(used,2)
            allocate(keys(capacity),values(capacity))
            first=.false.
        end if
        if (used==0) return
        status=ci_table_io(k,writing,int(used,int64),0_int64,keys,values,dummy)
        if (status/=0) error stop "CI local integral table"
        if (any(.not.ieee_is_finite(values(:used))).or.any(keys(2:used)<=keys(:used-1))) error stop "CI local table order"
    end subroutine

    subroutine local_tables(writing)
        integer,intent(in)::writing
        integer::k,n,status,dummy(1)
        if (.not.radial_cache) return
        if (include_normal_mass_shift) call local_table(7,writing,kinetic_integral_indices,kinetic_integral_values, &
            kinetic_integral_count,kinetic_integral_capacity,first_kinetic_integral_lookup)
        if (include_specific_mass_shift) call local_table(8,writing,vinti_integral_indices,vinti_integral_values, &
            vinti_integral_count,vinti_integral_capacity,first_vinti_lookup)
        if (.not.include_transverse_interaction) return
        do k=3,6
            if (writing==0) then
                if (.not.found(k)) cycle
                breit_integral_counts(k)=int(lengths(k))
            end if
            n=breit_integral_counts(k)
            if (n==0) cycle
            associate(table=>cache(k))
                if (writing==0) allocate(table%keys(max(2,n)),table%values(max(2,n)))
                status=ci_table_io(k,writing,int(n,int64),0_int64,table%keys,table%values,dummy)
                if (status/=0) error stop "CI Breit cache transfer"
                if (any(table%keys(2:n)<=table%keys(:n-1)).or.any(.not.ieee_is_finite(table%values(:n)))) &
                    error stop "CI invalid Breit cache"
            end associate
        end do
    end subroutine

    subroutine restore_local()
        call local_tables(0)
        if (radial_cache) write(error_unit,'(a,6(1x,i0))') "CI restored Breit3:6/NMS/Vinti",merge(lengths(3:),0_int64,found(3:))
    end subroutine

    subroutine save_tables()
        integer::jmax
        if (.not.radial_cache) return
        jmax=maxval(orbital_two_j(:orbital_count))
        call transfer_table(0,1,local_slater_integral_indices,local_slater_integral_values, &
            coulomb_integral_offsets_by_rank(:jmax+1))
        if (include_transverse_interaction) then
            call transfer_table(1,1,breit_integral_indices_1,breit_integral_values_1,first_breit_integral_group_offsets)
            call transfer_table(2,1,breit_integral_indices_2,breit_integral_values_2,second_breit_integral_group_offsets)
        end if
        call local_tables(1)
        write(error_unit,'(a,6(1x,i0))') "CI added Breit3:6/NMS/Vinti", &
            int([breit_integral_counts(3:6),kinetic_integral_count,vinti_integral_count],int64) - &
            merge(lengths(3:),0_int64,found(3:))
    end subroutine
end module
