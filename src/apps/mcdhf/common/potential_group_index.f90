module potential_group_index
    use iso_fortran_env, only: int64
    use grasp_parameters, only: max_orbitals
    use input_error_handling, only: fail_file_io
    use potential_index_data, only: potential_table, bitmap_size, lookup_size, configure_potential_index, &
        index_demand, index_mode, da, ya, xa
    implicit none (type,external)
    private
    public :: configure_potential_index, index_demand, index_mode, da, ya, xa
    type, public, extends(potential_table) :: potential_index
    contains
        procedure :: build
    end type
contains
    ! The table already exists. Allocate the small coefficient lookup first.
    ! A refused or failed optional allocation always leaves a usable scan path.
    subroutine build(self,labels,bounds,stored,required,available)
        class(potential_index), intent(inout) :: self
        integer, intent(in) :: labels(:)
        integer(int64), intent(in) :: bounds(:,31:,:),stored,available
        logical, intent(in) :: required(:)
        integer :: status
        integer(int64) :: bytes
        call self%clear()
        self%n=size(required)
        if (index_mode=="scan" .or. stored==0) return
        if (self%n<1 .or. self%n>max_orbitals .or. stored<0 .or. stored>size(labels,kind=int64)) &
            call fail_file_io("Potential index",0,"Invalid table size or orbital count")
        if (index_mode=="lookup" .or. index_mode=="both") then
            bytes=lookup_size(self%n)
            if (bytes<=available) then
                allocate(self%slots(bytes/4),stat=status)
                if (status==0) self%lookup_bytes=bytes
            end if
        end if
        if (index_mode/="bitmap" .and. index_mode/="both") return
        bytes=bitmap_size(stored,count(required))
        if (bytes<=0 .or. bytes>available-self%lookup_bytes) return
        allocate(self%bits((stored-1)/64+1,count(required)),stat=status)
        if (status/=0) return
        call self%index_groups(labels,bounds,stored,required)
    end subroutine
end module potential_group_index
