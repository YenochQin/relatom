! Synthetic index checks only. No CSF files, SCF iteration or angular generator.
program potential_index_probe
    use iso_fortran_env, only: int64
    use grasp_parameters, only: r=>orbital_index_radix
    use potential_group_index, only: potential_index,configure_potential_index,index_demand,da,ya,xa
    implicit none (type,external)
    integer(int64), parameter :: lookup_b=4_int64*(4+4**2+4**3),bitmap_b=8_int64*3*2
    integer, parameter :: a=2*r+1,b=3*r+2,y=(2*r+1)*r,x=(4*r*r+2*r+1)*r
    integer, parameter :: xmax=((4*r+4)*r+4)*r
    integer :: labels(131),i
    integer(int64) :: bounds(2,31:32,2),cursor
    logical :: required(4),found
    type(potential_index) :: idx

    call configure_potential_index()
    if (index_demand(131_int64,4,2)/=lookup_b+bitmap_b) error stop "incorrect index budget"
    required=[.true.,.false.,.false.,.true.]
    bounds(:,31,1)=[1,65]
    bounds(:,32,1)=[66,128]
    bounds(:,31,2)=[129,128]
    bounds(:,32,2)=[129,131]
    labels(:65)=b
    labels([1,64,65])=a
    labels(66:)=2*(r+1)*(r*r+1)
    labels([66,128,129,131])=4*(r+1)*(r*r+1)
    labels(130)=((r+2)*r+3)*r+4

    call idx%build(labels,bounds,131_int64,required,lookup_b+bitmap_b)
    if (idx%lookup_bytes/=lookup_b .or. idx%bitmap_bytes/=bitmap_b) error stop "exact grant"
    if (any(idx%column(:4)/=[1,0,0,2])) error stop "wrong orbital coverage"
    call check_range(1,1,65,[1,64,65])
    call check_range(1,66,128,[integer ::])
    call check_range(4,66,128,[66,128])
    call check_range(4,129,128,[integer ::])
    call check_range(4,129,131,[129,130,131])
    call check_range(1,129,131,[130])
    call check_range(1,2,63,[integer ::])
    call check_range(1,65,65,[65])

    idx%slots(:4)=0
    call idx%remember(da,4,1)
    call idx%remember(da,4,2)
    if (idx%find(da,4)/=1) error stop "DA must return first match"
    call idx%start_channel(0,[y,y+1,y],[x,x+1,x])
    if (idx%find(ya,y)/=1 .or. idx%find(xa,x)/=1) error stop "wrong diagonal seed"
    call idx%remember(xa,x,8)
    call idx%remember(xa,xmax,10)
    if (idx%find(xa,x)/=1 .or. idx%find(xa,xmax)/=10) error stop "XA alias"
    call idx%start_channel(1,[y,y+1,y],[x,x+1,x])
    if (idx%find(ya,y+1)/=2 .or. idx%find(xa,x+1)/=2) error stop "wrong multipole"
    if (idx%find(xa,xmax+1)/=0 .or. idx%find(da,4)/=1) error stop "stale channel"
    call idx%start_channel(2,[integer ::],[integer ::])
    do i=1,4
        call idx%remember(ya,(i*r+i)*r+2,i)
    end do
    do i=1,4
        if (idx%find(ya,(i*r+i)*r+2)/=i) error stop "YA alias"
    end do

    call idx%build(labels,bounds,131_int64,required,lookup_b)
    if (.not.allocated(idx%slots) .or. allocated(idx%bits) .or. any(idx%column/=0)) error stop "lookup fallback"
    call idx%build(labels,bounds,131_int64,required,bitmap_b)
    if (allocated(idx%slots) .or. .not.allocated(idx%bits)) error stop "bitmap fallback"
    call idx%build(labels,bounds,131_int64,required,0_int64)
    if (allocated(idx%slots) .or. allocated(idx%bits)) error stop "zero grant"
    required=.not.required
    call idx%build(labels,bounds,131_int64,required,lookup_b+bitmap_b)
    if (any(idx%column(:4)/=[0,1,2,0])) error stop "stale coverage"
    call idx%clear()
    if (allocated(idx%bits) .or. allocated(idx%slots) .or. idx%entries/=0) error stop "stale allocation"
contains
    subroutine check_range(orbital,first,last,expected)
        integer, intent(in) :: orbital,first,last,expected(:)
        integer :: j
        cursor=first-1
        do j=1,size(expected)
            found=idx%next_match(idx%column(orbital),cursor,int(last,int64))
            if (.not.found .or. cursor/=expected(j)) error stop "missed bitmap entry"
        end do
        found=idx%next_match(idx%column(orbital),cursor,int(last,int64))
        if (found) error stop "bitmap crossed range boundary"
    end subroutine
end program potential_index_probe
