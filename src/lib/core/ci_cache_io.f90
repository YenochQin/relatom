! C bindings shared by the angular producer and CI. An inactive writer never
! touches the main coefficient buffer or changes its record size.
module ci_cache_io
    use iso_c_binding, only: c_int8_t,c_char,c_double,c_int,c_int64_t,c_null_char,c_ptr
    use application_config, only: cfg_text,cfg_flag,config_error
    implicit none (type,external)
    private
    public :: observe_angular
    public :: order_begin, order_finish, order_event, writing_order, cache_budget, set_angular_startup
    public :: ci_store_begin,ci_store_row,ci_store_get,ci_store_term,ci_store_pair,ci_store_end_row,ci_store_finish
    public :: ci_table_size,ci_table_io,ci_angular_identity,ci_discard_angular
    logical, protected :: writing_order=.false.
    character(:), allocatable :: startup
    public :: ci_cache_pressure,ci_release_block
    public :: ci_catalog_identity,ci_discard_catalog
    public :: ci_batch_commit,ci_stage,ci_range_space
    interface
        subroutine ci_order_bytes(offset,bytes,n) bind(c)
            import c_int64_t,c_int8_t
            integer(c_int64_t),value::offset,n
            integer(c_int8_t),intent(in)::bytes(*)
        end subroutine
        subroutine ci_release_block() bind(c)
        end subroutine
        subroutine ci_cache_pressure(room) bind(c)
            import c_int64_t
            integer(c_int64_t),value::room
        end subroutine
        subroutine ci_batch_commit() bind(c)
        end subroutine
        subroutine ci_stage(phase,rank) bind(c)
            import c_int
            integer(c_int),value::phase,rank
        end subroutine
        integer(c_int) function ci_order_begin(path,root,header,limit,ranks,room) bind(c)
            import c_int,c_char,c_int64_t
            character(c_char), intent(in) :: path(*),root(*),header(*)
            integer(c_int64_t), value :: limit,room
            integer(c_int), value :: ranks
        end function
        integer(c_int) function ci_order_event(block,bra,ket,p,n,v) bind(c)
            import c_int,c_double
            integer(c_int), value :: block,bra,ket,n
            integer(c_int), intent(in) :: p(*)
            real(c_double), value :: v
        end function
        integer(c_int) function ci_order_finish() bind(c)
            import c_int
        end function
        integer(c_int) function ci_store_begin(config,rank,ranks,radix,budget,accuracy,nw,n,kappa,room, &
                matrix_bytes,result_bytes) bind(c)
            import c_int,c_char,c_double,c_int64_t
            character(c_char), intent(in) :: config(*)
            integer(c_int), value :: rank,ranks,radix,nw
            integer(c_int64_t), value :: budget
            real(c_double), value :: accuracy
            integer(c_int),intent(in):: n(*),kappa(*)
            integer(c_int64_t),value::room,matrix_bytes,result_bytes
        end function
        integer(c_int) function ci_store_row(block,bra,n,prefix,shells,matrix,extent,p,count,map) bind(c)
            import c_int,c_ptr
            integer(c_int),intent(in)::shells(*),matrix(*)
            integer(c_int), value :: block,bra,n,prefix,extent
            type(c_ptr), intent(out) :: p,map
            integer(c_int), intent(out) :: count
        end function
        integer(c_int) function ci_range_space(slot,bytes) bind(c)
            import c_int,c_int64_t
            integer(c_int),value::slot
            integer(c_int64_t),value::bytes
        end function
        integer(c_int) function ci_store_get(kind,ket,p) bind(c)
            import c_int,c_ptr
            integer(c_int), value :: kind,ket
            type(c_ptr), intent(out) :: p
        end function
        subroutine ci_store_term(kind,ket,labels,v) bind(c)
            import c_int,c_double
            integer(c_int), value :: kind,ket
            integer(c_int), intent(in) :: labels(*)
            real(c_double), value :: v
        end subroutine
        subroutine ci_store_pair(col,v) bind(c)
            import c_int,c_double
            integer(c_int), value :: col
            real(c_double), value :: v
        end subroutine
        subroutine ci_store_end_row(block,bra) bind(c)
            import c_int
            integer(c_int), value :: block,bra
        end subroutine
        integer(c_int) function ci_store_finish(publish) bind(c)
            import c_int
            integer(c_int), value :: publish
        end function
        subroutine ci_catalog_identity(id) bind(c)
            import c_int64_t
            integer(c_int64_t),intent(out)::id(*)
        end subroutine
        subroutine ci_discard_catalog() bind(c)
        end subroutine
        subroutine ci_angular_identity(id) bind(c)
            import c_int64_t
            integer(c_int64_t),intent(out)::id(*)
        end subroutine
        subroutine ci_discard_angular() bind(c)
        end subroutine
        integer(c_int) function ci_table_size(kind,n,d) bind(c)
            import c_int,c_int64_t
            integer(c_int), value :: kind
            integer(c_int64_t), intent(out) :: n,d
        end function
        integer(c_int) function ci_table_io(kind,writing,n,d,indices,values,dir) bind(c)
            import c_int,c_int64_t
            integer(c_int), value :: kind,writing
            integer(c_int64_t), value :: n,d
            type(*), intent(inout) :: indices(*),values(*),dir(*)
        end function
    end interface
contains
    integer(c_int64_t) function cache_budget() result(limit)
        character(:),allocatable :: text
        integer :: status
        text=cfg_text("shared_cache_max_bytes","0")
        read(text,*,iostat=status) limit
        if (status/=0) call config_error("shared_cache_max_bytes","invalid int64")
    end function

    subroutine set_angular_startup(path)
        character(*),intent(in)::path
        startup=trim(path)
    end subroutine

    subroutine order_begin(path,header,ranks)
        use memory_settings, only: growth_room
        character(*),intent(in)::path,header
        integer,intent(in)::ranks
        character(:),allocatable :: root
        integer(c_int64_t) :: limit
        if (.not.allocated(startup)) startup="."
        root=cfg_text("shared_cache_root")
        if (root=="") then
            root=path(:index(path,"/",back=.true.))//"ci-shared-v1"
        else if (root(1:1)/="/") then
            root=startup//"/"//root
        end if
        limit=0
        if (cfg_flag("write_ci_order")) limit=cache_budget()
        if (cfg_flag("write_ci_order").and.limit==0) write(*,'(a)') "CI order disabled: no write budget"
        writing_order=ci_order_begin(path//c_null_char,root//c_null_char,header,limit,ranks, &
            growth_room(shared_ranks=ranks))==1
    end subroutine

    subroutine order_event(block,bra,ket,p,v)
        integer,intent(in)::block,bra,ket,p(:)
        real(c_double), intent(in)::v
        writing_order=ci_order_event(block,bra,ket,p,size(p),v)==1
    end subroutine

    subroutine observe_angular(offset,bytes)
        integer(c_int64_t),intent(in)::offset
        integer(c_int8_t),intent(in)::bytes(:)
        call ci_order_bytes(offset,bytes,size(bytes,kind=c_int64_t))
    end subroutine

    subroutine order_finish()
        if (ci_order_finish()/=0) write(*,'(a)') "No trusted CI receipt for this angular shard"
        writing_order=.false.
    end subroutine
end module
