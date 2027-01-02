module ci_cache_io
    use iso_c_binding, only: c_char,c_double,c_int,c_int64_t,c_ptr
    use application_config, only: cfg_text,config_error
    implicit none (type,external)
    private
    public :: cache_budget
    public :: ci_store_begin,ci_store_row,ci_store_get,ci_store_term,ci_store_pair,ci_store_end_row,ci_store_finish
    public :: ci_table_size,ci_table_io,ci_map_identity,ci_discard_map
    public :: ci_cache_pressure,ci_release_block
    public :: ci_catalog_identity,ci_discard_catalog
    public :: ci_batch_commit,ci_stage,ci_range_space
    interface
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
        subroutine ci_map_identity(id) bind(c)
            import c_int64_t
            integer(c_int64_t),intent(out)::id(*)
        end subroutine
        subroutine ci_discard_map() bind(c)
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
end module ci_cache_io
