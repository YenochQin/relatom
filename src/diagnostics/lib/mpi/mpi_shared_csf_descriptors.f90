module mpi_shared_csf_descriptors
    use iso_fortran_env, only: int64
    use memory_ledger, only: memory_object
    use mpi_csf_storage, only: csf_storage, csf_layout, prepare_pool, allocate_bytes, map_pool, &
        select_default, publish_pool, release_pool, local_csf_ranks
    implicit none (type, external)
    private
    public :: allocate_shared_csf, publish_shared_csf, release_shared_csf, resident_csf_bytes, local_csf_ranks

    type, public, extends(csf_storage) :: shared_csf_pool
        type(memory_object) :: storage
    contains
        procedure :: allocate => allocate_pool
        procedure :: publish => publish_observed
        procedure :: release => release_observed
    end type

    type(shared_csf_pool), asynchronous :: default_pool
contains
    integer(int64) function resident_csf_bytes() result(bytes)
        bytes = default_pool%bytes()
    end function

    subroutine allocate_shared_csf(csf_count,occupation_only,block)
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only
        integer, optional, intent(in) :: block
        type(csf_layout) :: layout
        call prepare_pool(default_pool,csf_count,occupation_only,layout)
        call acquire_pool(default_pool,layout,block)
        call select_default(default_pool,layout)
    end subroutine

    subroutine publish_shared_csf()
        call default_pool%publish()
    end subroutine publish_shared_csf

    subroutine release_shared_csf()
        call default_pool%release()
    end subroutine release_shared_csf

    subroutine allocate_pool(pool,csf_count,occupation_only,block)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only
        integer, optional, intent(in) :: block
        type(csf_layout) :: layout
        call prepare_pool(pool,csf_count,occupation_only,layout)
        call acquire_pool(pool,layout,block)
    end subroutine

    subroutine acquire_pool(pool,layout,block)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        type(csf_layout), intent(in) :: layout
        integer, optional, intent(in) :: block
        integer :: current,status
        current = 0
        if (present(block)) current = block
        call pool%storage%request('csf',layout%world_rank,current,int(layout%total_bytes,int64), &
            local_rank=layout%shared_domain_rank)
        call allocate_bytes(pool,layout,status)
        call pool%storage%acquire(status,promised=int(layout%total_bytes,int64))
        call map_pool(pool,layout,status)
    end subroutine

    subroutine publish_observed(pool)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        call publish_pool(pool)
        call pool%storage%touch()
    end subroutine

    subroutine release_observed(pool)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        if (pool%csf_count == 0) return
        call release_pool(pool)
        call pool%storage%release()
    end subroutine
end module mpi_shared_csf_descriptors
