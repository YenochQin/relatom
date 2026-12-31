module mpi_shared_csf_descriptors
    use mpi_csf_storage, only: csf_storage, csf_layout, prepare_pool, allocate_bytes, map_pool, &
        select_default, publish_pool, release_pool, local_csf_ranks
    implicit none (type, external)
    private
    public :: allocate_shared_csf, publish_shared_csf, release_shared_csf, local_csf_ranks
    type, public, extends(csf_storage) :: shared_csf_pool
    contains
        procedure :: allocate => allocate_pool
    end type
    type(shared_csf_pool), asynchronous :: default_pool
contains
    subroutine allocate_shared_csf(csf_count,occupation_only)
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only
        type(csf_layout) :: layout
        call prepare_pool(default_pool,csf_count,occupation_only,layout)
        call acquire(default_pool,layout)
        call select_default(default_pool,layout)
    end subroutine

    subroutine allocate_pool(pool,csf_count,occupation_only)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only
        type(csf_layout) :: layout
        call prepare_pool(pool,csf_count,occupation_only,layout)
        call acquire(pool,layout)
    end subroutine

    subroutine acquire(pool,layout)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        type(csf_layout), intent(in) :: layout
        integer :: status
        call allocate_bytes(pool,layout,status)
        call map_pool(pool,layout,status)
    end subroutine

    subroutine publish_shared_csf()
        call publish_pool(default_pool)
    end subroutine

    subroutine release_shared_csf()
        call release_pool(default_pool)
    end subroutine
end module mpi_shared_csf_descriptors
