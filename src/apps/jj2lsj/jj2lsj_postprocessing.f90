! Rank the LS components for labels while preserving the coefficient order.
module jj2lsj_postprocessing
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    ! Module interface
    private
    public :: ls_ranking, rank_ls_components, post_worker_count

    ! Derived types
    type :: ls_ranking
        ! Components
        integer, allocatable :: component_order(:)
        real(real64) :: squared_norm = 0.0_real64
    end type ls_ranking
contains
    integer function post_worker_count(level_count) result(worker_count)
        use application_config, only: cfg_flag
!$      use omp_lib, only: omp_get_max_threads
        ! Arguments
        integer, intent(in) :: level_count

        worker_count = 1
        if (level_count<=1) return
        if (cfg_flag("serial").or.cfg_flag("post_serial")) return
        ! Retain the conversion team size for the threadprivate SIXJ caches.
!$      worker_count = omp_get_max_threads()
    end function post_worker_count

    recursive subroutine rank_ls_components(amplitudes, ranking)
        ! Arguments
        real(real64), intent(in) :: amplitudes(:)
        type(ls_ranking), intent(inout) :: ranking

        ! Local declarations
        real(real64), allocatable :: component_weights(:)
        integer, allocatable :: merged_component_order(:)
        integer :: component_count, component_index, merge_run_width, first_merge_index, last_left_index, last_merge_index, &
            left_run_index, right_run_index, output_index
        component_count=size(amplitudes)
        if (allocated(ranking%component_order)) deallocate(ranking%component_order)
        allocate(ranking%component_order(component_count),component_weights(component_count), &
            merged_component_order(component_count))
        ranking%squared_norm=0.0_real64
        do component_index=1,component_count
            if (.not. ieee_is_finite(amplitudes(component_index))) error stop "rank_ls_components: nonfinite LS coefficient"
            component_weights(component_index)=amplitudes(component_index)*amplitudes(component_index)
            ! Match the legacy accumulation in original LS order.
            ranking%squared_norm=ranking%squared_norm+component_weights(component_index)
            ranking%component_order(component_index)=component_index
        end do
        merge_run_width=1
        do while (merge_run_width<component_count)
            first_merge_index=1
            do while (first_merge_index<=component_count)
                last_left_index=first_merge_index+min(merge_run_width,component_count-first_merge_index+1)-1
                last_merge_index=last_left_index+min(merge_run_width,component_count-last_left_index)
                left_run_index=first_merge_index; right_run_index=last_left_index+1
                do output_index=first_merge_index,last_merge_index
                    if (left_run_index>last_left_index) then
                        merged_component_order(output_index)=ranking%component_order(right_run_index); right_run_index= &
                            right_run_index+1
                    else if (right_run_index>last_merge_index) then
                        merged_component_order(output_index)=ranking%component_order(left_run_index); left_run_index= &
                            left_run_index+1
                    else if (component_weights(ranking%component_order(right_run_index))>component_weights &
                        (ranking%component_order(left_run_index))) then
                        merged_component_order(output_index)=ranking%component_order(right_run_index); right_run_index= &
                            right_run_index+1
                    else
                        ! Strict > reproduces insertion-sort ties, including +/-0.
                        merged_component_order(output_index)=ranking%component_order(left_run_index); left_run_index= &
                            left_run_index+1
                    end if
                end do
                if (last_merge_index==component_count) exit
                first_merge_index=last_merge_index+1
            end do
            ranking%component_order=merged_component_order
            if (merge_run_width>component_count/2) exit
            merge_run_width=merge_run_width*2
        end do
    end subroutine rank_ls_components
end module jj2lsj_postprocessing
