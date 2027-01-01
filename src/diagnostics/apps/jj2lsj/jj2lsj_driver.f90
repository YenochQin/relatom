submodule (jj2lsj_conversion) jj2lsj_driver
    use iso_fortran_env, only: output_unit
    use csf_basis_blocks, only: basis_block_count
    use jj2lsj_unique_labels, only: assign_unique_lsj_labels
    use jj2lsj_profile, only: profile_finish,profile_emit,profile_time,profile_file_size,opened_path
    implicit none (type, external)
contains
    module procedure run_ls_coupling_conversion
        type(conversion_job) :: job
        integer :: block,slot,component,workers,position
        character(164) :: label
        real(real64) :: started,format_start,format_seconds,ranking_start
        real(real64), allocatable :: ranking_seconds(:)

        call initialize_conversion(job)
        do block=1,basis_block_count
            if (job%counts(block)==0) cycle
            job%block = block
            started = profile_time()
            call screen_block(job)
            call profile_emit("screen",started,block,items=size(job%retained))
            started = profile_time()
            write(output_unit,*) "The program generates a list of CSFs in LS-coupling"
            call build_ls_basis(job%retained)
            call profile_emit("ls_basis",started,block,items=asf_set_ls%csf_set_ls%ls_csf_count)
            call require_ls_rows(job)
            started = profile_time()
            if (job%write_list==1) call write_ls_csf_list(ls_csf_output_unit,asf_set_ls%csf_set_ls,job%wrote_first)
            call profile_emit("csf_write",started,block)
            started = profile_time()
            call prepare_levels(job)
            call profile_emit("workspace",started,block)
            do slot=1,job%counts(block)
                job%slot = slot
                job%level = job%levels(block,slot)
                started = profile_time()
                call rank_jj(job)
                call profile_emit("jj_rank",started,block,job%level)
                call report_level(job)
                if (slot==1) then
                    started = profile_time()
                    call transform_block(job)
                    call profile_emit("transform",started,block)
                    workers = post_worker_count(job%counts(block))
                    allocate(ranking_seconds(job%counts(block)))
                    started = profile_time()
!$omp parallel do default(none) schedule(static) num_threads(workers) if(workers>1) &
!$omp shared(job,block,asf_set_ls,ranking_seconds) private(position,ranking_start)
                    do position=1,job%counts(block)
                        ranking_start = profile_time()
                        call rank_ls_components(asf_set_ls%asf(job%levels(block,position))%eigenvector,job%rankings(position))
                        ranking_seconds(position) = profile_time()-ranking_start
                    end do
!$omp end parallel do
                    call profile_emit("ls_rank_wall",started,block,items=workers)
                    do position=1,job%counts(block)
                        call profile_emit("ls_rank_asf",started,block,job%levels(block,position), &
                            job%count,elapsed=ranking_seconds(position))
                    end do
                    deallocate(ranking_seconds)
                end if
                started = profile_time()
                call report_jj(job)
                call profile_emit("jj_stdout",started,block,job%level)
                started = profile_time()
                call gather_ls(job)
                call profile_emit("ls_rank_gather",started,block,job%level,job%count)
                started = profile_time()
                call select_labels(job)
                call profile_emit("candidate_select",started,block,job%level,job%reported)
                started = profile_time()
                call report_ls(job)
                call profile_emit("ls_stdout",started,block,job%level)
                started = profile_time()
                format_seconds = 0.0_real64
                call start_labels(job)
                do component=1,job%reported
                    format_start = profile_time()
                    call pack_ls_csf_label(asf_set_ls%csf_set_ls,job%order(component),label)
                    format_seconds = format_seconds+(profile_time()-format_start)
                    call write_component(job,component,label)
                end do
                call profile_emit("label_format",started,block,job%level,job%reported,elapsed=format_seconds)
                call profile_emit("label_write",started,block,job%level,elapsed=profile_time()-started-format_seconds)
                started = profile_time()
                call write_expansion(job)
                call profile_emit("vector_write",started,block,job%level)
            end do
            started = profile_time()
            call release_block(job)
            call profile_emit("release",started,block)
        end do
        if (job%write_list==1) call profile_file_size("csf_bytes",ls_csf_output_unit)
        if (ls_csf_output_unit/=-1) call close_output(ls_csf_output_unit,"JJ2LSJ ls csf output unit")
        ls_csf_output_unit = -1
        started = profile_time()
        call release_mixing_blocks()
        call profile_emit("mix_release",started)
        if (job%write_unique==1) then
            started = profile_time()
            call assign_unique_lsj_labels(lsj_label_unit,unique_summary_unit,unique_label_unit)
            call profile_emit("unique_total",started)
            call profile_file_size("unique_summary_bytes",unique_summary_unit)
            call profile_file_size("unique_label_bytes",unique_label_unit)
        end if
        call profile_file_size("label_bytes",lsj_label_unit)
        if (job%write_expansion==1) write(ls_expansion_unit,"(A)") "**"
        if (job%write_expansion==1) call profile_file_size("vector_bytes",ls_expansion_unit)
        call close_conversion(job)
        call profile_finish()
        call job%run%finish_conversion()
        call job%run%report%output("Profile",opened_path)
    end procedure run_ls_coupling_conversion
end submodule jj2lsj_driver
