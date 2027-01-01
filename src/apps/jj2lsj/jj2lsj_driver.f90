submodule (jj2lsj_conversion) jj2lsj_driver
    use iso_fortran_env, only: output_unit
    use csf_basis_blocks, only: basis_block_count
    use jj2lsj_unique_labels, only: assign_unique_lsj_labels
    implicit none (type, external)
contains
    module procedure run_ls_coupling_conversion
        type(conversion_job) :: job
        integer :: block,slot,component,workers,position
        character(164) :: label

        call initialize_conversion(job)
        do block=1,basis_block_count
            if (job%counts(block)==0) cycle
            job%block = block
            call screen_block(job)
            write(output_unit,*) "The program generates a list of CSFs in LS-coupling"
            call build_ls_basis(job%retained)
            call require_ls_rows(job)
            if (job%write_list==1) call write_ls_csf_list(ls_csf_output_unit,asf_set_ls%csf_set_ls,job%wrote_first)
            call prepare_levels(job)
            do slot=1,job%counts(block)
                job%slot = slot
                job%level = job%levels(block,slot)
                call rank_jj(job)
                call report_level(job)
                if (slot==1) then
                    call transform_block(job)
                    workers = post_worker_count(job%counts(block))
!$omp parallel do default(none) schedule(static) num_threads(workers) if(workers>1) &
!$omp shared(job,block,asf_set_ls) private(position)
                    do position=1,job%counts(block)
                        call rank_ls_components(asf_set_ls%asf(job%levels(block,position))%eigenvector,job%rankings(position))
                    end do
!$omp end parallel do
                end if
                call report_jj(job)
                call gather_ls(job)
                call select_labels(job)
                call report_ls(job)
                call start_labels(job)
                do component=1,job%reported
                    call pack_ls_csf_label(asf_set_ls%csf_set_ls,job%order(component),label)
                    call write_component(job,component,label)
                end do
                call write_expansion(job)
            end do
            call release_block(job)
        end do
        if (ls_csf_output_unit/=-1) call close_output(ls_csf_output_unit,"JJ2LSJ ls csf output unit")
        ls_csf_output_unit = -1
        call release_mixing_blocks()
        if (job%write_unique==1) then
            call assign_unique_lsj_labels(lsj_label_unit,unique_summary_unit,unique_label_unit)
        end if
        if (job%write_expansion==1) write(ls_expansion_unit,"(A)") "**"
        call close_conversion(job)
        call job%run%finish_conversion()
    end procedure run_ls_coupling_conversion
end submodule jj2lsj_driver
