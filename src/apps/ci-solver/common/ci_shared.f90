! Cold-run sources only. The ordinary restart and Davidson readers do not
! know about these files. Snapshot handles are retained through validation.
module ci_shared
    use iso_c_binding, only: c_double,c_int,c_ptr,c_f_pointer,c_null_char
    use iso_fortran_env, only: real64,int64,compiler_version,compiler_options,error_unit
    use ci_cache_io
    use application_config, only: cfg_text,config_error
    use input_error_handling, only: fail_file_io
    implicit none (type,external)
    private
    public :: suppress_shared_terms
    public :: discard_catalog,refresh_workspace
    public :: start_shared, validate_shared, publish_shared, open_shared_row, fetch_terms
    public :: ci_store_term, ci_store_pair, ci_store_end_row
    type, bind(c), public :: cached_term
        integer(c_int) :: labels(6)
        real(c_double) :: weight
    end type
    type, bind(c), public :: cached_action
        real(c_double) :: value
        integer(c_int) :: column,pad
    end type
    logical, public, protected :: shared_rows=.false., write_pairs=.false., &
        read_terms=.false.,write_terms=.false., radial_cache=.false., indexed_column=.false., import_scalar=.false.
    integer, public, protected :: source_mode=0
    logical:: suppressed=.false.
    integer(int64), public :: skipped_pairs=0, direct_pairs=0, generated(3)=0, singleton_v=0
contains
    ! Reuse the solver layout and the Plan 0024 per-rank headroom decision.
    ! The restart bound includes all ranks sharing the mount. An overflow
    ! disables optional publication without changing the solver's dimensions.
    subroutine shared_limits(ranks,room,matrix_bytes,result_bytes)
        use memory_settings, only: growth_room
        use memory_budget, only: checked_add, checked_product, remaining, mib
        use solver_memory, only: ci_assembly_plan, solver_requirements
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block,symmetry_block_count
        use orbital_csf_basis, only: orbital_count
        integer,intent(in)::ranks
        integer(int64),intent(out)::room,matrix_bytes,result_bytes
        integer(int64)::mandatory,n,levels,block_bytes
        integer::i
        type(solver_requirements)::plan
        mandatory=0
        matrix_bytes=mib*ranks
        result_bytes=mib
        do i=1,symmetry_block_count
            n=csf_counts_by_block(i)
            levels=eigenvector_counts_by_block(i)
            plan=ci_assembly_plan(int(n),int(levels),orbital_count,ranks>1)
            block_bytes=checked_add(plan%peak(),plan%shared)
            if (block_bytes<0) block_bytes=huge(mandatory)
            mandatory=max(mandatory,block_bytes)
            ! Header per shard, one shift and count per row, full lower triangle.
            block_bytes=checked_add(16_int64*ranks+12*n,checked_product(6*n,n+1))
            matrix_bytes=checked_add(matrix_bytes,block_bytes)
            block_bytes=checked_add(4096_int64,checked_product(8*n+1024,levels))
            result_bytes=checked_add(result_bytes,block_bytes)
        end do
        room=remaining(growth_room(shared_ranks=ranks),mandatory)
    end subroutine

    subroutine refresh_workspace(ranks)
        use memory_settings, only: growth_room
        integer,intent(in)::ranks
        if (source_mode/=0) call ci_cache_pressure(growth_room(pressure=.true.,shared_ranks=ranks))
    end subroutine

    subroutine start_shared(startup,scratch,conf,rank,ranks,restart)
        use ieee_arithmetic, only: ieee_get_rounding_mode,ieee_round_type,ieee_nearest,operator(==)
        use rci_restart_records, only: restart_header_path
        use rci_prerun_settings, only: prerun_stage
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use atomic_calculation_state, only: working_tolerance
        use grasp_parameters, only: orbital_index_radix
        use orbital_csf_basis, only: orbital_principal_n,orbital_kappa,orbital_count
        character(*),intent(in)::startup,scratch,conf
        integer,intent(in)::rank,ranks
        logical,intent(in)::restart
        character(:),allocatable :: source,policy,parts,text,mapping
        character,parameter:: nl=achar(10)
        type(ieee_round_type) :: rounding
        integer(int64)::limit,room,matrix_bytes,result_bytes

        if (restart.or.use_first_order_csf_perturbation.or.prerun_stage/=0) return
        policy=cfg_text("shared_cache","read")
        source=cfg_text("angular_source","auto")
        parts=cfg_text("shared_cache_parts","pairs")
        limit=cache_budget()
        mapping=cfg_text("angular_map")
        if (len(mapping)==0.and.source/="off") mapping=cfg_text("reuse_matrix")
        ! A row assembled from a different matrix cannot certify complete
        ! angular coverage. Such runs may read validated sources only.
        if (len(cfg_text("reuse_matrix"))>0.and.parts/="radial") limit=0
        if (policy=="off".and.source=="off") return
        call ieee_get_rounding_mode(rounding)
        if (.not.(rounding==ieee_nearest)) call config_error("shared_cache","requires nearest rounding")
        text=restart_header_path()//nl//trim(startup)//nl//trim(scratch)//nl//trim(conf)//nl//source//nl// &
            cfg_text("angular_source_path")//nl//policy//nl//parts//nl//cfg_text("shared_cache_root")//nl// &
            mapping//nl//compiler_version()//" "//compiler_options()
        call shared_limits(ranks,room,matrix_bytes,result_bytes)
        source_mode=ci_store_begin(text//c_null_char,rank,ranks,orbital_index_radix,limit,working_tolerance, &
            orbital_count,orbital_principal_n,orbital_kappa,room,matrix_bytes,result_bytes)
        if (source_mode<0) call config_error("angular_source","cannot establish verified CI sources")
        write_pairs=btest(source_mode,2)
        read_terms=btest(source_mode,0).or.btest(source_mode,3)
        write_terms=btest(source_mode,4)
        radial_cache=btest(source_mode,5)
        shared_rows=iand(source_mode,95)/=0
    end subroutine

    subroutine discard_catalog()
        call ci_discard_catalog()
        source_mode=iand(source_mode,1)
        write_pairs=.false.
        write_terms=.false.
        radial_cache=.false.
        read_terms=source_mode==1
        shared_rows=read_terms
    end subroutine

    subroutine open_shared_row(block,bra,n,prefix,actions,pair_map,matrix)
        use breit_core_occupations, only: breit_core_orbital_occupations
        use iso_c_binding, only: c_associated
        integer,intent(in)::block,bra,n,prefix
        type(cached_action),pointer,intent(out)::actions(:)
        integer(c_int),pointer,intent(out)::pair_map(:)
        integer(c_int),optional,contiguous,intent(in)::matrix(:)
        type(c_ptr)::p,mapping
        integer::status,count
        suppressed=.false.
        nullify(actions,pair_map)
        if (.not.shared_rows) return
        if (present(matrix)) then
            status=ci_store_row(block,bra,n,prefix,breit_core_orbital_occupations,matrix,n,p,count,mapping)
        else
            status=ci_store_row(block,bra,n,prefix,breit_core_orbital_occupations,[0],0,p,count,mapping)
        end if
        if (status<0) call fail_file_io("CI shared row",1,"Invalid or changed source",block)
        import_scalar=btest(status,0)
        indexed_column=btest(status,1)
        ! Rust owns these read-only views until the next row. A null view
        ! means no proof, never a fully screened row.
        if (c_associated(mapping)) call c_f_pointer(mapping,pair_map,[n])
        if (count>0) then
            if (count>bra) call fail_file_io("CI invariant row",1,"Invalid coverage",block)
            call c_f_pointer(p,actions,[count])
            if (actions(count)%column/=-bra) call fail_file_io("CI invariant row",1,"Missing diagonal exception",block)
        end if
    end subroutine

    subroutine suppress_shared_terms()
        suppressed=.true.
        import_scalar=.false.
        indexed_column=.false.
    end subroutine

    integer function fetch_terms(kind,ket,terms) result(n)
        integer,intent(in)::kind,ket
        type(cached_term),pointer,intent(out)::terms(:)
        type(c_ptr)::p
        nullify(terms)
        n=-2
        if (.not.read_terms.or.suppressed) return
        n=ci_store_get(kind,ket,p)
        if (n==-1) call fail_file_io("CI angular records",1,"Invalid cache")
        if (n>0) call c_f_pointer(p,terms,[n])
    end function

    subroutine validate_shared()
        if (source_mode==0) return
        if (ci_store_finish(0)/=0) call fail_file_io("CI source validation",1,"Aborting publication")
        write(error_unit,'(a,i0)') "CI singleton V=",singleton_v
        write(error_unit,'(a,5(1x,i0))') "CI_WORK direct/invariant/T/V/Breit",direct_pairs,skipped_pairs,generated
    end subroutine

    subroutine publish_shared()
        if (source_mode==0) return
        if (ci_store_finish(1)/=0) write(error_unit,'(a)') "Optional CI cache publication failed"
    end subroutine
end module
