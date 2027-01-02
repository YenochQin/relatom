! Independent cold assembly only. Emit summaries, never the contribution stream.
module ci_row_output
    use application_config, only: cfg_flag, cfg_text, config_error
    use rci_prerun_settings, only: prerun_stage
    implicit none (type, external)
    private
    logical, public, protected :: measure_rows = .false.
    public :: select_row_output, complete_row_output
contains
    subroutine select_row_output()
        character(8) :: flag
        integer :: status
        call get_environment_variable("RELATOM_CI_ROW_COUNTS",flag,status=status)
        measure_rows = .false.
        if (status==1) return
        if (status/=0) call config_error("RELATOM_CI_ROW_COUNTS","expected 0 or 1")
        if (flag=="0" .or. flag=="") return
        if (flag/="1") call config_error("RELATOM_CI_ROW_COUNTS","expected 0 or 1")
        measure_rows = .true.
        if (cfg_text("shared_cache","read")/="off" .or. cfg_text("angular_source","auto")/="off") &
            call config_error("RELATOM_CI_ROW_COUNTS","set shared_cache and angular_source to off")
        if (cfg_flag("restart") .or. cfg_flag("zero_first") .or. prerun_stage/=0 .or. &
            len(cfg_text("reuse_matrix"))>0 .or. cfg_flag("save_matrix_source")) &
            call config_error("RELATOM_CI_ROW_COUNTS","requires independent full cold assembly")
    end subroutine

    subroutine complete_row_output(block,rank,ranks)
        use iso_fortran_env, only: error_unit, int64
        use distributed_slater_integrals, only: local_slater_integral_values
        use breit_integral_tables, only: breit_integral_values_1, breit_integral_values_2
        use coulomb_rank_offsets, only: coulomb_integral_offsets_by_rank
        use breit_rank_offsets, only: first_breit_integral_group_offsets, second_breit_integral_group_offsets
        use ci_assembly_counts, only: local_counts
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use angular_screening, only: ci_identity
        use hamiltonian_correction_flags, only: include_specific_mass_shift, include_transverse_interaction
        integer, intent(in) :: block,rank,ranks
        integer(int64) :: tables(6)
        if (.not.measure_rows) return
        ! Full replicated lengths, distinct from local evaluation/miss counts.
        tables = 0
        tables(1) = size(local_slater_integral_values,kind=int64)
        tables(2) = size(coulomb_integral_offsets_by_rank,kind=int64)
        if (include_transverse_interaction) then
            tables(3) = size(breit_integral_values_1,kind=int64)
            tables(4) = size(first_breit_integral_group_offsets,kind=int64)
            tables(5) = size(breit_integral_values_2,kind=int64)
            tables(6) = size(second_breit_integral_group_offsets,kind=int64)
        end if
        write(error_unit,'(a,3(1x,i0),1x,a,1x,6z16.16,*(1x,i0))') "CI_BLOCK_V1",block,rank,ranks, &
            loaded_csf_basis_id,ci_identity,merge(1,0,include_specific_mass_shift), &
            merge(1,0,include_transverse_interaction),local_counts,tables
    end subroutine
end module ci_row_output
