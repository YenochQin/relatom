! Substitute only the input adapter in this test executable. The V3 reader
! and mixing reader validate the actual two-block fixture before injection.
module jj2lsj_input
    implicit none (type, external)
    private
    public :: read_conversion_basis
contains
    subroutine read_conversion_basis(name,kind)
        ! Module dependencies
        use csf_full_basis_reader, only: load_csf_basis
        use csf_pair_angular_state, only: core_orbital_count
        use csf_coupling_data, only: csf_angular_codes, csf_total_j_slot
        use read_mixing_blocks_interface, only: read_mixing_blocks
        use jj2lsj_profile, only: profile_open

        ! Arguments and local declarations
        character(*), intent(in) :: name
        integer, intent(in) :: kind
        integer :: status

        call load_csf_basis(name,core_orbital_count,status)
        if (status /= 0) error stop "Cannot load f5s fixture"
        call read_mixing_blocks(name,kind)
        call profile_open("rows.csv")
        ! Replace J=3 with J=20, outside the entire 4f5 5s LS basis.
        if (csf_angular_codes(csf_total_j_slot,2) /= 7) error stop "Unexpected second block"
        csf_angular_codes(csf_total_j_slot,2) = 41
    end subroutine
end module jj2lsj_input

program zero_rows
    ! Module dependencies
    use application_config, only: load_config
    use jj2lsj_conversion, only: run_ls_coupling_conversion, read_ls_conversion_options, &
        max_symmetry_blocks, max_selected_levels, build_ls_basis, asf_set_ls, release_ls_expansion, transform_asf_to_ls
    use jj2lsj_report, only: conversion_run
    use jj2lsj_profile, only: profile_start, profile_finish, profile_emit, profile_time
    use log_factorial_table, only: initialize_log_factorial_table
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use iso_fortran_env, only: real64
    implicit none (type, external)

    ! Local declarations
    type(conversion_run) :: run
    character(16) :: mode
    integer, allocatable :: levels(:,:)
    integer :: counts(max_symmetry_blocks), list, expansion, unique
    real(real64) :: threshold

    call get_environment_variable("TEST_MODE",mode)
    call load_config("jj2lsj")
    call profile_start()
    call initialize_physical_constants
    call initialize_log_factorial_table
    call read_nucleus_data("nucleus.nml")
    if (mode == "kernel") then
        allocate(levels(max_symmetry_blocks,max_selected_levels))
        call read_ls_conversion_options(threshold,levels,counts,list,expansion,unique,run)
        call build_ls_basis([2])
        if (asf_set_ls%csf_set_ls%ls_csf_count /= 0) error stop "Expected empty LS basis"
        call transform_asf_to_ls(2,[2],counts(2),2,levels,run%row_threads)
        call release_ls_expansion(asf_set_ls)
        call profile_emit("empty_done",profile_time())
        call build_ls_basis([1])
        if (asf_set_ls%csf_set_ls%ls_csf_count <= 0) error stop "Expected valid LS basis"
        call release_ls_expansion(asf_set_ls)
        call profile_finish()
    else
        call run_ls_coupling_conversion()
    end if
    print '(a)', "Probe completed"
end program zero_rows
