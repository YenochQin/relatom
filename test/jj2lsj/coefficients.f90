! Exercise the real parser, LS basis generator and transformation, then expose
! every signed double for bitwise comparison, including the zero truncated tail.
program coefficients
    use application_config, only: install_config
    use config_file, only: read_toml
    use mixing_checks, only: check_mixing, check_large_layout
    use jj2lsj_report, only: conversion_run
    use jj2lsj_conversion, only: transform_asf_to_ls, asf_set_ls, max_symmetry_blocks, release_ls_expansion, &
        & coefficient_threshold, collect_retained_csfs, allocate_ls_vectors, &
        & read_ls_conversion_options, build_ls_basis, max_selected_levels
    use orbital_csf_basis, only: csf_count, orbital_count
    use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code
    use selected_level_indices, only: active_level_count
    use csf_basis_blocks, only: basis_block_count
    use read_mixing_blocks_interface, only: mixing_blocks, release_mixing_blocks
    use log_factorial_table, only: initialize_log_factorial_table
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use, intrinsic :: iso_fortran_env, only: real64, int64
    implicit none (type, external)
    type(conversion_run) :: run
    character(32) :: option
    character(:), allocatable :: input
    integer :: status, prepared_terms
    integer(int64) :: table_limit, nine_j_limit
    integer :: coefficient_output_unit, key_unit, orbital
    integer :: counts(max_symmetry_blocks), vector_count
    integer, allocatable :: levels(:,:)
    integer :: block, first, last, lev, level, i, outc, outj, unique
    integer, allocatable :: mask(:), retained_csfs(:)
    real(real64) :: threshold, weight

    call get_command_argument(1, option)
    table_limit = huge(0_int64)
    nine_j_limit = huge(0_int64)
    if (option == "--direct-nine-j") nine_j_limit = 0
    if (option == "--all-columns" .or. option == "--direct-first") table_limit = 0
    if (option == "--small-budget") table_limit = 65536_int64
    call read_toml("relatom.toml", "jj2lsj", .false., input, status)
    if (status/=0) error stop "Cannot read coefficient fixture"
    call install_config("jj2lsj", input)
    call initialize_physical_constants
    call initialize_log_factorial_table
    call read_nucleus_data("nucleus.nml")
    allocate(levels(max_symmetry_blocks,max_selected_levels))
    if (option == "--check-mixing") call release_and_check()
    call read_ls_conversion_options(threshold,levels,counts,outc,outj,unique,run)
    if (option == "--check-mixing") then
        call check_large_layout()
        call check_mixing()
    end if
    allocate(mask(csf_count))
    open(newunit=coefficient_output_unit,file="coefficients.raw",status="replace",access="stream",form="unformatted")
    if (option == "--shell-keys") open(newunit=key_unit,file="shell.keys",status="replace",action="write")
    do block = 1,basis_block_count
        first = mixing_blocks(block)%first_csf
        last = mixing_blocks(block)%last_csf
        if (counts(block) == 0) cycle
        ! The position parser sorts its input. Exercise the kernel with the opposite order too.
        if (option == "--reverse") levels(block,1:counts(block)) = levels(block,counts(block):1:-1)
        mask = 0
        do i = first,last
            weight = 0.0_real64
            do lev = 1,counts(block)
                level = levels(block,lev)
                weight = weight+abs(mixing_blocks(block)%values(i,level))
            end do
            if (abs(weight) >= abs(coefficient_threshold)) mask(i) = 1
        end do
        call collect_retained_csfs(first, mask(first:last), retained_csfs)
        if (size(retained_csfs) /= count(mask == 1)) error stop "Wrong retained count"
        if (any(retained_csfs /= pack([(i, i=first,last)], mask(first:last) == 1))) error stop "Wrong retained indices"
        if (option == "--all-columns") then
            call build_ls_basis(retained_csfs, 0_int64)
        else
            call build_ls_basis(retained_csfs)
        end if
        if (option == "--shell-keys") then
            ! Match complementary jj columns by (occupation, seniority, 2J) for each partner.
            if (orbital_count /= 2 .or. asf_set_ls%csf_set_ls%shell_count /= 1) &
                error stop "Expected one LS shell with two jj partners"
            do i = first,last
                write(key_unit,"(8(i0,1x))") block, i-first+1, (csf_occupation(orbital,i), &
                    csf_subshell_quantum_code(1,orbital,i), csf_subshell_quantum_code(3,orbital,i)-1, orbital=1,2)
            end do
            do i = 1,asf_set_ls%csf_set_ls%ls_csf_count
                associate (row => asf_set_ls%csf_set_ls%csf(i))
                    write(key_unit,"(7(i0,1x))") block, i, row%two_j, row%w(1), row%seniority(1), &
                        row%shell_two_l(1), row%shell_two_s(1)
                end associate
            end do
        end if
        call allocate_ls_vectors(asf_set_ls, active_level_count, levels(block,1:counts(block)))
        if (size(asf_set_ls%asf) /= active_level_count .or. asf_set_ls%asf_count /= counts(block)) &
            error stop "Wrong global or selected ASF count"
        vector_count = 0
        do i = 1, active_level_count
            if (associated(asf_set_ls%asf(i)%eigenvector)) vector_count = vector_count+1
        end do
        if (vector_count /= counts(block)) error stop "Unexpected LS vector count"
        do lev = 1, counts(block)
            level = levels(block,lev)
            if (.not.associated(asf_set_ls%asf(level)%eigenvector)) error stop "Missing selected LS vector"
        end do
        call transform_asf_to_ls(first,retained_csfs,counts(block),block,levels,run%row_threads, &
            table_limit,prepared_terms,nine_j_limit)
        write(*,"(a,i0)") "Prepared first-shell terms: ", prepared_terms
        write(coefficient_output_unit) block, counts(block), asf_set_LS%csf_set_LS%ls_csf_count
        do lev = 1,counts(block)
            write(coefficient_output_unit) asf_set_LS%asf(levels(block,lev))%eigenvector
        end do
        call release_ls_expansion(asf_set_LS)
        deallocate(retained_csfs)
    end do
    call release_and_check()
    if (option == "--check-mixing") call release_and_check()
    close(coefficient_output_unit)
    if (option == "--shell-keys") close(key_unit)
    print *, "Coefficient dump complete"
contains
    subroutine release_and_check()
        integer :: b

        call release_mixing_blocks()
        do b = 1,size(mixing_blocks)
            if (associated(mixing_blocks(b)%values)) error stop "Dangling mixing block view"
        end do
    end subroutine
end program coefficients
