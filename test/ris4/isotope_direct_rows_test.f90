! Check the production iterator against the complete ordered C2 scan.
program isotope_direct_rows_test
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use iso_fortran_env, only: int8, int64
    use mpi_state, only: mpi_init, mpi_finalize, mpi_rank, mpi_process_count, mpi_comm_world, mpi_comm_size, mpi_comm_rank
    use selected_level_indices, only: active_level_count
    use orbital_csf_basis, only: orbital_count, csf_count, orbital_kappa, csf_subshell_occupations
    use csf_coupling_data, only: csf_angular_codes, csf_total_j_slot, csf_parity_slot, csf_angular_code_count
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use isotope_pair_filter, only: screen_isotope_pair, occupation_change, one_body, two_body
    use isotope_group_index, only: group_builder,index_layout
    use isotope_direct_rows, only: direct_rows
    implicit none (type, external)
    type(direct_rows) :: rows
    type(group_builder) :: builder
    type(index_layout) :: layout
    character(1024) :: fixture,expectation
    integer :: csf, first, second, order, mask
    logical :: need_one, need_sms

    character(16) :: method, budget

    call get_command_argument(3,method)
    call get_command_argument(4,budget)
    if (method=="") method="d1"
    if (budget=="") budget="legacy"
    call install_config("isotope","index_method"//nul//trim(method)//nul//"index_budget"//nul//trim(budget)//nul)
    call get_command_argument(1,fixture)
    call get_command_argument(2,expectation)
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,mpi_rank)
    call mpi_comm_size(mpi_comm_world,mpi_process_count)
    active_level_count = 1
    orbital_count = 8
    orbital_kappa(:8) = [-1,-1,-1,-1,1,1,-2,-2]
    csf_count = 180
    allocate(csf_subshell_occupations(orbital_count,csf_count),csf_angular_codes(csf_angular_code_count,csf_count))
    csf_subshell_occupations = 0_int8
    csf_angular_codes = 0_int8
    do csf = 1,csf_count
        ! Interleaved keys, repeated J/parity segments, and equal occupations
        ! at distinct symmetries. Some edges connect only the SMS operator.
        first = 1+mod(csf-1,8)
        second = 1+mod((csf-1)/8,8)
        csf_subshell_occupations(first,csf) = 1
        csf_subshell_occupations(second,csf) = csf_subshell_occupations(second,csf)+1
        csf_angular_codes(csf_total_j_slot,csf) = merge(1_int8,3_int8,mod(csf,5)==0)
        csf_angular_codes(csf_parity_slot,csf) = merge(1_int8,-1_int8,mod(csf,7)==0)
    end do
    call builder%build(.true.,.true.,1_int64)
    if (builder%words /= 0) error stop "insufficient construction budget"
    call builder%build(.true.,.true.,1000000_int64)
    if (builder%words == 0 .or. builder%split_groups == 0 .or. builder%edges <= 16) error stop "index coverage"
    layout = builder%layout(mpi_process_count)
    if (layout%construction < 6*csf_count*4 .or. layout%shared /= builder%words*4) error stop "builder layout"
    if (layout%peak /= max(layout%construction,layout%publish_private+layout%shared+ &
        layout%heap*mpi_process_count)) error stop "overlapping index objects"
    if (fixture /= "") then
        call check_publication()
        call rows%initialize(.true.,.true.,trim(fixture))
        if (rows%indexed() .neqv. (expectation == "active")) error stop "wrong index decision"
        do order = one_body,two_body
            do csf = mpi_rank+1,csf_count,mpi_process_count
                call verify_column(csf,order)
            end do
        end do
        call rows%release()
        if (rows%indexed()) error stop "index survived release"
        call mpi_finalize()
        stop
    end if
    call builder%build(.true.,.true.,builder%peak-1_int64)
    if (builder%words /= 0) error stop "insufficient peak budget"

    call verify_operators()

    ! A single transfer from 1 to 4 has three possible spectator orbitals.
    ! The pair transfer from 1 to 4 needs two deletions from the same shell.
    csf_count = 7
    csf_angular_codes(csf_total_j_slot,:) = 1
    csf_angular_codes(csf_parity_slot,:) = 1
    csf_subshell_occupations(:,1) = [2,1,1,0,0,0,0,0]
    csf_subshell_occupations(:,2) = [1,1,1,1,0,0,0,0]
    csf_subshell_occupations(:,3) = [0,1,1,2,0,0,0,0]
    csf_subshell_occupations(:,4) = [0,0,0,0,1,1,1,1]
    csf_subshell_occupations(:,5) = csf_subshell_occupations(:,1)
    csf_subshell_occupations(:,6) = [2,0,0,0,1,1,0,0]
    csf_subshell_occupations(:,7) = [0,0,0,0,2,0,2,0]
    call builder%build(.true.,.true.,1000000_int64,use_deletions=.true.)
    if (builder%words == 0 .or. builder%deletions /= 27) error stop "two-electron deletion count"
    if (builder%edges /= 6 .or. builder%comparisons /= 6) error stop "distinct SMS candidates"
    call builder%build(.true.,.true.,builder%peak-1_int64,use_deletions=.true.)
    if (builder%words /= 0) error stop "deletion index peak budget"
    call builder%build(.true.,.false.,1000000_int64,use_deletions=.true.)
    if (builder%deletions /= 19 .or. builder%edges /= 2) error stop "one-electron deletion index"
    call verify_operators()

    ! No spectator exists. The original SMS scan still visits every allowed pair.
    csf_count = 4
    csf_subshell_occupations = 0
    do csf = 1,csf_count
        csf_subshell_occupations(csf,csf) = 1
    end do
    call builder%build(.true.,.true.,1000000_int64,use_deletions=.true.)
    if (builder%deletions /= 4 .or. builder%edges /= 6) error stop "single-electron candidates"
    call verify_operators()
    call mpi_finalize()
contains
    subroutine check_publication()
        use mpi_memory_budget, only: open_memory_domain,close_memory_domain,coordinate_memory,memory_request,memory_grant
        use memory_snapshot, only: sample_memory,snapshot,group_identity
        use memory_settings, only: auto_policy
        use isotope_direct_rows, only: publication_request
        use mpi_f08, only: mpi_comm
        type(mpi_comm) :: domain
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: data
        type(group_identity) :: identity
        integer :: report
        integer(int64) :: minimum

        call open_memory_domain(domain,report,auto_policy)
        call sample_memory(data,prefix=trim(fixture),identity=identity)
        request = publication_request(320_int64,10,2)
        if (request%mandatory /= 336 .or. request%shared /= 40) error stop "wrong index charge"
        minimum = request%shared+mpi_process_count*request%mandatory
        data%available = 2*minimum
        data%virtual_size = 0
        data%address_limit = 2*(request%shared+request%mandatory)
        call coordinate_memory(domain,data,identity,request,grant)
        if (.not. grant%job_ready) error stop "shared charge duplicated"
        if (mpi_rank == mpi_process_count-1) data%address_limit = data%address_limit-1
        call coordinate_memory(domain,data,identity,request,grant)
        if (grant%job_ready .or. grant%deficit /= 1) error stop "worker mapping accepted"
        call close_memory_domain(domain)
    end subroutine

    subroutine verify_operators()
        do mask = 1,3
            need_one = btest(mask,0)
            need_sms = btest(mask,1)
            call rows%initialize(need_one,need_sms)
            do order = one_body,two_body
                if (.not. btest(mask,order-1)) cycle
                do csf = mpi_rank+1,csf_count,mpi_process_count
                    call verify_column(csf,order)
                end do
            end do
            call rows%release()
        end do
    end subroutine verify_operators

    subroutine verify_column(column,body_order)
        integer, intent(in) :: column,body_order
        type(occupation_change) :: change
        integer :: expected,actual

        call rows%begin_column(column,csf_count,body_order,.true.)
        do expected = column,csf_count
            if (csf_total_j_code(column) /= csf_total_j_code(expected)) cycle
            if (csf_parity_code(column) /= csf_parity_code(expected)) cycle
            if (.not. screen_isotope_pair(column,expected,body_order,change)) cycle
            if (.not. rows%next(actual)) error stop "missing row"
            if (actual /= expected) error stop "out-of-order or duplicate row"
        end do
        if (rows%next(actual)) error stop "extra row"
    end subroutine
end program isotope_direct_rows_test
