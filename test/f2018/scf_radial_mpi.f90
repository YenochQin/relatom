! Only synthetic rank-local tables and error flags. No atomic solver.
program scf_radial_mpi
    use iso_fortran_env, only: real64
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_rank, mpi_comm_size, mpi_rank, mpi_process_count
    use scf_policy, only: configure_scf_policy, choice_length, policy_defaults, damping_policy
    use mpi_radial_status, only: agree_radial_issue,check_phase_codes
    use radial_status, only: radial_issue
    use mpi_origin_partners, only: gather_origin_partners
    use potential_coefficient_storage, only: reserve_potential_coefficients
    implicit none (type, external)
    type(radial_issue) :: issue
    integer :: example, invalid, direct_coefficient_count, direct_coefficient_capacity
    integer, allocatable :: direct_orbital_indices(:)
    real(real64), allocatable :: direct_coefficients(:)
    character(choice_length) :: settings(size(policy_defaults))

    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,mpi_rank)
    call mpi_comm_size(mpi_comm_world,mpi_process_count)
    if (mpi_process_count/=2) error stop "requires two ranks"
    if (damping_policy/="adaptive") error stop "MPI default damping"
    settings = policy_defaults
    settings(2) = "relative"
    call configure_scf_policy(settings,invalid)
    if (invalid/=0.or.damping_policy/="relative") error stop "MPI relative control"
    call configure_scf_policy(policy_defaults,invalid)
    if (invalid/=0.or.damping_policy/="adaptive") error stop "MPI default reset"
    call agree_radial_issue(issue)
    if (issue%stage/="") error stop "spurious failure"
    if (mpi_rank==1) issue = radial_issue("sourced_inward","large_pivot",23,7)
    call agree_radial_issue(issue)
    if (issue%rank/=1.or.issue%point/=23.or.issue%orbital/=7.or.issue%stage/="sourced_inward".or. &
        issue%reason/="large_pivot") error stop "lost remote radial failure"
    if (mpi_rank==0) issue = radial_issue("trial_energy","nonfinite_raw",0,2)
    call agree_radial_issue(issue)
    if (issue%rank/=0.or.issue%orbital/=2) error stop "failure tie break"

    issue = radial_issue()
    call check_phase_codes([1,-1,0],issue)
    if (issue%stage/="") error stop "consistent phase"
    call check_phase_codes([1,mpi_rank*2-1,0],issue)
    if (issue%reason/="inconsistent_sign".or.issue%orbital/=2) error stop "lost phase mismatch"
    issue = radial_issue()
    call check_phase_codes([1+mpi_rank,0],issue)
    if (issue%orbital/=1) error stop "lost ambiguity mismatch"
    direct_coefficient_capacity = 0
    direct_coefficient_count = 0
    call gather_origin_partners(1, .false., direct_orbital_indices, direct_coefficients, &
        direct_coefficient_count, direct_coefficient_capacity)
    if (allocated(direct_orbital_indices) .or. allocated(direct_coefficients)) error stop "allocated empty union"
    call reserve_potential_coefficients(direct_orbital_indices,direct_coefficients,direct_coefficient_capacity,2)
    do example=1,6
        direct_coefficient_count = 2
        direct_orbital_indices(:2) = [1,2]
        direct_coefficients(:2) = [1,2]+2*mpi_rank
        select case (example)
        case (1)
            direct_coefficient_count = 0
        case (2)
            if (mpi_rank == 0) then
                direct_coefficient_count = 0
                direct_coefficient_capacity = 0
                deallocate(direct_orbital_indices, direct_coefficients)
            end if
        case (4)
            if (mpi_rank==1) direct_orbital_indices(:2) = [2,3]
        case (5)
            if (mpi_rank==1) direct_orbital_indices(:2) = [3,4]
        case (6)
            ! Cancellation distinguishes a rank-ordered fold from a locally pre-summed merge.
            direct_orbital_indices(:2) = 1
            if (mpi_rank == 0) then
                direct_coefficients(:2) = [2.0_real64**54, 1.0_real64]
            else
                direct_coefficients(:2) = [-2.0_real64**54, 1.0_real64]
            end if
        end select
        call gather_origin_partners(1, mpi_rank == 0, direct_orbital_indices, direct_coefficients, &
            direct_coefficient_count, direct_coefficient_capacity)
        select case (example)
        case (1)
            if (direct_coefficient_count/=0) error stop "empty union"
        case (2)
            call check_table([3,4])
        case (3)
            call check_table([4,6])
        case (4)
            call check_table([1,5,4])
        case (5)
            call check_table([1,2,3,4])
        case (6)
            call check_table([1])
        end select
    end do
    if (mpi_rank==0) print *, "PASS: radial failure and origin partners"
    call mpi_finalize()
contains
    subroutine check_table(expected)
        integer, intent(in) :: expected(:)
        integer :: i,n
        real(real64), parameter :: origins(4) = [2,3,5,7]
        n = size(expected)
        if (direct_coefficient_count/=n) error stop "wrong union length"
        if (any(direct_orbital_indices(:n)/=[(i,i=1,n)])) error stop "partner order"
        if (any(abs(direct_coefficients(:n)-expected)>0)) error stop "merged partner coefficient"
        if (abs(dot_product(direct_coefficients(:n),origins(direct_orbital_indices(:n)))- &
            dot_product(real(expected,real64),origins(:n)))>0) error stop "origin source"
    end subroutine
end program
