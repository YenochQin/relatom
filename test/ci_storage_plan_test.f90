! Check branch boundaries without forming any atomic matrix.
program ci_storage_plan_test
    use iso_fortran_env, only: int64
    use ci_storage_plan, only: ci_choice,choose_ci_storage
    use ci_profile, only: ci_restart_bytes
    use solver_memory, only: ci_direct,ci_disk,ci_sparse,ci_dense,local_packed_count
    implicit none (type,external)
    type(ci_choice) :: choice
    integer(int64) :: total
    integer :: r

    choice = choose_ci_storage(12,12,78_int64,0,.true.,4)
    if (choice%storage /= ci_direct) error stop "direct before entry limit"
    choice = choose_ci_storage(12,3,19_int64,42,.false.,1)
    if (choice%storage /= ci_sparse .or. choice%tested /= 42) error stop "serial exact odd words"
    choice = choose_ci_storage(12,3,19_int64,41,.false.,1)
    if (choice%storage /= ci_disk) error stop "serial one word short"
    choice = choose_ci_storage(12,3,17_int64,17,.true.,4)
    if (choice%storage /= ci_sparse .or. choice%dense_threshold /= 18) error stop "MPI exact limit"
    choice = choose_ci_storage(12,3,18_int64,18,.true.,4)
    if (choice%storage /= ci_dense) error stop "MPI packed tie"
    choice = choose_ci_storage(12,3,18_int64,17,.true.,4)
    if (choice%storage /= ci_disk) error stop "MPI one entry short"
    choice = choose_ci_storage(12,3,huge(0_int64),17,.false.,1)
    if (choice%storage >= 0) error stop "word overflow"
    total = 0
    do r = 0,3
        total = total+local_packed_count(13,r,4)
    end do
    if (total /= local_packed_count(13,0,1)) error stop "cyclic packed triangle"
    if (ci_restart_bytes(3_int64,9_int64) /= 160) error stop "single disk batch"
    if (ci_restart_bytes(0_int64,0_int64) /= 16) error stop "header only"
    if (ci_restart_bytes(1_int64,huge(0_int64)) >= 0) error stop "restart overflow"
end program
