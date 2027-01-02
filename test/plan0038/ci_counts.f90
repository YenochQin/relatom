program ci_counts
    use iso_fortran_env, only: int64, output_unit
    use ci_assembly_counts, only: ci_row_counts, channels, n_counts, stored, combine_counts, t_terms
    use distributed_slater_integrals, only: rk_local_count
    implicit none (type,external)
    type(ci_row_counts) :: row
    integer(int64) :: pair(channels),parts(n_counts,2),total(n_counts),largest
    character(32) :: mode

    call get_command_argument(1,mode)
    parts = 0
    parts(stored,:) = [3000000000_int64,2000000000_int64]
    parts(t_terms,:) = [huge(0_int64)-1,1_int64]
    if (mode=="overflow") parts(t_terms,2) = 2
    call combine_counts(parts,total,largest)
    if (total(stored)/=5000000000_int64 .or. largest/=3000000000_int64) error stop "sum vs maximum"
    if (total(t_terms)/=huge(0_int64)) error stop "int64 boundary"
    if (rk_local_count(6000000001_int64,1,2)/=3000000001_int64) error stop "wide Slater count"
    pair = 0
    pair(1:3) = [1,2,1]
    call row%record_pair(pair,.false.,.false.,.true.)
    pair = 0
    pair(4) = 4000000000_int64
    call row%record_pair(pair,.false.,.true.,.true.)
    pair = 0
    pair(15) = 1
    call row%record_pair(pair,.true.,.true.,.false.)
    if (row%both/=1 .or. row%dependent/=2 .or. row%invariant_stored/=1 .or. row%dependent_outside/=1 .or. &
        row%nonzero_outside/=1 .or. row%longest/=4000000000_int64 .or. row%dependent_terms(4)/=0 .or. &
        row%dependent_terms(15)/=1) error stop "CI pair classification"
    call row%write_row(output_unit,1,0,1,3,2)
end program
