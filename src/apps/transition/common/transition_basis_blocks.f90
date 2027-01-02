! The two descriptor partitions survive the merge. Validate both mixing
! directories against them before opening any angular stream or CSV.
module transition_basis_blocks
    use iso_fortran_env, only: int64
    use transition_multipoles, only: multipole
    implicit none (type, external)
    private
    public :: transition_csf_basis_ids, initial_transition_block_count, final_transition_block_count
    public :: initial_cumulative_csf_counts, final_cumulative_csf_counts
    public :: transition_block, block_directory, multipole_run, build_directory, select_blocks
    public :: active, forbidden, excluded_by_option

    character(64) :: transition_csf_basis_ids(2) = ""
    integer :: initial_transition_block_count, final_transition_block_count
    integer :: initial_cumulative_csf_counts(10), final_cumulative_csf_counts(10)

    type :: transition_block
        integer :: index, j_code, parity, csfs, levels
        integer :: first, last
    end type
    type :: block_directory
        type(transition_block), allocatable :: initial(:), final(:)
    end type

    ! Indexed in first-request order. Each active multipole keeps its own sealed reader.
    integer, parameter :: active = 0, forbidden = 1, excluded_by_option = 2
    ! Zero-based, half-open bounds of one block in the final angular stream.
    type, public :: angular_block_index
        integer(int64) :: first = 0, after = 0
        integer :: groups = 0, terms = 0
    end type

    type :: multipole_run
        integer :: selection = forbidden
        logical, allocatable :: allowed(:,:)
        type(angular_block_index), allocatable :: angular(:,:)
        logical :: local_hit = .false.
        integer :: unit = -1, written = 0
        integer(int64), allocatable :: counts(:)
        character(:), allocatable :: path
    end type
contains
    subroutine build_directory(initial, final, blocks)
        use mixing_file_format, only: mixing_file
        use atomic_calculation_state, only: initial_electron_count, final_electron_count
        use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_csf_count, final_csf_count
        use orbital_csf_basis, only: csf_count
        use input_error_handling, only: fail_file_io
        type(mixing_file), intent(inout) :: initial, final
        type(block_directory), intent(out) :: blocks

        if (initial_transition_block_count < 1 .or. initial_transition_block_count > size(initial_cumulative_csf_counts) .or. &
            final_transition_block_count < 1 .or. final_transition_block_count > size(final_cumulative_csf_counts)) &
            call fail_file_io("Transition basis",1,"Invalid transition block count")
        if (min(initial_csf_count,final_csf_count) < 1) &
            call fail_file_io("Transition basis",1,"Invalid transition CSF count")
        if (int(initial_csf_count,int64)+final_csf_count /= csf_count) &
            call fail_file_io("Transition basis",1,"Inconsistent merged CSF count")
        call check_side(initial,1,initial_electron_count,initial_orbital_count,initial_csf_count, &
            initial_cumulative_csf_counts(:initial_transition_block_count),0,blocks%initial)
        call check_side(final,2,final_electron_count,final_orbital_count,final_csf_count, &
            final_cumulative_csf_counts(:final_transition_block_count),initial_csf_count,blocks%final)
    end subroutine build_directory

    subroutine check_side(input, side, electrons, orbitals, csfs, ends, offset, blocks)
        use mixing_file_format, only: mixing_file, next_mixing_block
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use input_error_handling, only: fail_file_io
        type(mixing_file), intent(inout) :: input
        integer, intent(in) :: side, electrons, orbitals, csfs, ends(:), offset
        type(transition_block), allocatable, intent(out) :: blocks(:)
        integer :: allocation_status
        integer :: i, row, previous, status
        character(*), parameter :: context(2) = [character(25) :: "Initial transition mix", "Final transition mix"]

        if (input%basis_id /= transition_csf_basis_ids(side) .or. input%electron_count /= electrons .or. &
            input%orbital_count /= orbitals .or. input%csf_count /= csfs .or. input%block_count /= size(ends)) &
            call fail_file_io(context(side),1,"Mixing dimensions or digest do not match the descriptor basis")
        if (.not.allocated(input%block_directory)) call fail_file_io(context(side),1,"Invalid mixing block directory")
        if (size(input%block_directory,1) /= 6 .or. size(input%block_directory,2) /= size(ends)) &
            call fail_file_io(context(side),1,"Invalid mixing block directory")
        allocate(blocks(size(ends)),stat=allocation_status)
        if (allocation_status /= 0) call fail_file_io("Allocate side directory",allocation_status,"Insufficient memory")
        previous = 0
        input%current_block_index = 0
        do i = 1,size(ends)
            associate (b => blocks(i))
                if (ends(i) <= previous .or. ends(i) > csfs) &
                    call fail_file_io(context(side),1,"Invalid mixing block partition",i)
                call next_mixing_block(input,b%index,b%csfs,b%levels,b%j_code,b%parity,status)
                if (status /= 0) call fail_file_io(context(side),status,"Cannot read mixing block",i)
                if (b%index /= i .or. b%csfs < 1 .or. b%levels < 1 .or. &
                    b%csfs /= ends(i)-previous) call fail_file_io(context(side),1,"Invalid mixing block partition")
                ! Block-local rows 1:csfs map to inclusive merged rows first:last.
                b%first = offset + previous + 1
                b%last = offset + ends(i)
                do row = b%first,b%last
                    if (csf_total_j_code(row) /= b%j_code) call fail_file_io(context(side),1,"Mixing block J mismatch")
                    if (csf_parity_code(row) /= b%parity) call fail_file_io(context(side),1,"Mixing block parity mismatch")
                end do
            end associate
            previous = ends(i)
        end do
        if (previous /= csfs) call fail_file_io(context(side),1,"Incomplete mixing block partition")
        input%current_block_index = 0
    end subroutine check_side

    subroutine select_blocks(op, blocks, run)
        use input_error_handling, only: fail_file_io
        use angular_momentum_triangle, only: satisfies_angular_triangle
        type(multipole), intent(in) :: op
        type(block_directory), intent(in) :: blocks
        type(multipole_run), intent(out) :: run
        integer :: allocation_status
        integer :: i, f

        allocate(run%allowed(size(blocks%initial),size(blocks%final)),source=.false.,stat=allocation_status)
        if (allocation_status /= 0) call fail_file_io("Allocate selection table",allocation_status,"Insufficient memory")
        do i = 1,size(blocks%initial)
            do f = 1,size(blocks%final)
                associate (bra => blocks%initial(i), ket => blocks%final(f))
                    if (bra%parity*ket%parity /= op%parity) cycle
                    if (satisfies_angular_triangle(bra%j_code,ket%j_code,2*op%rank+1) == 0) cycle
                    if (op%different_j .and. bra%j_code == ket%j_code) then
                        if (run%selection == forbidden) run%selection = excluded_by_option
                        cycle
                    end if
                    run%allowed(i,f) = .true.
                    run%selection = active
                end associate
            end do
        end do
    end subroutine select_blocks
end module transition_basis_blocks
