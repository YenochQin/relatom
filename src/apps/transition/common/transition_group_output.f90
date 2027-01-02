module transition_group_output
    use transition_group_records, only: append_group, block_work, finish_generation => check_generation
    implicit none (type, external)
    private
    public :: append_group, block_work, finish_generation
    logical, parameter, public :: measure_sort = .false.
end module transition_group_output
