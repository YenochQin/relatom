! Resident and merged runs share the same canonical group writer.
module angular_group_sort
    use iso_fortran_env, only: int64, real64
    use angular_runs, only: stable_group
    use angular_output, only: angular_writer, angular_parent
    use angular_reader, only: angular_group
    use coefficient_staging, only: coefficient_channel, load_sort_input
    use rangular_profile, only: stage_clock, record_stage
    use grasp_parameters, only: orbital_index_radix
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: sort_angular_channel
contains
    subroutine sort_angular_channel(output,parent,buffer,distinct_integral_count)
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(inout) :: parent
        type(coefficient_channel), intent(inout) :: buffer
        integer :: coefficient_count
        integer, intent(out) :: distinct_integral_count
        integer, allocatable :: csf_column_indices(:), matrix_element_positions(:), packed_orbital_labels(:)
        real(real64), allocatable :: angular_coefficients(:)
        integer :: channel,n,status,previous_label
        logical :: external_sort
        integer(int64) :: started, parent_index
        type(angular_group) :: retained
        character(6) :: source

        channel = output%channel
        source = buffer%storage()
        external_sort = buffer%batches > 0
        if (external_sort) then
            started = stage_clock()
            call buffer%merge_runs(output%block,channel)
            n = buffer%capacity
            allocate(csf_column_indices(n),matrix_element_positions(n),packed_orbital_labels(n), &
                angular_coefficients(n),stat=status)
            if (status /= 0) call fail_file_io("Angular merge",status,"Allocate output frame",output%block)
            call record_stage("sort_stable_order",output%block,started,buffer%appended,channel,source)
        else
            if (buffer%appended >= huge(0)) call fail_file_io("Angular sort",0,"Resident channel overflow")
            coefficient_count = int(buffer%appended)
            call load_sort_input(channel,output%block,coefficient_count,csf_column_indices, &
                matrix_element_positions,packed_orbital_labels,angular_coefficients,buffer)
            started = stage_clock()
            call stable_group(csf_column_indices,matrix_element_positions,packed_orbital_labels,angular_coefficients)
            call record_stage("sort_stable_order",output%block,started,buffer%appended,channel,source)
        end if
        started = stage_clock()
        parent_index = 0
        call advance_parent()
        distinct_integral_count = 0
        previous_label = 0
        if (external_sort) then
            do while (buffer%runs%offset < buffer%appended)
                call buffer%runs%next(csf_column_indices,matrix_element_positions,packed_orbital_labels, &
                    angular_coefficients,n)
                call emit(n)
            end do
        else
            call emit(coefficient_count)
        end if
        do while (retained%label > 0)
            call emit_parent()
        end do
        call output%end_channel(channel)
        call record_stage("sort_group_and_write",output%block,started,buffer%appended,channel,source)
    contains
        subroutine emit_parent()
            call output%add_group(retained%label,csf_column_indices(:0),matrix_element_positions(:0), &
                angular_coefficients(:0),parent%dataset,retained)
            previous_label = retained%label
            distinct_integral_count = distinct_integral_count+1
            call advance_parent()
        end subroutine

        subroutine emit(length)
            integer, intent(in) :: length
            integer :: first,last,label
            first = 1
            do while (first <= length)
                label = packed_orbital_labels(first)
                if (label < previous_label .or. label <= 0) call fail_file_io("Angular sort",0,"Invalid label order")
                do while (retained%label > 0 .and. retained%label < label)
                    call emit_parent()
                end do
                last = first
                do while (last < length)
                    if (packed_orbital_labels(last+1) /= label) exit
                    last = last+1
                end do
                associate(columns=>csf_column_indices(first:last),positions=>matrix_element_positions(first:last), &
                    values=>angular_coefficients(first:last))
                    if (label == retained%label) then
                        call output%add_group(label,columns,positions,values,parent%dataset,retained)
                        call advance_parent()
                    else
                        call output%add_group(label,columns,positions,values)
                    end if
                end associate
                if (label /= previous_label) distinct_integral_count = distinct_integral_count+1
                previous_label = label
                first = last+1
            end do
        end subroutine

        subroutine advance_parent()
            integer :: digit,orbital
            integer(int64) :: packed,mapped,factor
            retained = angular_group()
            if (parent%block == 0) return
            if (channel > parent%dataset%file%header%max_multipole_rank+32) return
            if (.not. parent%dataset%get_group(channel,parent_index,retained)) return
            packed = retained%label
            factor = 1
            mapped = 0
            do digit = 1,merge(2,4,channel == 31)
                orbital = int(mod(packed,int(orbital_index_radix,int64)))
                mapped = mapped+factor*parent%orbitals(orbital)
                packed = packed/orbital_index_radix
                factor = factor*orbital_index_radix
            end do
            if (mapped < 1 .or. mapped > huge(0)) call fail_file_io("Map parent label",0,"Invalid orbital mapping")
            retained%label = int(mapped)
        end subroutine
    end subroutine

end module angular_group_sort
