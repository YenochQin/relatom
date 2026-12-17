! The two generators share the original label-only heap and tie order.
module angular_group_sort
    use iso_fortran_env, only: int64, real64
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
    subroutine sort_angular_channel(output,parent,buffer,coefficient_count,distinct_integral_count)
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(inout) :: parent
        type(coefficient_channel), intent(inout) :: buffer
        integer, intent(in) :: coefficient_count
        integer, intent(out) :: distinct_integral_count
        integer, allocatable :: csf_column_indices(:), matrix_element_positions(:), packed_orbital_labels(:)
        real(real64), allocatable :: angular_coefficients(:)
        integer :: heap_parent_index, heap_child_index, heap_root_index, heap_end_index
        integer :: saved_csf_column, saved_matrix_position, saved_orbital_label
        integer :: first,last,label,channel
        real(real64) :: saved_coefficient
        integer(int64) :: started, parent_index
        type(angular_group) :: retained
        character(6) :: source

        channel = output%channel
        source = buffer%storage()
        call load_sort_input(channel,output%block,coefficient_count,csf_column_indices, &
            matrix_element_positions,packed_orbital_labels,angular_coefficients,buffer)
        started = stage_clock()
        ! Heapsort after Press et al. Move the column, position and coefficient with each label.
        if (coefficient_count > 1) then
            heap_root_index = coefficient_count/2 + 1
            heap_end_index = coefficient_count
            do
                if (heap_root_index > 1) then
                    heap_root_index = heap_root_index - 1
                    saved_coefficient = angular_coefficients(heap_root_index)
                    saved_csf_column = csf_column_indices(heap_root_index)
                    saved_matrix_position = matrix_element_positions(heap_root_index)
                    saved_orbital_label = packed_orbital_labels(heap_root_index)
                else
                    saved_coefficient = angular_coefficients(heap_end_index)
                    saved_csf_column = csf_column_indices(heap_end_index)
                    saved_matrix_position = matrix_element_positions(heap_end_index)
                    saved_orbital_label = packed_orbital_labels(heap_end_index)
                    angular_coefficients(heap_end_index) = angular_coefficients(1)
                    csf_column_indices(heap_end_index) = csf_column_indices(1)
                    matrix_element_positions(heap_end_index) = matrix_element_positions(1)
                    packed_orbital_labels(heap_end_index) = packed_orbital_labels(1)
                    heap_end_index = heap_end_index - 1
                    if (heap_end_index == 1) then
                        angular_coefficients(1) = saved_coefficient
                        csf_column_indices(1) = saved_csf_column
                        matrix_element_positions(1) = saved_matrix_position
                        packed_orbital_labels(1) = saved_orbital_label
                        exit
                    end if
                end if
                heap_parent_index = heap_root_index
                heap_child_index = heap_root_index + heap_root_index
                do while (heap_child_index <= heap_end_index)
                    if (heap_child_index < heap_end_index) then
                        if (packed_orbital_labels(heap_child_index) < packed_orbital_labels(heap_child_index+1)) &
                            & heap_child_index = heap_child_index + 1
                    end if
                    if (saved_orbital_label < packed_orbital_labels(heap_child_index)) then
                        angular_coefficients(heap_parent_index) = angular_coefficients(heap_child_index)
                        csf_column_indices(heap_parent_index) = csf_column_indices(heap_child_index)
                        matrix_element_positions(heap_parent_index) = matrix_element_positions(heap_child_index)
                        packed_orbital_labels(heap_parent_index) = packed_orbital_labels(heap_child_index)
                        heap_parent_index = heap_child_index
                        if (heap_parent_index > heap_end_index/2) exit
                        heap_child_index = 2*heap_parent_index
                    else
                        exit
                    end if
                end do
                angular_coefficients(heap_parent_index) = saved_coefficient
                csf_column_indices(heap_parent_index) = saved_csf_column
                matrix_element_positions(heap_parent_index) = saved_matrix_position
                packed_orbital_labels(heap_parent_index) = saved_orbital_label
            end do

        end if
        call record_stage("sort_heap_order",output%block,started,int(coefficient_count,int64),channel,source)
        started = stage_clock()
        first = 1
        parent_index = 0
        call advance_parent()
        distinct_integral_count = 0
        do while (first <= coefficient_count .or. retained%label > 0)
            last = first-1
            label = retained%label
            if (first <= coefficient_count) then
                if (label == 0 .or. packed_orbital_labels(first) < label) label = packed_orbital_labels(first)
                do while (last < coefficient_count)
                    if (packed_orbital_labels(last+1) /= label) exit
                    last = last+1
                end do
            end if
            associate(columns=>csf_column_indices(first:last),positions=>matrix_element_positions(first:last), &
                values=>angular_coefficients(first:last))
                if (label == retained%label) then
                    call output%add_group(label,columns,positions,values,parent%dataset,retained)
                    call advance_parent()
                else
                    call output%add_group(label,columns,positions,values)
                end if
            end associate
            first = last+1
            distinct_integral_count = distinct_integral_count+1
        end do
        call output%end_channel(channel)
        call record_stage("sort_group_and_write",output%block,started,int(coefficient_count,int64),channel,source)
    contains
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
