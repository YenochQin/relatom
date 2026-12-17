! Feed identical retained records to the production serial heap sort entry points.
program angular_serial_sort_probe
    use iso_fortran_env, only: real64
    use angular_coefficient_channels
    use coefficient_staging, only: coefficient_channel, initialize_channels, seal_channels
    use mcp_generation_options, only: mcp_temporary_units
    use orbital_csf_basis, only: csf_count
    use sort_mcp_coefficients_in_memory_interface, only: sort_mcp_coefficients_in_memory
    use sort_mcp_coefficients_interface, only: sort_mcp_coefficients
    use write_mcp_sparsity_interface, only: append_mc2_structure, write_mcp_sparsity
    use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary
    use angular_columns, only: sparse_columns
    implicit none (type, external)

    integer, parameter :: count = 17
    type(coefficient_channel) :: channels(31:31)
    type(sparse_columns) :: structure
    integer :: unit, index, groups, label, position, column, row, capacity
    real(real64) :: value
    character(16) :: mode
    logical :: details

    call get_command_argument(1,mode)
    csf_count = 3
    details = .false.
    open(newunit=unit,file="case.30",status="new",form="unformatted")
    close(unit)
    open(newunit=unit,file="case.31",status="new",form="unformatted")
    close(unit)
    allocate(mcp_temporary_units(30:31))
    do index = 30, 31
        open(newunit=mcp_temporary_units(index),status="scratch",form="unformatted")
        write(mcp_temporary_units(index)) "MCP",1
    end do
    call structure%initialize(1,0,1,3,6)
    position = 0
    do column = 1, 3
        do row = 1, column
            position = position + 1
            call structure%append(column,row,position)
            write(mcp_temporary_units(30)) column,row,position
        end do
    end do
    call structure%finish(position)
    if (mode == "legacy") then
        rewind(mcp_temporary_units(30))
        call write_mcp_sparsity(write_mcp_sparsity_summary,position,details,1,0,1,"case")
    else
        call append_mc2_structure("case",1,structure%ends,structure%rows)
    end if
    close(mcp_temporary_units(30))

    capacity = merge(count,3,mode == "resident")
    call initialize_channels(channels,"case",0,1,capacity)
    allocate(channel_csf_columns(count,1),channel_matrix_positions(count,1), &
        channel_packed_orbital_labels(count,1),channel_coefficients(count,1))
    do index = 1, count
        label = 217 + mod(index,3)
        position = merge(4,5,mod(index,2)==0)
        value = merge(-0.0_real64,real(index,real64),mod(index,4)==0)
        channel_csf_columns(index,1) = 3
        channel_matrix_positions(index,1) = position
        channel_packed_orbital_labels(index,1) = label
        channel_coefficients(index,1) = value
        write(mcp_temporary_units(31)) 3,position,label,value
        if (mode == "resident" .or. mode == "spill") call channels(31)%append(3,position,label,value)
    end do
    select case (mode)
    case ("legacy")
        rewind(mcp_temporary_units(31))
        call sort_mcp_coefficients(31,count,groups,details,1,"case")
    case ("memory")
        call sort_mcp_coefficients_in_memory(31,count,count,groups,details,1,"case")
    case ("resident","spill")
        call seal_channels(channels)
        call sort_mcp_coefficients(31,count,groups,details,1,"case",channels(31))
    end select
    if (groups /= 3) error stop "group count"
    close(mcp_temporary_units(31))
end program angular_serial_sort_probe
