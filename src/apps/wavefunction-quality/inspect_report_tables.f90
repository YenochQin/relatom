! Write the per-orbital, per-pair, per-block and per-root CSV tables of an inspection.
! Rows keep the file order. Unavailable values are empty fields with a status column.
module inspect_report_tables
    use, intrinsic :: iso_fortran_env, only: real64
    use quality_report_format, only: csv_real, csv_text, integer_text
    implicit none (type, external)

    private
    public :: write_orbital_table, write_overlap_table, write_block_table, write_root_table
contains
    subroutine write_orbital_table(path, snapshot)
        use radial_snapshot_inspection, only: inspected_radial_snapshot
        character(*), intent(in) :: path
        type(inspected_radial_snapshot), intent(in) :: snapshot
        integer :: unit, orbital_index
        character(:), allocatable :: line, status, method, label_dependent

        call open_table(unit, path, "orbital_index,n,kappa,label,status,reason,point_count,last_radius_bohr," // &
            "energy_parameter_hartree,origin_parameter,integration_method,norm_minus_one,mean_radius_bohr," // &
            "mean_square_radius_bohr2,node_count,hydrogenic_node_count,first_extremum_sign")
        do orbital_index = 1, snapshot%orbital_count
            associate(orbital => snapshot%orbitals(orbital_index))
                if (orbital%valid) then
                    status = "ok"
                else
                    status = "invalid_input"
                end if
                method = ""
                if (orbital%integrals_available) method = snapshot%integration_method
                label_dependent = ""
                if (len(orbital%label) > 0) label_dependent = integer_text(orbital%hydrogenic_node_count)
                line = integer_text(orbital_index)//","//integer_text(orbital%principal_n)//","// &
                    integer_text(orbital%kappa)//","//csv_text(orbital%label)//","//status//","// &
                    csv_text(orbital%reason)//","//integer_text(orbital%point_count)//","// &
                    optional_real(orbital%metadata_valid, orbital%last_radius)//","// &
                    csv_real(orbital%energy_parameter)//","//csv_real(orbital%origin_parameter)//","//method//","// &
                    optional_real(orbital%integrals_available, orbital%norm_minus_one)//","// &
                    optional_real(orbital%integrals_available, orbital%mean_radius)//","// &
                    optional_real(orbital%integrals_available, orbital%mean_square_radius)//","// &
                    optional_integer(orbital%nodes_available, orbital%node_count)//","//label_dependent//","// &
                    optional_real(orbital%nodes_available, orbital%first_extremum_sign)
            end associate
            call write_row(unit, path, line)
        end do
        call close_table(unit, path)
    end subroutine write_orbital_table

    subroutine write_overlap_table(path, snapshot)
        use radial_snapshot_inspection, only: inspected_radial_snapshot
        character(*), intent(in) :: path
        type(inspected_radial_snapshot), intent(in) :: snapshot
        integer :: unit, pair_index

        call open_table(unit, path, "first_index,first_label,second_index,second_label,kappa,common_last_index," // &
            "integration_method,overlap,orthogonality_error")
        do pair_index = 1, size(snapshot%overlaps)
            associate(pair => snapshot%overlaps(pair_index))
                call write_row(unit, path, integer_text(pair%first)//","// &
                    csv_text(snapshot%orbitals(pair%first)%label)//","//integer_text(pair%second)//","// &
                    csv_text(snapshot%orbitals(pair%second)%label)//","//integer_text(pair%kappa)//","// &
                    integer_text(pair%common_last_index)//","//snapshot%integration_method//","// &
                    csv_real(pair%overlap)//","//csv_real(abs(pair%overlap)))
            end associate
        end do
        call close_table(unit, path)
    end subroutine write_overlap_table

    subroutine write_block_table(path, mixing)
        use mixing_snapshot_inspection, only: inspected_mixing_snapshot
        character(*), intent(in) :: path
        type(inspected_mixing_snapshot), intent(in) :: mixing
        integer :: unit, block_index
        character(:), allocatable :: order

        call open_table(unit, path, "block_index,two_j,parity,csf_count,level_count,first_level," // &
            "coefficient_offset_bytes,status,reason,gram_max_error,gram_row_level,gram_column_level," // &
            "energies_nondecreasing")
        do block_index = 1, size(mixing%blocks)
            associate(block => mixing%blocks(block_index))
                order = ""
                if (block%levels_available) order = merge("true ", "false", block%energies_nondecreasing)
                call write_row(unit, path, integer_text(block%block_index)//","//integer_text(block%two_j)//","// &
                    parity_text(block%parity)//","//integer_text(block%csf_count)//","// &
                    integer_text(block%level_count)//","//integer_text(block%first_level)//","// &
                    integer_text(block%coefficient_offset)//","//block%status//","//csv_text(block%reason)//","// &
                    optional_real(block%gram_available, block%gram_max_error)//","// &
                    optional_integer(block%gram_available, block%gram_row)//","// &
                    optional_integer(block%gram_available, block%gram_column)//","//trim(order))
            end associate
        end do
        call close_table(unit, path)
    end subroutine write_block_table

    subroutine write_root_table(path, mixing)
        use mixing_snapshot_inspection, only: inspected_mixing_snapshot
        character(*), intent(in) :: path
        type(inspected_mixing_snapshot), intent(in) :: mixing
        integer :: unit, level_index

        call open_table(unit, path, "global_level,block_index,level_in_block,two_j,parity,root,status,reason," // &
            "energy_hartree,coefficient_norm,norm_minus_one,dominant_csf,dominant_coefficient")
        do level_index = 1, size(mixing%roots)
            associate(root => mixing%roots(level_index), block => mixing%blocks(mixing%roots(level_index)%block_index))
                call write_row(unit, path, integer_text(root%global_level)//","//integer_text(root%block_index)//","// &
                    integer_text(root%level_in_block)//","//integer_text(block%two_j)//","// &
                    parity_text(block%parity)//","//optional_integer(root%level_available, root%root)//","// &
                    root%status//","//csv_text(root%reason)//","// &
                    optional_real(root%level_available, root%energy)//","// &
                    optional_real(root%coefficients_available, root%norm)//","// &
                    optional_real(root%coefficients_available, root%norm - 1.0_real64)//","// &
                    optional_integer(root%coefficients_available, root%dominant_csf)//","// &
                    optional_real(root%coefficients_available, root%dominant_coefficient))
            end associate
        end do
        call close_table(unit, path)
    end subroutine write_root_table

    ! Report files are new. An existing file means another writer used the directory.
    subroutine open_table(unit, path, header)
        use input_error_handling, only: open_required_file
        integer, intent(out) :: unit
        character(*), intent(in) :: path, header

        call open_required_file(unit, path, action="write", status="new")
        call write_row(unit, path, header)
    end subroutine open_table

    subroutine write_row(unit, path, line)
        use input_error_handling, only: fail_file_io
        integer, intent(in) :: unit
        character(*), intent(in) :: path, line
        integer :: io_status
        character(512) :: message

        write(unit, "(a)", iostat=io_status, iomsg=message) line
        if (io_status /= 0) call fail_file_io("Writing "//path, io_status, message)
    end subroutine write_row

    subroutine close_table(unit, path)
        use input_error_handling, only: close_output
        integer, intent(in) :: unit
        character(*), intent(in) :: path

        call close_output(unit, path)
    end subroutine close_table

    function optional_real(available, value) result(text)
        logical, intent(in) :: available
        real(real64), intent(in) :: value
        character(:), allocatable :: text

        text = ""
        if (available) text = csv_real(value)
    end function optional_real

    function optional_integer(available, value) result(text)
        logical, intent(in) :: available
        integer, intent(in) :: value
        character(:), allocatable :: text

        text = ""
        if (available) text = integer_text(value)
    end function optional_integer

    function parity_text(parity) result(text)
        integer, intent(in) :: parity
        character(:), allocatable :: text

        if (parity > 0) then
            text = "+"
        else
            text = "-"
        end if
    end function parity_text
end module inspect_report_tables
