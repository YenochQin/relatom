module projection_tables
    use iso_fortran_env, only: real64
    use binary_stream_writer, only: stream_writer
    use radial_orbital_mapping, only: orbital_label
    use radial_orbital_projection, only: projection_report
    use orbital_merge_validation, only: merge_plan
    use quality_report_format, only: num => integer_text, val => real_text, json_logical
    implicit none (type, external)
    private
    public :: write_tables
    character, parameter :: lf = new_line("a")
contains
    subroutine write_tables(directory,plan,checks,published,problem)
        character(*), intent(in) :: directory
        type(merge_plan), intent(in) :: plan
        type(projection_report), intent(in) :: checks
        logical, intent(in) :: published
        character(:), allocatable, intent(out) :: problem
        type(stream_writer) :: table
        integer :: i,j,k,g,n,phase,source_n,column
        character(:), allocatable :: bits

        call table%open_staged(directory//"/mapping.csv",exclusive_target=.true.)
        call table%append("source_group,source_key,target_key,source_column,target_slot,kappa,protected,phase,"// &
            "energy_hartree,origin,last_grid_index,bitwise_equal,processing_index"//lf)
        do i = 1, size(plan%output%source)
            j = plan%output%source(i)
            k = plan%data%kappa(j)
            phase = 1
            g = 1
            column = j
            source_n = plan%data%n(j)
            if (allocated(plan%group)) then
                g = plan%group(j)
                column = plan%column(j)
                source_n = plan%source_n(j)
                phase = checks%step(j)%phase
            end if
            bits = ""
            if (published .and. (.not. allocated(plan%group) .or. g == 0)) bits = "true"
            call table%append(num(g)//","//orbital_label(source_n,k)//","//orbital_label(plan%output%target_n(i),k)// &
                ","//num(column)//","//num(i)//","//num(k)//","//json_logical(g == 0)//","//num(phase)//","// &
                val(plan%data%energy(j))//","//val(plan%data%radial%origin_parameters(j))//","// &
                num(plan%data%radial%last_grid_index(j))//","//bits//","//num(j)//lf)
        end do
        call finish(table,problem)
        if (allocated(problem) .or. .not. allocated(plan%group)) return

        call table%open_staged(directory//"/projection.csv",exclusive_target=.true.)
        call table%append("column,pass,against,coefficient,source_norm,residual_norm,max_overlap,endpoint,eta,"// &
            "amplification,trimmed_endpoint,tail_norm2_loss,near_change,final_error,accepted,"// &
            "input_origin,normalized_origin,pretrim_error"//lf)
        do i = plan%protected_count+1, size(plan%group)
            associate(step => checks%step(i))
                do k = 1, step%passes
                    n = 0
                    do j = 1, size(step%coefficients,1)
                        if (plan%data%kappa(j) /= plan%data%kappa(i)) cycle
                        call projection_row(i,k,num(j)//","//val(step%coefficients(j,k)))
                        n = n+1
                    end do
                    if (n == 0) call projection_row(i,k,",")
                end do
            end associate
        end do
        call finish(table,problem)
        if (allocated(problem)) return

        call table%open_staged(directory//"/overlaps.csv",exclusive_target=.true.)
        call table%append("stage,group,kappa,left,right,overlap"//lf)
        if (allocated(checks%before)) call matrix_rows("input",checks%before)
        if (allocated(checks%after)) call matrix_rows("output",checks%after)
        do k = 1, checks%block_count
            associate(b => checks%blocks(k))
                do i = 1, size(b%columns)
                    do j = 1, i
                        call table%append("residual,"//num(b%group)//","//num(b%kappa)//","//num(b%columns(i))// &
                            ","//num(b%columns(j))//","//val(b%gram(i,j))//lf)
                    end do
                end do
            end associate
        end do
        call finish(table,problem)
        if (allocated(problem)) return

        call table%open_staged(directory//"/rank.csv",exclusive_target=.true.)
        call table%append("group,kappa,size,index,column,residual_norm,gram_eigenvalue,gram_cutoff,gram_rank,"// &
            "gram_condition,weighted_singular_value,svd_cutoff,svd_rank"//lf)
        do k = 1, checks%block_count
            associate(b => checks%blocks(k))
                n = size(b%columns)
                if (b%cutoff <= 0) cycle
                bits = ""
                if (b%eigenvalues(1) > b%cutoff) bits = val(b%eigenvalues(n)/b%eigenvalues(1))
                do i = 1, n
                    call table%append(num(b%group)//","//num(b%kappa)//","//num(n)//","//num(i)//","//num(b%columns(i))// &
                        ","//val(b%scales(i))//","//val(b%eigenvalues(n+1-i))//","//val(b%cutoff)//","//num(b%gram_rank)// &
                        ","//bits//","//val(b%singular(i))//","//val(b%svd_cutoff)//","//num(b%svd_rank)//lf)
                end do
            end associate
        end do
        call finish(table,problem)
    contains
        subroutine projection_row(col,pass,pair)
            integer, intent(in) :: col,pass
            character(*), intent(in) :: pair
            character(:), allocatable :: amplification, tail, normalized
            real(real64) :: eta
            associate(step => checks%step(col))
                eta = step%remaining(pass)/checks%norms(col)
                amplification = ""
                if (eta >= tiny(eta)) amplification = val(1/eta)
                tail = ",,,"
                normalized = ","
                if (step%normalized) normalized = val(step%origin)//","//val(step%pretrim_error)
                if (step%checked) tail = num(step%trimmed)//","//val(step%tail_loss)//","// &
                    val(step%near_change)//","//val(step%final_error)
                call table%append(num(col)//","//num(pass)//","//pair//","//val(checks%norms(col))//","// &
                    val(step%remaining(pass))//","//val(step%residual(pass))//","//num(step%endpoint(pass))//","// &
                    val(eta)//","//amplification//","//tail//","//json_logical(step%accepted)//","// &
                    val(step%input_origin)//","//normalized//lf)
            end associate
        end subroutine

        subroutine matrix_rows(stage,matrix)
            character(*), intent(in) :: stage
            real(real64), intent(in) :: matrix(:,:)
            integer :: left,right
            do left = 1, size(matrix,1)
                do right = 1, left
                    if (plan%data%kappa(left) /= plan%data%kappa(right)) cycle
                    call table%append(stage//",,"//num(plan%data%kappa(left))//","//num(left)//","//num(right)//","// &
                        val(matrix(left,right))//lf)
                end do
            end do
        end subroutine
    end subroutine

    subroutine finish(table,problem)
        type(stream_writer), intent(inout) :: table
        character(:), allocatable, intent(out) :: problem
        call table%finish_and_publish()
        if (table%error%code /= 0) problem = table%error%path//": "//table%error%message
    end subroutine
end module projection_tables
