! Reproduce the normal serial file load. Never change the reader's interpolation,
! normalization or single-pass orthogonalization to make the comparison pass.
module orbital_readback
    use iso_fortran_env, only: real64, int64
    use ieee_arithmetic, only: ieee_is_finite
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au, vacuum_speed_of_light_au, working_tolerance
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa, orbital_energy_parameters
    use radial_wavefunctions, only: radial_orbital_set, r => current_radial_orbitals
    use radial_wavefunction_format, only: open_wavefunction_input
    use radial_wavefunction_records, only: read_radial_wavefunction_records
    use radial_orbital_mapping, only: stored_wavefunction, load_stored_wavefunction, orbital_label
    use radial_node_count, only: count_radial_nodes
    use radial_node_count_settings, only: node_extremum_cutoff, relative_extremum_cutoff, node_count_trace_rank
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    use hyperfine_radial_integral_interface, only: hyperfine_radial_integral
    use physical_constants, only: initialize_physical_constants
    use debug_output_settings, only: general_debug_flags
    use binary_stream_writer, only: stream_writer
    use quality_report_format, only: num => integer_text, val => real_text, json_logical
    use orbital_merge_validation, only: merge_plan
    implicit none (type, external)
    private
    public :: check_production_readback
    character, parameter :: lf = new_line("a")
    type :: metrics
        integer, allocatable :: nodes(:)
        real(real64), allocatable :: moments(:,:), gram(:,:), m1(:,:)
    end type
contains
    subroutine measure(stats)
        type(metrics), intent(out) :: stats
        integer :: i,j,k,n
        real(real64) :: sign

        n = orbital_count
        allocate(stats%nodes(n),stats%moments(0:2,n),stats%gram(n,n),stats%m1(n,n))
        do i = 1,n
            call count_radial_nodes(r%large_components(:,i),r%last_grid_index(i),stats%nodes(i),sign)
            do k = 0,2
                stats%moments(k,i) = integrate_weighted_radial_overlap(i,i,k)
            end do
            do j = 1,i
                if (orbital_kappa(i) /= orbital_kappa(j)) cycle
                stats%gram(i,j) = integrate_weighted_radial_overlap(i,j,0)
                stats%m1(i,j) = hyperfine_radial_integral(i,j,-2)
            end do
        end do
    end subroutine

    subroutine load(path,n,kappa,problem)
        character(*), intent(in) :: path
        integer, intent(in) :: n(:),kappa(:)
        character(:), allocatable, intent(out) :: problem
        integer :: unit,status,closed

        orbital_count = size(n)
        orbital_principal_n(:orbital_count) = n
        orbital_kappa(:orbital_count) = kappa
        call open_wavefunction_input(unit,path,status)
        if (status /= 0) then
            problem = "Cannot reopen "//path
            return
        end if
        call read_radial_wavefunction_records(unit,status)
        close(unit,iostat=closed)
        if (status /= 0 .or. closed /= 0) problem = "Production load failed for "//path
    end subroutine

    elemental logical function different(a,b)
        real(real64), intent(in) :: a,b
        different = transfer(a,0_int64) /= transfer(b,0_int64)
    end function

    elemental logical function within(a,b,tol)
        real(real64), intent(in) :: a,b,tol
        within = ieee_is_finite(a) .and. ieee_is_finite(b)
        if (within) within = abs(a-b) <= tol*max(1.0_real64,abs(a))
    end function

    subroutine check_production_readback(path,dir,plan,tol,failed,problem)
        character(*), intent(in) :: path,dir
        type(merge_plan), intent(in) :: plan
        real(real64), intent(in) :: tol
        integer, intent(out) :: failed
        character(:), allocatable, intent(out) :: problem
        type(stored_wavefunction) :: saved
        type(radial_orbital_set), allocatable :: base
        type(metrics) :: raw,loaded,original
        type(stream_writer) :: orbitals,columns,pairs
        real(real64), allocatable :: base_energy(:)
        integer :: n,i,j,src,other
        real(real64) :: m1_reference
        logical :: ok

        failed = 0
        call load_stored_wavefunction(path,saved,problem)
        if (allocated(problem)) return
        general_debug_flags = .false.
        call initialize_physical_constants()
        speed_of_light_au = vacuum_speed_of_light_au
        ! Projection already rebuilt the matching grid and quadrature weights.
        nuclear_charge = plan%grid%nuclear_charge
        nuclear_model_parameter_count = merge(0,2,plan%grid%family == "default_point_nucleus")
        if (nuclear_model_parameter_count == 0 .and. nuclear_charge >= speed_of_light_au*minval(abs(saved%kappa))) then
            problem = "Point grid gives an invalid production origin exponent"
            return
        end if
        working_tolerance = plan%grid%transformed_grid_step**6
        relative_extremum_cutoff = node_extremum_cutoff
        node_count_trace_rank = 1
        n = plan%protected_count
        call load(plan%files(0)%path,plan%data%n(:n),plan%data%kappa(:n),problem)
        if (allocated(problem)) return
        call measure(original)
        call move_alloc(r,base)
        base_energy = orbital_energy_parameters(:n)
        orbital_count = size(saved%n)
        orbital_kappa(:orbital_count) = saved%kappa
        call move_alloc(saved%radial,r)
        call measure(raw)
        call move_alloc(r,saved%radial)
        call load(path,saved%n,saved%kappa,problem)
        if (allocated(problem)) return
        call measure(loaded)

        call orbitals%open_staged(dir//"/orbitals.csv",exclusive_target=.true.)
        call columns%open_staged(dir//"/readback.csv",exclusive_target=.true.)
        call pairs%open_staged(dir//"/readback_pairs.csv",exclusive_target=.true.)
        call orbitals%append("slot,key,raw_nodes,loaded_nodes,raw_norm2,loaded_norm2,raw_r,loaded_r,raw_r2,loaded_r2"//lf)
        call columns%append("slot,key,reference,reference_end,loaded_end,reference_origin,loaded_origin,energy_equal,"// &
            "origin_equal,p_bit_differences,q_bit_differences,first_p,first_q,max_p_at,max_q_at,max_p,max_q,"// &
            "near_p,near_q,reference_p2,reference_q2,loaded_p2,loaded_q2,within_budget"//lf)
        call pairs%append("left,right,raw_overlap,loaded_overlap,raw_m1,loaded_m1,reference_m1,within_budget"//lf)
        do i = 1,orbital_count
            src = plan%output%source(i)
            call orbitals%append(num(i)//","//orbital_label(saved%n(i),saved%kappa(i))//","//num(raw%nodes(i))//","// &
                num(loaded%nodes(i))//","//val(raw%moments(0,i))//","//val(loaded%moments(0,i))//","// &
                val(raw%moments(1,i))//","//val(loaded%moments(1,i))//","//val(raw%moments(2,i))//","// &
                val(loaded%moments(2,i))//lf)
            if (src <= n) then
                call compare_column(base,src,base_energy(src),i,.true.)
            else
                call compare_column(saved%radial,i,saved%energy(i),i,.false.)
            end if
            do j = 1,i
                if (saved%kappa(i) /= saved%kappa(j)) cycle
                ok = within(merge(1.0_real64,0.0_real64,i == j),loaded%gram(i,j),tol)
                other = plan%output%source(j)
                if (src <= n) then
                    m1_reference = original%m1(src,other)
                    ok = ok .and. .not. different(m1_reference,loaded%m1(i,j))
                else
                    m1_reference = raw%m1(i,j)
                    ok = ok .and. within(m1_reference,loaded%m1(i,j),tol)
                end if
                if (.not. ok .and. failed == 0) failed = src
                call pairs%append(num(i)//","//num(j)//","//val(raw%gram(i,j))//","//val(loaded%gram(i,j))//","// &
                    val(raw%m1(i,j))//","//val(loaded%m1(i,j))//","//val(m1_reference)//","//json_logical(ok)//lf)
            end do
        end do
        call orbitals%finish_and_publish()
        call columns%finish_and_publish()
        call pairs%finish_and_publish()
        if (orbitals%error%code /= 0 .or. columns%error%code /= 0 .or. pairs%error%code /= 0) &
            problem = "Cannot publish readback tables"
    contains
        subroutine compare_column(ref,k,energy,slot,protected)
            type(radial_orbital_set), intent(in) :: ref
            integer, intent(in) :: k,slot
            real(real64), intent(in) :: energy
            logical, intent(in) :: protected
            logical :: same_energy,same_origin,passed
            logical, allocatable :: dp(:),dq(:)
            integer :: last,near
            real(real64), allocatable :: p(:),q(:)
            character(:), allocatable :: reference

            last = max(ref%last_grid_index(k),r%last_grid_index(slot))
            near = min(6,last)
            same_energy = .not. different(energy,orbital_energy_parameters(slot))
            same_origin = .not. different(ref%origin_parameters(k),r%origin_parameters(slot))
            associate(a => ref%large_components(:last,k), b => ref%small_components(:last,k), &
                x => r%large_components(:last,slot), y => r%small_components(:last,slot))
                dp = different(a,x)
                dq = different(b,y)
                p = abs(a-x)
                q = abs(b-y)
                if (protected) then
                    reference = "base_loaded"
                    passed = same_energy .and. same_origin .and. ref%last_grid_index(k) == r%last_grid_index(slot) &
                        .and. .not. any(dp) .and. .not. any(dq)
                else
                    reference = "merged_raw"
                    passed = same_energy .and. all(within(a,x,tol)) .and. all(within(b,y,tol)) .and. &
                        within(ref%origin_parameters(k),r%origin_parameters(slot),tol) .and. &
                        all(within(raw%moments(:,slot),loaded%moments(:,slot),tol)) .and. &
                        raw%nodes(slot) == loaded%nodes(slot)
                end if
            end associate
            if (.not. passed .and. failed == 0) failed = plan%output%source(slot)
            call columns%append(num(slot)//","//orbital_label(saved%n(slot),saved%kappa(slot))//","//reference//","// &
                num(ref%last_grid_index(k))//","//num(r%last_grid_index(slot))//","//val(ref%origin_parameters(k))//","// &
                val(r%origin_parameters(slot))//","//json_logical(same_energy)//","//json_logical(same_origin)//","// &
                num(count(dp))//","//num(count(dq))//","//num(findloc(dp,.true.,dim=1))//","//num(findloc(dq,.true.,dim=1))// &
                ","//num(maxloc(p,dim=1))//","//num(maxloc(q,dim=1))//","//val(maxval(p))//","//val(maxval(q))//","// &
                val(maxval(p(:near)))//","//val(maxval(q(:near)))//","// &
                val(ref%large_components(2,k))//","//val(ref%small_components(2,k))//","// &
                val(r%large_components(2,slot))//","//val(r%small_components(2,slot))//","//json_logical(passed)//lf)
        end subroutine
    end subroutine
end module orbital_readback
