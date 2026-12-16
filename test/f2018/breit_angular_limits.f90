! Cross-check all signed kappa combinations against the two triangle inequalities.
program breit_angular_limits
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use breit_radial_rank_ranges, only: breit_rank_bounds
    use breit_radial_weights, only: calculate_breit_radial_integral_coefficients
    use log_factorial_table, only: initialize_log_factorial_table
    use relativistic_three_j, only: relativistic_three_j_value
    use build_breit_bessel_kernels_interface, only: build_breit_bessel_kernels
    use breit_frequency_scale, only: transverse_photon_frequency_scale
    use orbital_csf_basis, only: orbital_energy_parameters
    use bessel_function_workspace, only: breit_phi_minus_one, breit_psi_minus_one
    use atomic_calculation_state, only: speed_of_light_au, working_tolerance
    use radial_grid_state, only: radial_grid, radial_point_count
    use debug_output_settings, only: rmcdhf_debug_flags
    implicit none (type, external)

    integer :: a,b,c,d,first,count,exchange,number,kind_d,kind_e,orders(4),i,k,unit
    real(real64) :: weights(12), symbol(4), expected(4), reference(2,7), actual(2,7)
    character(1024) :: path

    do a = -11,10
        if (a == 0) cycle
        do b = -11,10
            if (b == 0) cycle
            do c = -11,10
                if (c == 0) cycle
                do d = -11,10
                    if (d == 0) cycle
                    call breit_rank_bounds([1,2,3,4],2*[a,b,c,d],2*abs([a,b,c,d]), &
                        first,count,exchange,number,kind_d,kind_e)
                    call verify(a,b,c,d,first,count,kind_d)
                    call verify(a,b,d,c,exchange,number,kind_e)
                end do
            end do
        end do
    end do

    ! Independent Racah factorial sum for (21/2 K 21/2; 1/2 0 -1/2).
    call initialize_log_factorial_table()
    orders = [1,9,17,21]
    symbol = [0.009700968496029852_real64,0.025105713973425297_real64, &
        0.04149659776550757_real64,0.07331548922076432_real64]
    expected = [44.091097308488614_real64,6.562258868568312_real64,5.2729574931054835_real64,10.901850266413856_real64]
    do i = 1,4
        k = orders(i)
        if (.not. (abs(relativistic_three_j_value(-11,k,-11)-symbol(i)) < 1.0e-13_real64)) error stop "3j"
        call calculate_breit_radial_integral_coefficients(weights,[1,2,1,2],[-22,-22,-22,-22],k,k,3,1)
        if (.not. (abs(weights(1)/expected(i)-1.0_real64) < 1.0e-12_real64)) error stop "high-l direct weight"
        if (any(abs(weights(2:)) > 0.0_real64)) error stop "unexpected direct weight"
    end do

    speed_of_light_au = 137.0_real64
    working_tolerance = 1.0e-12_real64
    transverse_photon_frequency_scale = 1.0_real64
    rmcdhf_debug_flags = .false.
    orbital_energy_parameters(1:2) = [0.0_real64,speed_of_light_au]
    radial_point_count = 8
    radial_grid(1) = 0.0_real64
    call get_command_argument(1,path)
    open(newunit=unit,file=path,status="old",action="read")
    do k = 0,22
        do i = 1,7
            read(unit,*) a,radial_grid(i+1),reference(:,i)
            if (a /= k) error stop "reference order"
        end do
        call build_breit_bessel_kernels(1,2,1,1,k)
        actual(1,:) = breit_phi_minus_one(1,1,2:8)
        actual(2,:) = breit_psi_minus_one(1,1,2:8)
        if (.not. all(ieee_is_finite(actual))) error stop "nonfinite Bessel kernel"
        if (any(abs(actual-reference) > 2.0e-12_real64*max(1.0_real64,abs(reference)))) error stop "Bessel kernel"
    end do
    close(unit)
contains
    subroutine verify(p,q,r,s,start,length,channel)
        integer, intent(in) :: p,q,r,s,start,length,channel
        integer :: l(4),pairs(4),tensor,nu,mask,observed

        pairs = [p,q,r,s]
        l = merge(pairs,-pairs-1,pairs>0)
        mask = 0
        do tensor = 1,21
            if (abs(abs(p)-abs(r)) > tensor .or. abs(p)+abs(r)-1 < tensor) cycle
            if (abs(abs(q)-abs(s)) > tensor .or. abs(q)+abs(s)-1 < tensor) cycle
            do nu = tensor-1,tensor+1
                if (mod(nu+l(1)+l(3),2) /= 1 .or. mod(nu+l(2)+l(4),2) /= 1) cycle
                mask = ibset(mask,nu)
            end do
        end do
        observed = 0
        if (length < 0 .or. length > 12) error stop "order count"
        do nu = start,start+2*(length-1),2
            observed = ibset(observed,nu)
        end do
        if (mask /= observed .or. ((channel < 0) .neqv. (mask == 0))) error stop "incorrect angular range"
    end subroutine verify
end program breit_angular_limits
