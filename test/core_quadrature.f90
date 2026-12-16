program core_quadrature
    implicit none (type, external)

    call setup
    call runtest
    call origin_domain

contains

    subroutine runtest
        use grasp_parameters, only: radial_workspace_capacity
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, &
            radial_workspace_capacity, radial_grid, radial_grid_scale, radial_grid_derivative, radial_derivative_over_radius
        use radial_quadrature_workspace, only: radial_workspace_capacity, integration_last_index, radial_workspace_a
        use radial_quadrature, only: integrate_radial_grid
        use, intrinsic :: iso_fortran_env, only: real64


        integer :: i
        real(real64) :: result

        ! Integrate exp(-2x) from 0 to infinity. Expected result is 1/2.
        do i = 1, radial_workspace_capacity
            radial_workspace_a(i) = exp(-2*radial_grid(i)) * radial_grid_derivative(i)
        end do
        call integrate_radial_grid(result)

        print *, "RESULT from QUAD", result
        print *, "expected        ", 0.5_real64
        print *, "difference      ", abs(result - 0.5_real64)

        if(abs(result - 0.5_real64) > 1e-12_real64) then
            stop 1
        end if
    end subroutine runtest

    subroutine origin_domain
        use iso_fortran_env, only: real64
        use ieee_arithmetic, only: ieee_is_finite
        use radial_grid_state, only: radial_grid, radial_grid_derivative, transformed_grid_step
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)
        integer :: i
        real(real64) :: result, ratio, expected
        real(real64), parameter :: scale = 1.0e-280_real64

        transformed_grid_step = 1.0_real64
        call initialize_radial_stencil_weights
        integration_last_index = 6
        radial_grid(:6) = [(real(i,real64),i=0,5)]
        radial_grid_derivative(:6) = 1.0_real64
        radial_workspace_a(:6) = -scale*radial_grid(:6)**2
        call integrate_radial_grid(result)
        if (.not. ieee_is_finite(result) .or. abs(result/scale + 125.0_real64/3) > 1.e-12_real64) &
            error stop "lost small integrable origin"
        do i=1,2
            ratio = 0.5_real64**i
            radial_workspace_a(:6) = [0.0_real64,1.0_real64,ratio,0.0_real64,0.0_real64,0.0_real64]*scale
            call integrate_radial_grid(result)
            expected = 0.5_real64 + (224 + 1024*ratio)/720
            if (.not. ieee_is_finite(result) .or. abs(result/scale-expected) > 1.e-13_real64) &
                error stop "non-integrable origin extrapolated"
        end do
        radial_workspace_a(:6) = scale*[0,1,-1,2,-2,1]
        call integrate_radial_grid(result)
        if (abs(result/scale - 0.5_real64) > 1.e-13_real64) error stop "unpaired samples"
        radial_workspace_a(:6) = 0.0_real64
        call integrate_radial_grid(result)
        if (abs(result) > 0.0_real64) error stop "empty integrand"
    end subroutine origin_domain

    subroutine setup
        use grasp_parameters, only: max_radial_points
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, &
            radial_workspace_capacity, radial_grid, radial_grid_scale, radial_grid_derivative, radial_derivative_over_radius
        use radial_quadrature_workspace, only: radial_workspace_capacity, integration_last_index, radial_workspace_a
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid
        use, intrinsic :: iso_fortran_env, only: real64

        transformed_grid_step = 5.0e-2_real64
        radial_grid_scale = 2.0e-6_real64
        asymptotic_grid_step = 0.0_real64
        radial_point_count = max_radial_points
        integration_last_index = max_radial_points

        call initialize_radial_stencil_weights
        call initialize_radial_grid
    end subroutine setup

end program core_quadrature
