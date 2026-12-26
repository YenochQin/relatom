! Phase parity and dimensionless ratios on synthetic data only.
program scf_phase
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use grasp_parameters, only: r=>orbital_index_radix
    use scf_phase_analysis, only: parse_probe,valid_probe,phase_sign,label_sign,finite_ratio,energy_condition, &
        report_match, report_propagation
    use radial_grid_state, only: transformed_grid_step,radial_derivative_over_radius
    use radial_equation_coefficients, only: large_equation_coefficients, small_equation_coefficients
    use orbital_csf_basis, only: orbital_kappa
    implicit none (type,external)
    integer, parameter :: order(*) = [26,28,27,21,20,23,22,25,24]
    real(real64), parameter :: one=1.0_real64,zero=0.0_real64
    real(real64) :: terms(5)
    integer :: site(4),i
    logical :: ok
    character(28), parameter :: invalid(*) = [character(28) :: "","2:3:1:",":3:1:0","2:3:1:0:2","1:3:2:2", &
        "13:0:1:0","13:1:x:0","1:2:3:-1","1000000000000000000:3:1:0"]

    call parse_probe("13:6:21:20",site,ok)
    if (.not.ok.or..not.valid_probe(site,order,1000)) error stop "two partners"
    if (valid_probe([13,6,23,0],order,1000)) error stop "cannot flip target"
    if (valid_probe([13,6,22,0],order,1000)) error stop "cannot flip later orbital"
    if (valid_probe(site,order,10)) error stop "outside budget"
    if (.not.valid_probe([3,6,28,0],order,1000)) error stop "single partner"
    do i=1,size(invalid)
        call parse_probe(trim(invalid(i)),site,ok)
        if (ok) error stop "invalid selector accepted"
    end do
    if (phase_sign(21,[21,0])/=-1.or.phase_sign(23,[21,20])/=1) error stop "one electron parity"
    if (label_sign((21*r+21)*r+2,[21,0])/=1) error stop "direct diagonal"
    if (label_sign((21*r+20)*r+2,[21,0])/=-1) error stop "direct off diagonal"
    if (label_sign(((21*r+20)*r+23)*r+3,[21,20])/=1) error stop "paired exchange"
    if (label_sign(((21*r+20)*r+21)*r+3,[21,20])/=-1) error stop "odd exchange"
    terms = [one,-one,one,zero,zero]
    if (abs(energy_condition(terms,one)-3)>epsilon(one)) error stop "condition"
    if (energy_condition(terms,zero)>=0) error stop "zero denominator"
    if (finite_ratio(huge(one),tiny(one))>=0) error stop "overflow"
    if (finite_ratio(ieee_value(one,ieee_quiet_nan),one)>=0) error stop "nonfinite"
    call report_match(1,7,[8,8],[one,zero],[one,zero],-one,[one],[zero],[one],[zero])
    orbital_kappa(1) = -1
    transformed_grid_step = one
    radial_derivative_over_radius = 0
    large_equation_coefficients = 0
    small_equation_coefficients = 0
    call report_propagation(1,9)
end program
