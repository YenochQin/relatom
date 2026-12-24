! Synthetic spinors with constant integrands on two nonzero samples.
! Exercise both ways the damping routine hands off the previous target.
program correlation_phase_test
    use iso_fortran_env, only: real64
    use radial_grid_state, only: radial_point_count,radial_grid,radial_grid_derivative
    use radial_quadrature_weights, only: endpoint_weight,odd_interior_weight,middle_weight,shared_endpoint_weight
    use atomic_calculation_state, only: working_tolerance
    use orbital_csf_basis, only: orbital_count,orbital_kappa
    use scf_orbital_order, only: orbital_update_order
    use fixed_orbital_flags, only: is_orbital_fixed
    use correlation_orbital_flags, only: is_correlation_orbital
    use orbital_inversion_flags, only: suppress_radial_inversion
    use radial_wavefunctions, only: set=>current_radial_orbitals,allocate_radial_orbital_set
    use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_large_origin_parameter, &
        trial_orbital_last_grid_index
    use radial_status, only: radial_issue
    use scf_policy, only: policy_defaults,choice_length,configure_scf_policy
    use damp_orbital_update_interface, only: damp_orbital_update
    use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
    implicit none (type, external)
    real(real64), parameter :: one=1.0_real64,zero=0.0_real64,tol=1.e-12_real64
    integer :: status,signs(2),reversals
    type(radial_issue) :: issue
    character(choice_length) :: settings(size(policy_defaults))

    radial_point_count = 3
    radial_grid(:3) = [0,1,2]
    radial_grid_derivative = 1
    endpoint_weight = 0
    odd_interior_weight = 0
    middle_weight = 0
    shared_endpoint_weight = 0
    working_tolerance = 1.e-8_real64
    orbital_count = 2
    orbital_update_order(:2) = [1,2]
    orbital_kappa(:2) = -1
    suppress_radial_inversion(:2) = .true.
    is_orbital_fixed(:2) = .false.
    is_correlation_orbital(:2) = .true.
    call allocate_radial_orbital_set(set,2,status)
    if (status/=0) error stop "phase allocation"
    settings = policy_defaults
    settings(6) = "origin"
    call configure_scf_policy(settings,status)
    call run_case([0.8_real64,0.6_real64],[0.8_real64,0.6_real64],-one,zero)
    if (any(signs/=0).or.set%large_components(2,1)>0.or.set%origin_parameters(1)<0) error stop "origin control"

    settings = policy_defaults
    call configure_scf_policy(settings,status)
    if (status/=0) error stop "invalid phase policy"
    call run_case([0.8_real64,0.6_real64],[0.8_real64,0.6_real64],-one,zero)
    if (any(signs/=[1,1]).or.set%large_components(2,1)<0.or.set%origin_parameters(1)>0) error stop "continuous target"
    if (set%origin_parameters(2)>0.or.set%small_components(2,2)<0) error stop "other correlation column"
    ! The old Q contribution dominates: P alone would give the wrong sign.
    orbital_kappa(2) = 1
    call run_case([0.6_real64,0.8_real64],[0.6_real64,-0.8_real64],one,zero)
    if (signs(1)/=-1.or.set%origin_parameters(1)>0.or.abs(set%large_components(2,1)+0.6_real64)>tol.or. &
        abs(set%small_components(2,1)-0.8_real64)>tol) error stop "P/Q/origin reversal"
    call run_case([one,zero],[-one,zero],one,0.25_real64)
    if (signs(1)/=-1.or.set%large_components(2,1)<0.or.set%origin_parameters(1)>0) error stop "damped reference"
    call run_case([zero,one],[one,1.e-13_real64],-one,zero)
    if (signs(1)/=-2.or.set%large_components(2,1)>0) error stop "ambiguous overlap"
    is_correlation_orbital(1) = .false.
    call run_case([one,zero],[one,zero],-one,zero)
    if (any(signs/=0).or.set%large_components(2,1)>0) error stop "spectroscopic origin"
    is_correlation_orbital(1) = .true.
    is_orbital_fixed(2) = .true.
    orbital_kappa(2) = -1
    call run_case([one,zero],[one,zero],-one,zero)
    if (signs(2)/=0.or.set%origin_parameters(2)>0.or.set%small_components(2,2)<0) error stop "fixed partner"
    ! The first entry of a partial order may have an ID greater than its length.
    orbital_update_order(:2) = [2,1]
    is_orbital_fixed(2) = .false.
    set%large_components(2:3,2) = 0.6_real64
    trial_large_component(:3) = set%large_components(:3,2)
    trial_small_component(:3) = set%small_components(:3,2)
    call orthogonalize_same_kappa_orbitals(1,2,.false.,issue,phase_codes=signs(:1))
    if (issue%reason/="short_phase_buffer") error stop "short phase buffer accepted"
    call orthogonalize_same_kappa_orbitals(1,2,.false.,issue,phase_codes=signs)
    if (issue%stage/="".or.any(signs/=[0,1])) error stop "phase codes indexed by order"
contains
    subroutine run_case(old,new,origin,weight)
        real(real64), intent(in) :: old(2),new(2),origin,weight
        set%large_components = 0
        set%small_components = 0
        set%last_grid_index = 3
        set%large_components(2:3,1) = old(1)
        set%small_components(2:3,1) = old(2)
        set%large_components(2:3,2) = 0.6_real64
        set%small_components(2:3,2) = 0.8_real64
        if (is_orbital_fixed(2)) set%large_components(2:3,2) = 0
        set%origin_parameters = [one,-one]
        trial_large_component = 0
        trial_small_component = 0
        trial_large_component(2:3) = new(1)
        trial_small_component(2:3) = new(2)
        trial_large_origin_parameter = origin
        trial_orbital_last_grid_index = 3
        reversals = 0
        call damp_orbital_update(1,reversals,weight,issue)
        if (issue%stage/="") error stop "damping"
        call orthogonalize_same_kappa_orbitals(2,1,.false.,issue,phase_codes=signs)
        if (issue%stage/="") error stop "projection"
    end subroutine
end program
