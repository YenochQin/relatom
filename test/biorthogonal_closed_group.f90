program biorthogonal_closed_group
    use iso_fortran_env, only: real64
    use biorthogonal_subshell_layout, only: kappa_by_group
    use transfer_powers, only: scale_core,capacity
    implicit none (type,external)
    real(real64) :: rotation(2,2), vectors(2,1)

    ! Two closed subshells with |kappa|=2, no active shell or descriptor lookup.
    kappa_by_group(1) = -2
    if (capacity(1)/=4) error stop "Closed subshell capacity"
    rotation = 0.0_real64
    rotation(1,1) = 0.5_real64
    rotation(2,2) = 0.25_real64
    vectors(:,1) = [1.0_real64,-2.0_real64]
    call scale_core(1,2,rotation,vectors)
    if (any(abs(vectors(:,1)-[1.0_real64,-2.0_real64]/4096.0_real64)>0.0_real64)) &
        error stop "Closed subshell scaling"
    call scale_core(1,0,rotation,vectors)
    if (any(abs(vectors(:,1)-[1.0_real64,-2.0_real64]/4096.0_real64)>0.0_real64)) &
        error stop "Empty core scaling"
end program
