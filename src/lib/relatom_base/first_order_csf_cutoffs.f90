! Stores the CSF cutoff used by first-order restrictions.
module first_order_csf_cutoffs
    implicit none (type, external)

    ! Module state
    logical :: use_first_order_csf_perturbation
    integer :: first_order_csf_cutoff
end module first_order_csf_cutoffs
