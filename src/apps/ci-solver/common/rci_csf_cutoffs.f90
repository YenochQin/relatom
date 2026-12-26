module rci_csf_cutoffs
    implicit none (type, external)

    ! The restart header and each assembly call use the same per-block cutoff.
    integer, pointer :: csf_cutoff_by_block(:) => null()
end module rci_csf_cutoffs
