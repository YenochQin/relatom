module isotope_sms_terms
    use sms_contraction, only: accumulate_term => contract_sms_term
    implicit none (type, external)
    private
    public :: accumulate_term
end module isotope_sms_terms
