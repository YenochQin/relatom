! One fixed-width packet per rank. Never reduce a potentially overflowing signed sum.
module ci_assembly_counts
    use iso_fortran_env, only: int64
    use memory_arithmetic, only: checked_add
    implicit none (type, external)
    private
    integer, parameter, public :: n_counts=16, stored=1, one_body=2, slater=3, t_terms=4, v_terms=5, &
        breit_terms=6, core_terms=7, vp=8, kinetic=9, vinti=10, first_breit=11
    integer(int64), public :: local_counts(n_counts) = 0
    public :: count_sum, combine_counts, capture_counts

    ! T, V, active SMS (subset of V), then Breit +1..+6 and -1..-6.
    integer, parameter, public :: channels=15
    type, public :: ci_row_counts
        integer(int64) :: terms(channels)=0, dependent_terms(channels)=0
        integer(int64) :: pairs=0, with_t=0, with_sms=0, both=0, dependent=0, invariant_stored=0
        integer(int64) :: outside=0, nonzero_outside=0, dependent_outside=0, longest=0
    contains
        procedure :: record_pair
        procedure :: write_row
    end type
contains
    elemental integer(int64) function count_sum(a,b) result(total)
        integer(int64), intent(in) :: a,b
        total = checked_add(a,b)
        if (total < 0) error stop "Invalid or overflowing CI count"
    end function

    subroutine capture_counts(rank,ranks,entries,nt,nv,nb,ncore)
        use breit_integral_tables, only: breit_integral_counts
        use coulomb_integral_table, only: coulomb_integral_count
        use kinetic_energy_integral_table, only: kinetic_integral_count
        use vinti_integral_table, only: vinti_integral_count
        use vacuum_polarization_integral_table, only: vacuum_polarization_integral_count
        use distributed_slater_integrals, only: local_slater_integral_values, rk_local_count
        use hamiltonian_correction_flags, only: include_normal_mass_shift, include_specific_mass_shift, &
            include_vacuum_polarization
        integer, intent(in) :: rank,ranks
        integer(int64), intent(in) :: entries,nt,nv,nb,ncore

        local_counts = 0
        local_counts(stored) = entries
        local_counts(one_body) = coulomb_integral_count
        local_counts(slater) = rk_local_count(size(local_slater_integral_values,kind=int64),rank,ranks)
        local_counts(t_terms:core_terms) = [nt,nv,nb,ncore]
        if (include_vacuum_polarization) local_counts(vp) = vacuum_polarization_integral_count
        if (include_normal_mass_shift) local_counts(kinetic) = kinetic_integral_count
        if (include_specific_mass_shift) local_counts(vinti) = vinti_integral_count
        local_counts(first_breit:) = breit_integral_counts
    end subroutine

    pure subroutine combine_counts(part,total,maximum)
        integer(int64), intent(in) :: part(:,:)
        integer(int64), intent(out) :: total(n_counts),maximum
        integer :: rank
        if (size(part,1)/=n_counts .or. size(part,2)<1) error stop "Invalid CI count layout"
        total = 0
        do rank=1,size(part,2)
            total = count_sum(total,part(:,rank))
        end do
        maximum = maxval(part(stored,:))
    end subroutine

    pure subroutine record_pair(self,terms,diagonal,kept,nonzero)
        class(ci_row_counts), intent(inout) :: self
        integer(int64), intent(in) :: terms(channels)
        logical, intent(in) :: diagonal,kept,nonzero
        logical :: t,sms,reassemble
        integer(int64) :: length
        integer :: k

        if (terms(3)>terms(2) .or. (diagonal.and..not.kept)) error stop "Invalid CI pair"
        t = terms(1)>0
        sms = terms(3)>0
        reassemble = diagonal .or. t .or. sms .or. any(terms(10:)>0)
        self%terms = count_sum(self%terms,terms)
        length = 0
        do k=1,channels
            if (k/=3) length = count_sum(length,terms(k))
        end do
        self%longest = max(self%longest,length)
        self%pairs = count_sum(self%pairs,1_int64)
        if (t) self%with_t = count_sum(self%with_t,1_int64)
        if (sms) self%with_sms = count_sum(self%with_sms,1_int64)
        if (t.and.sms) self%both = count_sum(self%both,1_int64)
        if (reassemble) then
            self%dependent = count_sum(self%dependent,1_int64)
            self%dependent_terms = count_sum(self%dependent_terms,terms)
        else if (kept) then
            self%invariant_stored = count_sum(self%invariant_stored,1_int64)
        end if
        if (.not.kept .and. length>0) then
            self%outside = count_sum(self%outside,1_int64)
            if (nonzero) self%nonzero_outside = count_sum(self%nonzero_outside,1_int64)
            if (reassemble) self%dependent_outside = count_sum(self%dependent_outside,1_int64)
        end if
    end subroutine

    subroutine write_row(self,unit,block,rank,ranks,row,entries)
        class(ci_row_counts), intent(in) :: self
        integer, intent(in) :: unit,block,rank,ranks,row,entries
        if (self%pairs/=row) error stop "Incomplete CI row measurement"
        write(unit,'(a,*(1x,i0))') "CI_ROW_V1",block,rank,ranks,row,entries,self%with_t,self%with_sms,self%both, &
            self%dependent,self%invariant_stored,self%outside,self%nonzero_outside,self%dependent_outside,self%longest, &
            self%terms,self%dependent_terms
    end subroutine
end module ci_assembly_counts
