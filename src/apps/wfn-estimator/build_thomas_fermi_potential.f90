module build_thomas_fermi_potential_interface
    use thomas_fermi_screening, only: build_thomas_fermi_potential => tabulate_potential
    implicit none (type, external)
    private
    public :: build_thomas_fermi_potential
end module build_thomas_fermi_potential_interface
