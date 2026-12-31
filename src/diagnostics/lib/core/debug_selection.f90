module debug_selection
    use application_config, only: cfg_int, cfg_text, cfg_has, cfg_item, config_error, record_config
    implicit none (type, external)
    private
    public :: apply_debug
contains
    subroutine apply_debug(default_path,path,unit,v_slot)
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        character(*), intent(in) :: default_path
        integer, intent(inout) :: unit
        integer, optional, intent(in) :: v_slot
        character(:), allocatable, intent(out) :: path
        character(512) :: message
        integer :: status,i,slash
        character(:), allocatable :: flag
        character(24), parameter :: general(*) = [character(24) :: &
            "machine_constants","physical_constants","fndblk","hamiltonian","eigenvectors"]
        character(24), parameter :: angular(*) = [character(24) :: "lodcsl","t_coefficients","v_coefficients"]
        character(24), parameter :: radial(*) = [character(24) :: "radgrd","nucpot","lodrwf","i_integrals", &
            "slater_integrals","solve_progress","orbitals_each_solve","orbitals_each_scf","orbitals_converged", &
            "tfpot","exchange_composition","exchange_table","direct_composition","direct_table"]
        integer, parameter :: slots(*) = [1,2,3,4,10,22,23,24,25,26,27,28,29,30]

        if (cfg_int("debug")==0 .and. .not.cfg_has("debug_file")) return
        path = cfg_text("debug_file",default_path)
        slash = index(default_path,"/",back=.true.)
        if (cfg_has("debug_file") .and. path(1:1)/="/") path = default_path(:slash)//path
        call record_config("debug_file",path)
        open(newunit=unit,file=path,status="unknown",action="write",position="rewind", &
            iostat=status,iomsg=message)
        if (status/=0) call config_error("debug_file",trim(message))
        do i=1,cfg_int("debug")
            flag = cfg_text(cfg_item("debug",i))
            status = findloc(general,flag,dim=1)
            if (status>0) general_debug_flags(status) = .true.
            status = findloc(angular,flag,dim=1)
            ! The isotope and density readers use slot 2 for V diagnostics.
            if (status==3 .and. present(v_slot)) status = v_slot
            if (status>0) angular_debug_flags(status) = .true.
            status = findloc(radial,flag,dim=1)
            if (status>0) rmcdhf_debug_flags(slots(status)) = .true.
        end do
    end subroutine
end module debug_selection
