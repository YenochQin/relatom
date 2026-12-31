program wfn_estimator_main
    use wfn_estimator_run
    use debug_output_settings, only: angular_debug_unit
    use debug_selection, only: apply_debug
    use input_error_handling, only: close_output
    use application_config, only: cfg_text
    implicit none (type, external)
    type(calculation) :: job
    character(:), allocatable :: path

    call start(job)
    path = cfg_text("debug_file",trim(job%state_name)//".wfn-estimator.dbg")
    if (path==job%header_path) error stop "Header uses a reserved output name"
    call apply_debug(trim(job%state_name)//".wfn-estimator.dbg",path,angular_debug_unit)
    call estimate(job)
    if (allocated(path)) call preview_estimates()
    call orthogonalize_and_write(job)
    if (allocated(path)) then
        call close_output(angular_debug_unit,path)
        call job%report%output("Debug",path)
    end if
    call finish(job)
contains
    subroutine preview_estimates()
        use iso_fortran_env, only: output_unit
        use orbital_csf_basis, only: orbital_count
        use initial_orbital_source, only: orbital_source_description, orbital_from_file
        use initial_wavefunction_summary, only: write_orbital_table
        character(len(orbital_source_description)) :: sources(orbital_count)
        integer :: i

        sources = orbital_source_description(:orbital_count)
        do i=1,orbital_count
            if (orbital_from_file(i)) sources(i) = sources(i)(index(sources(i),"/",back=.true.)+1:)
        end do
        write(output_unit,"(a)") "Orbital estimates before orthogonalization"
        call write_orbital_table(output_unit,sources)
    end subroutine
end program wfn_estimator_main
