module initial_orbital_source
    ! Module dependencies
    use grasp_parameters,   only: max_orbitals, max_path_length
    implicit none (type, external)

    ! Module state
    character(max_path_length) :: orbital_source_description(max_orbitals)
    logical :: orbital_from_file(max_orbitals)
end module initial_orbital_source
