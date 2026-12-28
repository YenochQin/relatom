# Refresh the revision even on incremental builds after a commit or checkout.
add_custom_target(relatom_revision
    COMMAND "${CMAKE_COMMAND}" -P "${CMAKE_CURRENT_SOURCE_DIR}/revision.cmake"
    BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/revision.inc"
    VERBATIM)

# Embed the object in libcore so installed and legacy clients keep the same link line.
add_library(relatom_version OBJECT relatom_version.f90)
add_dependencies(relatom_version relatom_revision)
target_include_directories(relatom_version PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
setup_fortran_modules(relatom_version)
