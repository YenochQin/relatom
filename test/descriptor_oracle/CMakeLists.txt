# Historical readers are test oracles only; never linked into production applications.
add_library(csf_text_oracle STATIC subshell_term_table.f90 csf_text_oracle_coupling_data.f90 cslh.f90 lodcsh.f90 lodcsh2.f90 setcsll.f90
    prsrsl.f90 prsrcn.f90 parsjl.f90)
retire_fortran_modules("csf_text_oracle" csf_byte_packing)
set_fortran_module_path(csf_text_oracle)
target_link_libraries_Fortran(csf_text_oracle PRIVATE core relatom_base)
if(TARGET spin-angular)
    add_executable(csf_descriptor_verify csf_descriptor_verify.f90)
    set_fortran_module_path(csf_descriptor_verify)
    set_target_properties(csf_descriptor_verify PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/bin")
    target_link_libraries_Fortran(csf_descriptor_verify PRIVATE csf_text_oracle core relatom_base)
endif()
