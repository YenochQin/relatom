! Combine two ISOTOPE state reports and nuclear data into a line isotope shift.
program isotope_line_shift_main
    use terminal_output, only: startup_rule
    use run_report, only: terminal_report, stage_input, stage_output
    use input_error_handling, only: flush_answer_prompt, fail_input_answer
    ! Module dependencies
    use calculation_state_files, only: state_name_length, state_pair_output_path, read_state_pair, &
        isotope_shift_report_path, lsj_label_path
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use nucleus_data_format, only: nucleus_data, nucleus_data_filename
    use nucleus_data_input, only: load_nucleus_data
    use run_timer, only: begin_run_timer, finish_run_timer
    use program_banners, only: isotope_line_shift_startup
    implicit none (type, external)
    type(terminal_report) :: report
    integer :: isotope_shift_output_unit, input_status, close_status
    character(512) :: close_message
    integer(int64) :: start_clock_count
    integer :: first_level_index,second_level_index,first_lsj_index,second_lsj_index,use_lsj_labels,max_label_length, &
        first_label_width,second_label_width
    integer :: radial_moment_index
    integer :: first_state_level_count,second_state_level_count,first_lsj_count,second_lsj_count,first_level_numbers(500), &
        second_level_numbers(500),first_lsj_level_numbers(500), &
        & second_lsj_level_numbers(500)
    integer :: use_relativistic_mass_terms,has_fitted_field_factors

    real(real64) :: first_energies_hartree(500),first_nms_factors(500),first_sms_factors(500),first_mass_factors(500), &
        first_field_data(6,500),first_linear_field_factors(500),first_quadratic_field_factors(500)
    real(real64) :: isotope_1_rms_radius_fm,isotope_1_skin_thickness_fm,isotope_1_fermi_omega,isotope_1_beta20, &
        isotope_1_beta40, isotope_1_radial_moments(4)
    real(real64) :: isotope_2_rms_radius_fm,isotope_2_skin_thickness_fm,isotope_2_fermi_omega,isotope_2_beta20, &
        isotope_2_beta40, isotope_2_radial_moments(4)

    real(real64) :: second_energies_hartree(500),second_nms_factors(500),second_sms_factors(500),second_mass_factors(500), &
        second_field_data(6,500),second_linear_field_factors(500),second_quadratic_field_factors(500)
    real(real64) :: line_wavenumber_cm, scaling_law_nms, nms_scaling_factor, isotope_1_mass_u, isotope_2_mass_u, &
        input_delta_r2_fm2, line_mass_shift,line_linear_field_factor,line_quadratic_field_factor, &
        first_radial_field_shifts(500),second_radial_field_shifts(500)
    real(real64) :: line_isotope_shift
    real(real64) :: line_field_shift
    real(real64) :: line_f0, line_f2, line_f4, line_f6, reference_f0, reference_f2, moment_linearity_per_mille
    real(real64) :: reference_linear_field_factor, reference_quadratic_field_factor, corrected_linearity_per_mille

    real(real64), parameter :: hartree_to_wavenumber_cm = 219474.63136320_real64   ! CODATA 2018
    real(real64), parameter :: mev_to_ghz = 241.798926_real64
    real(real64) :: ordered_inverse_mass_difference, ordered_delta_r2_fm2
    real(real64) :: nuclear_charge

    character(state_name_length+1) :: first_state_name, second_state_name
    character(:), allocatable :: first_isotope_report_path, second_isotope_report_path, line_shift_report_path, &
        first_lsj_path, second_lsj_path
    character(len=11) :: first_level_symmetries(500),second_level_symmetries(500)
    character(len=4) :: report_mode,first_lsj_j_text(500),second_lsj_j_text(500)
    character(len=3) :: output_unit_name
    character(len=1) :: default_settings_choice,ci_source_choice,relativistic_mass_choice,fitted_factors_choice, &
        radial_moment_model_choice,first_lsj_parities(500),second_lsj_parities(500)
    character(len=200) :: first_lsj_labels(500),second_lsj_labels(500),first_level_label,second_level_label
    character(len=200) :: mass_heading_ghz,mass_heading_mhz,mass_heading_mev
    character(len=200) :: mass_lsj_heading_ghz,mass_lsj_heading_mhz,mass_lsj_heading_mev
    character(len=200) :: moment_heading_ghz,moment_heading_mhz,moment_heading_mev
    character(len=200) :: moment_lsj_heading_ghz,moment_lsj_heading_mhz,moment_lsj_heading_mev
    character(len=200) :: corrected_heading_ghz,corrected_heading_mhz,corrected_heading_mev
    character(len=200) :: corrected_lsj_heading_ghz,corrected_lsj_heading_mhz,corrected_lsj_heading_mev
    character(len=200) :: shift_heading_ghz,shift_heading_mhz,shift_heading_mev
    character(len=200) :: shift_lsj_heading_ghz,shift_lsj_heading_mhz,shift_lsj_heading_mev
    character(len=50) :: mass_row_format,moment_row_format,moment_linearity_row_format,corrected_row_format, &
        corrected_linearity_row_format,shift_row_format
    character(len=50) :: mass_lsj_row_format,moment_lsj_row_format,moment_linearity_lsj_format,corrected_lsj_row_format, &
        corrected_linearity_lsj_format,shift_lsj_row_format
    character(len=200) :: upper_level_heading,lower_level_heading

    logical :: first_lsj_exists,second_lsj_exists

    call begin_run_timer (start_clock_count, "isotope-line-shift", startup=isotope_line_shift_startup, defer_rule=.true.)
    mass_heading_ghz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",3X,"NMS-S (GHz u)" &
        &,6X,"NMS (GHz u)",6X,"SMS (GHz u)",8X,"MS (GHz u)")'
    mass_lsj_heading_ghz = '(1X,a,5X,a,5X,"Energy (cm-1)",3X,"NMS-S (GHz u)" &
        &,6X,"NMS (GHz u)",6X,"SMS (GHz u)",8X,"MS (GHz u)")'
    mass_heading_mhz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",3X,"NMS-S (MHz u)" &
        &,6X,"NMS (MHz u)",6X,"SMS (MHz u)",8X,"MS (MHz u)")'
    mass_lsj_heading_mhz = '(1X,a,5X,a,5X,"Energy (cm-1)",3X,"NMS-S (MHz u)" &
        &,6X,"NMS (MHz u)",6X,"SMS (MHz u)",8X,"MS (MHz u)")'
    mass_heading_mev = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",3X,"NMS-S (meV u)" &
        &,6X,"NMS (meV u)",6X,"SMS (meV u)",8X,"MS (meV u)")'
    mass_lsj_heading_mev = '(1X,a,5X,a,5X,"Energy (cm-1)",3X,"NMS-S (meV u)" &
        &,6X,"NMS (meV u)",6X,"SMS (meV u)",8X,"MS (meV u)")'

    moment_heading_ghz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,3X,"F0 (GHz fm-2)",5X,"F2 (GHz fm-4)",5X,"F4 (GHz fm-6)",5X,"F6 (GHz fm-8)",5X,"Lin. dep. (per mille)")'
    moment_lsj_heading_ghz = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,3X,"F0 (GHz fm-2)",5X,"F2 (GHz fm-4)",5X,"F4 (GHz fm-6)",5X,"F6 (GHz fm-8)",5X,"Lin. dep. (per mille)")'
    moment_heading_mhz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,3X,"F0 (MHz fm-2)",5X,"F2 (MHz fm-4)",5X,"F4 (MHz fm-6)",5X,"F6 (MHz fm-8)")'
    moment_lsj_heading_mhz = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,3X,"F0 (MHz fm-2)",5X,"F2 (MHz fm-4)",5X,"F4 (MHz fm-6)",5X,"F6 (MHz fm-8)")'
    moment_heading_mev = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,3X,"F0 (meV fm-2)",5X,"F2 (meV fm-4)",5X,"F4 (meV fm-6)",5X,"F6 (meV fm-8)")'
    moment_lsj_heading_mev = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,3X,"F0 (meV fm-2)",5X,"F2 (meV fm-4)",5X,"F4 (meV fm-6)",5X,"F6 (meV fm-8)")'

    corrected_heading_ghz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (GHz fm-2)",1X,"F0VED1 (GHz fm-4)",3X,"Lin. dep. (per mille)")'
    corrected_lsj_heading_ghz = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (GHz fm-2)",1X,"F0VED1 (GHz fm-4)",3X,"Lin. dep. (per mille)")'
    corrected_heading_mhz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (MHz fm-2)",1X,"F0VED1 (MHz fm-4)")'
    corrected_lsj_heading_mhz = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (MHz fm-2)",1X,"F0VED1 (MHz fm-4)")'
    corrected_heading_mev = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (meV fm-2)",1X,"F0VED1 (meV fm-4)")'
    corrected_lsj_heading_mev = '(1X,a,5X,a,5X,"Energy (cm-1)" &
        &,1X,"F0VED0 (meV fm-2)",1X,"F0VED1 (meV fm-4)")'

    shift_heading_ghz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",6X,"MS (GHz)",9X,"FS (GHz)",10X,"IS (GHz)")'
    shift_lsj_heading_ghz = '(1X,a,5X,a,5X,"Energy (cm-1)",6X,"MS (GHz)",9X,"FS (GHz)",10X,"IS (GHz)")'
    shift_heading_mhz = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",6X,"MS (MHz)",9X,"FS (MHz)",10X,"IS (MHz)")'
    shift_lsj_heading_mhz = '(1X,a,5X,a,5X,"Energy (cm-1)",6X,"MS (MHz)",9X,"FS (MHz)",10X,"IS (MHz)")'
    shift_heading_mev = '(1X,"Upper level",5X,"Lower level",5X,"Energy (cm-1)",6X,"MS (meV)",9X,"FS (meV)",10X,"IS (meV)")'
    shift_lsj_heading_mev = '(1X,a,5X,a,5X,"Energy (cm-1)",6X,"MS (meV)",9X,"FS (meV)",10X,"IS (meV)")'


    mass_row_format = "(i4,a13,i3,a12,f12.2,4es18.7e3)"
    mass_lsj_row_format = "(a,a10,a,a10,f12.2,4es18.7e3)"
    moment_row_format = "(i4,a13,i3,a12,f12.2,4es18.7e3)"
    moment_lsj_row_format = "(a,a10,a,a10,f12.2,4es18.7e3)"
    moment_linearity_row_format = "(i4,a13,i3,a12,f12.2,4es18.7e3,f18.7)"
    moment_linearity_lsj_format = "(a,a10,a,a10,f12.2,4es18.7e3,f18.7)"

    corrected_row_format = "(i4,a13,i3,a12,f12.2,2es18.7e3)"
    corrected_lsj_row_format = "(a,a10,a,a10,f12.2,2es18.7e3)"
    corrected_linearity_row_format = "(i4,a13,i3,a12,f12.2,2es18.7e3,f18.7)"
    corrected_linearity_lsj_format = "(a,a10,a,a10,f12.2,2es18.7e3,f18.7)"

    shift_row_format = "(i4,a13,i3,a12,f12.2,3es18.7e3)"
    shift_lsj_row_format = "(a,a10,a,a10,f12.2,3es18.7e3)"

    write (output_unit, "(a)") "Output file: <upper>.<lower>.fi or <upper>.<lower>.cifi", startup_rule

    ! Read the requested units and options.
    write(output_unit,*)
    call read_choice("Default settings (y/n)?:", default_settings_choice, ["y","n"])
    call read_state_pair(first_state_name, second_state_name, roles=[character(11) :: "Upper state", "Lower state"])
    call read_choice("Resulting isotope shifts from CI calculations (y/n)?:", ci_source_choice, ["y","n"])
    call read_choice("Have electronic factors been calculated (y/n)?:", fitted_factors_choice, ["y","n"])

    radial_moment_model_choice = "n"
    if (default_settings_choice == "y") then
        report_mode = "both"
        output_unit_name = "GHz"
        relativistic_mass_choice = "y"
    else
        call read_choice("Compute IS parameters (para), IS energies (ener) or both (both)?:", &
            report_mode, ["para","ener","both"])
        call read_choice("Units (GHz, MHz or meV)?:", output_unit_name, ["GHz","MHz","meV"])
        call read_choice("Use relativistically corrected mass shift parameters (y/n)?:", relativistic_mass_choice, ["y","n"])
        if (report_mode /= "para") call read_choice("Use sophisticated model for radial moments (y/n)?:", &
            radial_moment_model_choice, ["y","n"])
    end if

    if ((report_mode=="ener").or.(report_mode=="both")) then
        if(radial_moment_model_choice=="y") then
            write(output_unit,*) "Data for isotope 1"
            write(output_unit,*) "Enter mass(amu),rms radius, t, omega, b20, b40: "
            call flush_answer_prompt()
            read(*,*,iostat=input_status) &
                isotope_1_mass_u,isotope_1_rms_radius_fm,isotope_1_skin_thickness_fm,isotope_1_fermi_omega, &
                isotope_1_beta20,isotope_1_beta40
            if (input_status /= 0) call fail_input_answer(input_status, "isotope 1 mass and parameters")
            write (output_unit, "(a)") ""
            write(output_unit,*) "Data for isotope 2"
            write(output_unit,*) "Enter mass(amu),rms radius, t, omega, b20, b40: "
            call flush_answer_prompt()
            read(*,*,iostat=input_status) &
                isotope_2_mass_u,isotope_2_rms_radius_fm,isotope_2_skin_thickness_fm,isotope_2_fermi_omega, &
                isotope_2_beta20,isotope_2_beta40
            if (input_status /= 0) call fail_input_answer(input_status, "isotope 2 mass and parameters")
            write (output_unit, "(a)") ""
        else if(radial_moment_model_choice=="n") then
            write(output_unit,*) "Mass of isotope 1 (in amu)?: "
            call flush_answer_prompt()
            read(*,*,iostat=input_status) isotope_1_mass_u
            if (input_status /= 0) call fail_input_answer(input_status, "isotope 1 mass and parameters")
            write (output_unit, "(a)") ""
            write(output_unit,*) "Mass of isotope 2 (in amu)?: "
            call flush_answer_prompt()
            read(*,*,iostat=input_status) isotope_2_mass_u
            if (input_status /= 0) call fail_input_answer(input_status, "isotope 2 mass and parameters")
            write (output_unit, "(a)") ""
            write(output_unit,*) "d<r^2> (isotope 1 - isotope 2) (in fm^2)?: "
            call flush_answer_prompt()
            read(*,*,iostat=input_status) input_delta_r2_fm2
            if (input_status /= 0) call fail_input_answer(input_status, "isotope radius difference")
            write (output_unit, "(a)") ""
            ordered_delta_r2_fm2 = input_delta_r2_fm2
            if (isotope_1_mass_u < isotope_2_mass_u) ordered_delta_r2_fm2 = -input_delta_r2_fm2
        end if
        if (.not. (isotope_1_mass_u > 0.0_real64 .and. isotope_2_mass_u > 0.0_real64)) &
            call input_failure("isotope masses must be positive")
        ordered_inverse_mass_difference = -abs(isotope_2_mass_u-isotope_1_mass_u)/(isotope_1_mass_u*isotope_2_mass_u)
    end if

    ! Resolve the two state reports and the transition output path.

    first_lsj_path = lsj_label_path(first_state_name, ci_source_choice == "y")
    second_lsj_path = lsj_label_path(second_state_name, ci_source_choice == "y")
    first_isotope_report_path = isotope_shift_report_path(first_state_name, ci_source_choice == "y")
    second_isotope_report_path = isotope_shift_report_path(second_state_name, ci_source_choice == "y")
    if(ci_source_choice=="y") then
        line_shift_report_path = state_pair_output_path(first_state_name, second_state_name, ".cifi")
    else
        line_shift_report_path = state_pair_output_path(first_state_name, second_state_name, ".fi")
    end if

    ! Select the output units and the supported field-shift terms.

    if(relativistic_mass_choice=="y") then
        use_relativistic_mass_terms = 1
    else
        use_relativistic_mass_terms = 0
    end if

    if(fitted_factors_choice=="y") then
        has_fitted_field_factors = 1
    else
        has_fitted_field_factors = 0
    end if

    ! Load the electronic factors for each state.

    use_lsj_labels = 0
    first_lsj_count = 0
    second_lsj_count = 0
    inquire(file=first_lsj_path, exist=first_lsj_exists)
    inquire(file=second_lsj_path, exist=second_lsj_exists)
    call report%stage(stage_input)
    call report%field("Upper report", first_isotope_report_path)
    call report%field("Lower report", second_isotope_report_path)
    call report%field("Mixing source", merge("CI   ", "MCDHF", ci_source_choice == "y"))
    call report%field("Report mode", report_mode)
    call report%field("Units", output_unit_name)
    call report%field("Fitted factors", merge("Yes", "No ", has_fitted_field_factors == 1))
    call report%field("Relativistic MS", merge("Yes", "No ", use_relativistic_mass_terms == 1))
    if (report_mode /= "para") then
        call input_value("Mass 1 (u)", isotope_1_mass_u)
        call input_value("Mass 2 (u)", isotope_2_mass_u)
        if (radial_moment_model_choice == "y") then
            call report%field("Radial moments", "Nuclear model")
            call input_value("RMS 1 (fm)", isotope_1_rms_radius_fm)
            call input_value("RMS 2 (fm)", isotope_2_rms_radius_fm)
            call input_value("t 1 (fm)", isotope_1_skin_thickness_fm)
            call input_value("t 2 (fm)", isotope_2_skin_thickness_fm)
            call input_value("Omega 1", isotope_1_fermi_omega)
            call input_value("Omega 2", isotope_2_fermi_omega)
            call input_value("Beta20 1", isotope_1_beta20)
            call input_value("Beta20 2", isotope_2_beta20)
            call input_value("Beta40 1", isotope_1_beta40)
            call input_value("Beta40 2", isotope_2_beta40)
        else
            call input_value("d<r^2> (fm^2)", input_delta_r2_fm2)
        end if
    end if
    if(first_lsj_exists.and.second_lsj_exists) then
        call report%field("Upper LSJ", first_lsj_path)
        call report%field("Lower LSJ", second_lsj_path)
        use_lsj_labels = 1
        call read_lsj_report(first_lsj_path,first_lsj_count,first_lsj_level_numbers,first_lsj_j_text,first_lsj_parities, &
            first_lsj_labels,first_label_width)
        call read_lsj_report(second_lsj_path,second_lsj_count,second_lsj_level_numbers,second_lsj_j_text,second_lsj_parities, &
            second_lsj_labels,second_label_width)
        max_label_length = max(first_label_width,second_label_width)
        upper_level_heading = "Upper level                                                   "
        lower_level_heading = "Lower level                                                   "

    end if

    call read_isotope_shift_report(first_isotope_report_path,output_unit_name,has_fitted_field_factors, &
        use_relativistic_mass_terms,first_state_level_count,first_level_numbers,first_level_symmetries,first_energies_hartree, &
        first_nms_factors,first_sms_factors,first_mass_factors,first_field_data)

    call read_isotope_shift_report(second_isotope_report_path,output_unit_name,has_fitted_field_factors, &
        use_relativistic_mass_terms,second_state_level_count,second_level_numbers,second_level_symmetries, &
        second_energies_hartree,second_nms_factors,second_sms_factors,second_mass_factors,second_field_data)

    call write_reference_isotope_data(nucleus_data_filename, line_shift_report_path, nuclear_charge)

    ! Write the nuclear input data to the report.
    if(report_mode/="para") then
        write(isotope_shift_output_unit,"(a)") " INPUT ISOTOPE DATA"
        if(radial_moment_model_choice=="n") then
            write(isotope_shift_output_unit,"(a22,f10.6,a)") " Mass of isotope 1: ",isotope_1_mass_u," amu"
            write(isotope_shift_output_unit,"(a22,f10.6,a)") " Mass of isotope 2: ",isotope_2_mass_u," amu"
            write(isotope_shift_output_unit,"(a22,f10.6,a)") " d<r^2>: ",input_delta_r2_fm2," fm^2"
        else
            write(isotope_shift_output_unit,*) "               Isotope 1    Isotope 2"
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " Mass [amu]: ",isotope_1_mass_u,isotope_2_mass_u
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " r_rms [fm]: ",isotope_1_rms_radius_fm,isotope_2_rms_radius_fm
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " t [fm]: ",isotope_1_skin_thickness_fm,isotope_2_skin_thickness_fm
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " omega: ",isotope_1_fermi_omega,isotope_2_fermi_omega
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " b_20: ",isotope_1_beta20,isotope_2_beta20
            write(isotope_shift_output_unit,"(a16,f10.6,f13.6)") " b_40: ",isotope_1_beta40,isotope_2_beta40
        end if
    end if
    write(isotope_shift_output_unit,*)

    if(has_fitted_field_factors==1) then
        first_linear_field_factors(:first_state_level_count) = first_field_data(5,:first_state_level_count)
        second_linear_field_factors(:second_state_level_count) = second_field_data(5,:second_state_level_count)
        first_quadratic_field_factors(:first_state_level_count) = first_field_data(6,:first_state_level_count)
        second_quadratic_field_factors(:second_state_level_count) = second_field_data(6,:second_state_level_count)
    else
        if(output_unit_name=="GHz") then
            first_field_data(1,:first_state_level_count) = first_field_data(1,:first_state_level_count)*nuclear_charge* &
                4.9210908105e-3_real64
            second_field_data(1,:second_state_level_count) = second_field_data(1,:second_state_level_count)*nuclear_charge* &
                4.9210908105e-3_real64
        else if(output_unit_name=="MHz") then
            first_field_data(1,:first_state_level_count) = first_field_data(1,:first_state_level_count)*nuclear_charge* &
                4.9210908105_real64
            second_field_data(1,:second_state_level_count) = second_field_data(1,:second_state_level_count)*nuclear_charge* &
                4.9210908105_real64
        else if(output_unit_name=="meV") then
            first_field_data(1,:first_state_level_count) = first_field_data(1,:first_state_level_count)*nuclear_charge* &
                4.9210908105e-3_real64/mev_to_ghz
            second_field_data(1,:second_state_level_count) = second_field_data(1,:second_state_level_count)*nuclear_charge* &
                4.9210908105e-3_real64/mev_to_ghz
        end if
        first_linear_field_factors(:first_state_level_count) = first_field_data(1,:first_state_level_count)
        second_linear_field_factors(:second_state_level_count) = second_field_data(1,:second_state_level_count)
        first_quadratic_field_factors(:first_state_level_count) = 0.0_real64
        second_quadratic_field_factors(:second_state_level_count) = 0.0_real64
    end if

    if(radial_moment_model_choice=="y") then
        call fermi_nuclear_distribution(isotope_1_rms_radius_fm,isotope_1_skin_thickness_fm,isotope_1_fermi_omega, &
            isotope_1_beta20,isotope_1_beta40,0, isotope_1_radial_moments)
        call fermi_nuclear_distribution(isotope_2_rms_radius_fm,isotope_2_skin_thickness_fm,isotope_2_fermi_omega, &
            isotope_2_beta20,isotope_2_beta40,0, isotope_2_radial_moments)


        first_radial_field_shifts(:) = 0.0_real64
        do first_level_index=1,first_state_level_count
            do radial_moment_index=1,4
                first_radial_field_shifts(first_level_index) = first_radial_field_shifts(first_level_index) + &
                    first_field_data(radial_moment_index,first_level_index)*(isotope_1_radial_moments(radial_moment_index)- &
                    isotope_2_radial_moments(radial_moment_index))
            end do
        end do
        second_radial_field_shifts(:) = 0.0_real64
        do second_level_index=1,second_state_level_count
            do radial_moment_index=1,4
                second_radial_field_shifts(second_level_index) = second_radial_field_shifts(second_level_index) + &
                    second_field_data(radial_moment_index,second_level_index)*(isotope_1_radial_moments(radial_moment_index)- &
                    isotope_2_radial_moments(radial_moment_index))
            end do
        end do

        ! Write the nuclear radial moments to the report.
        if(report_mode/="para") then
            write(isotope_shift_output_unit,"(a)") " NUCLEAR RADIAL MOMENTS"
            write(isotope_shift_output_unit,*) "               Isotope 1    Isotope 2     Isotope 1 - Isotope 2"
            write(isotope_shift_output_unit,"(a16,ES13.5E3,ES13.5E3,ES15.5E3)") " <r^2> [fm^2]: ",isotope_1_radial_moments(1), &
                isotope_2_radial_moments(1),isotope_1_radial_moments(1) &
                & -isotope_2_radial_moments(1)
            write(isotope_shift_output_unit,"(a16,ES13.5E3,ES13.5E3,ES15.5E3)") " <r^4> [fm^4]: ",isotope_1_radial_moments(2), &
                isotope_2_radial_moments(2),isotope_1_radial_moments(2) &
                & -isotope_2_radial_moments(2)
            write(isotope_shift_output_unit,"(a16,ES13.5E3,ES13.5E3,ES15.5E3)") " <r^6> [fm^6]: ",isotope_1_radial_moments(3), &
                isotope_2_radial_moments(3),isotope_1_radial_moments(3) &
                & -isotope_2_radial_moments(3)
            write(isotope_shift_output_unit,"(a16,ES13.5E3,ES13.5E3,ES15.5E3)") " <r^8> [fm^8]: ",isotope_1_radial_moments(4), &
                isotope_2_radial_moments(4),isotope_1_radial_moments(4) &
                & -isotope_2_radial_moments(4)
            write(isotope_shift_output_unit,*)
        end if

    end if

    ! Subtract the state factors to obtain line isotope-shift parameters.

    if((report_mode=="para").or.(report_mode=="both")) then
        write(isotope_shift_output_unit,*) "LINE MASS SHIFT PARAMETERS"
        write(isotope_shift_output_unit,*)
        if(output_unit_name=="GHz") then
            nms_scaling_factor = 29.9792458_real64/1822.888485_real64
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,mass_heading_ghz)
            else
                write(isotope_shift_output_unit,mass_lsj_heading_ghz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="MHz") then
            nms_scaling_factor = 29979.2458_real64/1822.888485_real64
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,mass_heading_mhz)
            else
                write(isotope_shift_output_unit,mass_lsj_heading_mhz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="meV") then
            nms_scaling_factor = 0.12398419739_real64/1822.888485_real64
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,mass_heading_mev)
            else
                write(isotope_shift_output_unit,mass_lsj_heading_mev) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        end if
        write(isotope_shift_output_unit,*)
        do first_level_index=1,first_state_level_count
            do first_lsj_index=1,first_lsj_count
                if((first_level_numbers(first_level_index)==first_lsj_level_numbers(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(6:9)==first_lsj_j_text(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(11:11)==first_lsj_parities(first_lsj_index))) then
                    first_level_label = first_lsj_labels(first_lsj_index)
                end if
            end do
            do second_level_index=1,second_state_level_count
                do second_lsj_index=1,second_lsj_count
                    if((second_level_numbers(second_level_index)==second_lsj_level_numbers(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(6:9)==second_lsj_j_text(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(11:11)==second_lsj_parities(second_lsj_index))) then
                        second_level_label = second_lsj_labels(second_lsj_index)
                    end if
                end do
                if(first_energies_hartree(first_level_index)>second_energies_hartree(second_level_index)) then
                    line_wavenumber_cm = (first_energies_hartree(first_level_index)- &
                        second_energies_hartree(second_level_index))*hartree_to_wavenumber_cm
                    scaling_law_nms = -1.0_real64*line_wavenumber_cm*nms_scaling_factor
                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,mass_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,scaling_law_nms,first_nms_factors(first_level_index)- &
                                    second_nms_factors(second_level_index),first_sms_factors(first_level_index)- &
                                    second_sms_factors(second_level_index),first_mass_factors(first_level_index)- &
                                    second_mass_factors(second_level_index)
                        else
                            write(isotope_shift_output_unit,mass_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,scaling_law_nms, &
                                    first_nms_factors(first_level_index)-second_nms_factors(second_level_index), &
                                    first_sms_factors(first_level_index)-second_sms_factors(second_level_index), &
                                    first_mass_factors(first_level_index)-second_mass_factors(second_level_index)
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,mass_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,scaling_law_nms,first_nms_factors(first_level_index)- &
                                    second_nms_factors(second_level_index),first_sms_factors(first_level_index)- &
                                    second_sms_factors(second_level_index),first_mass_factors(first_level_index)- &
                                    second_mass_factors(second_level_index)
                        else
                            write(isotope_shift_output_unit,mass_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,scaling_law_nms, &
                                    first_nms_factors(first_level_index)-second_nms_factors(second_level_index), &
                                    first_sms_factors(first_level_index)-second_sms_factors(second_level_index), &
                                    first_mass_factors(first_level_index)-second_mass_factors(second_level_index)
                        end if
                    end if
                else
                    line_wavenumber_cm = (second_energies_hartree(second_level_index)- &
                        first_energies_hartree(first_level_index))*hartree_to_wavenumber_cm
                    scaling_law_nms = -1.0_real64*line_wavenumber_cm*nms_scaling_factor
                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,mass_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,scaling_law_nms,second_nms_factors(second_level_index)- &
                                    first_nms_factors(first_level_index),second_sms_factors(second_level_index)- &
                                    first_sms_factors(first_level_index),second_mass_factors(second_level_index)- &
                                    first_mass_factors(first_level_index)
                        else
                            write(isotope_shift_output_unit,mass_lsj_row_format) second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,scaling_law_nms, &
                                    second_nms_factors(second_level_index)-first_nms_factors(first_level_index), &
                                    second_sms_factors(second_level_index)-first_sms_factors(first_level_index), &
                                    second_mass_factors(second_level_index)-first_mass_factors(first_level_index)
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,mass_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,scaling_law_nms,second_nms_factors(second_level_index)- &
                                    first_nms_factors(first_level_index),second_sms_factors(second_level_index)- &
                                    first_sms_factors(first_level_index),second_mass_factors(second_level_index)- &
                                    first_mass_factors(first_level_index)
                        else
                            write(isotope_shift_output_unit,mass_lsj_row_format) second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,scaling_law_nms, &
                                    second_nms_factors(second_level_index)-first_nms_factors(first_level_index), &
                                    second_sms_factors(second_level_index)-first_sms_factors(first_level_index), &
                                    second_mass_factors(second_level_index)-first_mass_factors(first_level_index)
                        end if
                    end if
                end if
            end do
        end do
        write(isotope_shift_output_unit,*)
        write(isotope_shift_output_unit,*) "LINE FIELD SHIFT PARAMETERS"
        write(isotope_shift_output_unit,*)
        if(output_unit_name=="GHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,moment_heading_ghz)
            else
                write(isotope_shift_output_unit,moment_lsj_heading_ghz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="MHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,moment_heading_mhz)
            else
                write(isotope_shift_output_unit,moment_lsj_heading_mhz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="meV") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,moment_heading_mev)
            else
                write(isotope_shift_output_unit,moment_lsj_heading_mev) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        end if
        write(isotope_shift_output_unit,*)
        do first_level_index=1,first_state_level_count
            do first_lsj_index=1,first_lsj_count
                if((first_level_numbers(first_level_index)==first_lsj_level_numbers(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(6:9)==first_lsj_j_text(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(11:11)==first_lsj_parities(first_lsj_index))) then
                    first_level_label = first_lsj_labels(first_lsj_index)
                end if
            end do
            do second_level_index=1,second_state_level_count
                do second_lsj_index=1,second_lsj_count
                    if((second_level_numbers(second_level_index)==second_lsj_level_numbers(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(6:9)==second_lsj_j_text(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(11:11)==second_lsj_parities(second_lsj_index))) then
                        second_level_label = second_lsj_labels(second_lsj_index)
                    end if
                end do
                if(first_energies_hartree(first_level_index)>second_energies_hartree(second_level_index)) then
                    line_wavenumber_cm = (first_energies_hartree(first_level_index)- &
                        second_energies_hartree(second_level_index))*hartree_to_wavenumber_cm
                    line_f0 = first_field_data(1,first_level_index)-second_field_data(1,second_level_index)
                    line_f2 = first_field_data(2,first_level_index)-second_field_data(2,second_level_index)
                    line_f4 = first_field_data(3,first_level_index)-second_field_data(3,second_level_index)
                    line_f6 = first_field_data(4,first_level_index)-second_field_data(4,second_level_index)
                    line_linear_field_factor = first_linear_field_factors(first_level_index)- &
                        second_linear_field_factors(second_level_index)
                    line_quadratic_field_factor = first_quadratic_field_factors(first_level_index)- &
                        second_quadratic_field_factors(second_level_index)
                    if(first_level_index==1.and.second_level_index==1) then
                        reference_f0 = line_f0
                        reference_f2 = line_f2
                    end if
                    moment_linearity_per_mille = linearity_discrepancy(line_f0,line_f2,reference_f0,reference_f2)

                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,moment_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,line_f0,line_f2,line_f4,line_f6
                        else
                            write(isotope_shift_output_unit,moment_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,line_f0,line_f2, &
                                    line_f4,line_f6
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,moment_linearity_row_format) first_level_numbers &
                                (first_level_index), adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,line_f0,line_f2,line_f4,line_f6,moment_linearity_per_mille
                        else
                            write(isotope_shift_output_unit,moment_linearity_lsj_format) first_level_label(1:max_label_length+ &
                                3),adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,line_f0,line_f2, &
                                    line_f4,line_f6,moment_linearity_per_mille
                        end if
                    end if
                else
                    line_wavenumber_cm = (second_energies_hartree(second_level_index)- &
                        first_energies_hartree(first_level_index))*hartree_to_wavenumber_cm
                    line_f0 = second_field_data(1,second_level_index)-first_field_data(1,first_level_index)
                    line_f2 = second_field_data(2,second_level_index)-first_field_data(2,first_level_index)
                    line_f4 = second_field_data(3,second_level_index)-first_field_data(3,first_level_index)
                    line_f6 = second_field_data(4,second_level_index)-first_field_data(4,first_level_index)
                    line_linear_field_factor = second_linear_field_factors(second_level_index)- &
                        first_linear_field_factors(first_level_index)
                    line_quadratic_field_factor = second_quadratic_field_factors(second_level_index)- &
                        first_quadratic_field_factors(first_level_index)
                    if(first_level_index==1.and.second_level_index==1) then
                        reference_f0 = line_f0
                        reference_f2 = line_f2
                    end if
                    moment_linearity_per_mille = linearity_discrepancy(line_f0,line_f2,reference_f0,reference_f2)

                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,moment_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,line_f0,line_f2,line_f4,line_f6
                        else
                            write(isotope_shift_output_unit,moment_lsj_row_format) second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,line_f0,line_f2, &
                                    line_f4,line_f6
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,moment_linearity_row_format) second_level_numbers &
                                (second_level_index), adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,line_f0,line_f2,line_f4,line_f6,moment_linearity_per_mille
                        else
                            write(isotope_shift_output_unit,moment_linearity_lsj_format) second_level_label &
                                (1:max_label_length+3),adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,line_f0,line_f2, &
                                    line_f4,line_f6,moment_linearity_per_mille
                        end if

                    end if
                end if
            end do
        end do

        write(isotope_shift_output_unit,*)
        if(output_unit_name=="GHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,corrected_heading_ghz)
            else
                write(isotope_shift_output_unit,corrected_lsj_heading_ghz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="MHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,corrected_heading_mhz)
            else
                write(isotope_shift_output_unit,corrected_lsj_heading_mhz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="meV") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,corrected_heading_mev)
            else
                write(isotope_shift_output_unit,corrected_lsj_heading_mev) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        end if
        write(isotope_shift_output_unit,*)
        do first_level_index=1,first_state_level_count
            do first_lsj_index=1,first_lsj_count
                if((first_level_numbers(first_level_index)==first_lsj_level_numbers(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(6:9)==first_lsj_j_text(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(11:11)==first_lsj_parities(first_lsj_index))) then
                    first_level_label = first_lsj_labels(first_lsj_index)
                end if
            end do
            do second_level_index=1,second_state_level_count
                do second_lsj_index=1,second_lsj_count
                    if((second_level_numbers(second_level_index)==second_lsj_level_numbers(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(6:9)==second_lsj_j_text(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(11:11)==second_lsj_parities(second_lsj_index))) then
                        second_level_label = second_lsj_labels(second_lsj_index)
                    end if
                end do
                if(first_energies_hartree(first_level_index)>second_energies_hartree(second_level_index)) then
                    line_wavenumber_cm = (first_energies_hartree(first_level_index)- &
                        second_energies_hartree(second_level_index))*hartree_to_wavenumber_cm
                    line_f0 = first_field_data(1,first_level_index)-second_field_data(1,second_level_index)
                    line_f2 = first_field_data(2,first_level_index)-second_field_data(2,second_level_index)
                    line_f4 = first_field_data(3,first_level_index)-second_field_data(3,second_level_index)
                    line_f6 = first_field_data(4,first_level_index)-second_field_data(4,second_level_index)
                    line_linear_field_factor = first_linear_field_factors(first_level_index)- &
                        second_linear_field_factors(second_level_index)
                    line_quadratic_field_factor = first_quadratic_field_factors(first_level_index)- &
                        second_quadratic_field_factors(second_level_index)
                    if(first_level_index==1.and.second_level_index==1) then
                        reference_linear_field_factor = line_linear_field_factor
                        reference_quadratic_field_factor = line_quadratic_field_factor
                    end if
                    corrected_linearity_per_mille = linearity_discrepancy(line_linear_field_factor, &
                        line_quadratic_field_factor,reference_linear_field_factor,reference_quadratic_field_factor)

                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,corrected_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,line_linear_field_factor,line_quadratic_field_factor
                        else
                            write(isotope_shift_output_unit,corrected_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm, &
                                    line_linear_field_factor,line_quadratic_field_factor
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,corrected_linearity_row_format) first_level_numbers &
                                (first_level_index), adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                line_wavenumber_cm,line_linear_field_factor,line_quadratic_field_factor, &
                                    corrected_linearity_per_mille
                        else
                            write(isotope_shift_output_unit,corrected_linearity_lsj_format) first_level_label &
                                (1:max_label_length+3),adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm, &
                                    line_linear_field_factor,line_quadratic_field_factor,corrected_linearity_per_mille
                        end if
                    end if
                else
                    line_wavenumber_cm = (second_energies_hartree(second_level_index)- &
                        first_energies_hartree(first_level_index))*hartree_to_wavenumber_cm
                    line_f0 = second_field_data(1,second_level_index)-first_field_data(1,first_level_index)
                    line_f2 = second_field_data(2,second_level_index)-first_field_data(2,first_level_index)
                    line_f4 = second_field_data(3,second_level_index)-first_field_data(3,first_level_index)
                    line_f6 = second_field_data(4,second_level_index)-first_field_data(4,first_level_index)
                    line_linear_field_factor = second_linear_field_factors(second_level_index)- &
                        first_linear_field_factors(first_level_index)
                    line_quadratic_field_factor = second_quadratic_field_factors(second_level_index)- &
                        first_quadratic_field_factors(first_level_index)
                    if(first_level_index==1.and.second_level_index==1) then
                        reference_linear_field_factor = line_linear_field_factor
                        reference_quadratic_field_factor = line_quadratic_field_factor
                    end if
                    corrected_linearity_per_mille = linearity_discrepancy(line_linear_field_factor, &
                        line_quadratic_field_factor,reference_linear_field_factor,reference_quadratic_field_factor)

                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,corrected_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,line_linear_field_factor,line_quadratic_field_factor
                        else
                            write(isotope_shift_output_unit,corrected_lsj_row_format) second_level_label(1:max_label_length+ &
                                3),adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm, &
                                    line_linear_field_factor,line_quadratic_field_factor
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,corrected_linearity_row_format) second_level_numbers &
                                (second_level_index), adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                line_wavenumber_cm,line_linear_field_factor,line_quadratic_field_factor, &
                                    corrected_linearity_per_mille
                        else
                            write(isotope_shift_output_unit,corrected_linearity_lsj_format) second_level_label &
                                (1:max_label_length+3),adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm, &
                                    line_linear_field_factor,line_quadratic_field_factor,corrected_linearity_per_mille
                        end if
                    end if
                end if
            end do
        end do

    end if

    ! Combine the line factors with the nuclear data to obtain isotope shifts.

    write(isotope_shift_output_unit,*)
    if((report_mode=="ener").or.(report_mode=="both")) then
        write(isotope_shift_output_unit,*) "LINE ISOTOPE SHIFT ENERGIES"
        write(isotope_shift_output_unit,*)
        if(output_unit_name=="GHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,shift_heading_ghz)
            else
                write(isotope_shift_output_unit,shift_lsj_heading_ghz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="MHz") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,shift_heading_mhz)
            else
                write(isotope_shift_output_unit,shift_lsj_heading_mhz) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        else if(output_unit_name=="meV") then
            if(use_lsj_labels==0) then
                write(isotope_shift_output_unit,shift_heading_mev)
            else
                write(isotope_shift_output_unit,shift_lsj_heading_mev) upper_level_heading(1:max_label_length+8), &
                    lower_level_heading(1:max_label_length+8)
            end if
        end if

        write(isotope_shift_output_unit,*)
        do first_level_index=1,first_state_level_count
            do first_lsj_index=1,first_lsj_count
                if((first_level_numbers(first_level_index)==first_lsj_level_numbers(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(6:9)==first_lsj_j_text(first_lsj_index)).and. &
                    (first_level_symmetries(first_level_index)(11:11)==first_lsj_parities(first_lsj_index))) then
                    first_level_label = first_lsj_labels(first_lsj_index)
                end if
            end do
            do second_level_index=1,second_state_level_count
                do second_lsj_index=1,second_lsj_count
                    if((second_level_numbers(second_level_index)==second_lsj_level_numbers(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(6:9)==second_lsj_j_text(second_lsj_index)).and. &
                        (second_level_symmetries(second_level_index)(11:11)==second_lsj_parities(second_lsj_index))) then
                        second_level_label = second_lsj_labels(second_lsj_index)
                    end if
                end do
                ! The line uses upper minus lower; isotope shifts use heavy minus light.
                line_mass_shift = (first_mass_factors(first_level_index)-second_mass_factors(second_level_index))* &
                    ordered_inverse_mass_difference
                if (radial_moment_model_choice == "y") then
                    line_field_shift = first_radial_field_shifts(first_level_index)-second_radial_field_shifts(second_level_index)
                    if (isotope_1_mass_u < isotope_2_mass_u) line_field_shift = -line_field_shift
                else
                    line_field_shift = (first_linear_field_factors(first_level_index)- &
                        second_linear_field_factors(second_level_index))*ordered_delta_r2_fm2 + &
                        (first_quadratic_field_factors(first_level_index)-second_quadratic_field_factors(second_level_index))* &
                            ordered_delta_r2_fm2**2
                end if
                if (first_energies_hartree(first_level_index) <= second_energies_hartree(second_level_index)) then
                    line_mass_shift = -line_mass_shift
                    line_field_shift = -line_field_shift
                end if
                line_isotope_shift = line_mass_shift + line_field_shift
                if(first_energies_hartree(first_level_index)>second_energies_hartree(second_level_index)) then
                    line_wavenumber_cm = (first_energies_hartree(first_level_index)- &
                        second_energies_hartree(second_level_index))*hartree_to_wavenumber_cm
                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,shift_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm, &
                                line_mass_shift,line_field_shift,line_isotope_shift
                        else
                            write(isotope_shift_output_unit,shift_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,line_mass_shift, &
                                    line_field_shift,line_isotope_shift
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,shift_row_format) first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm, &
                                line_mass_shift,line_field_shift,line_isotope_shift
                        else
                            write(isotope_shift_output_unit,shift_lsj_row_format) first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))), &
                                second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))),line_wavenumber_cm,line_mass_shift, &
                                    line_field_shift,line_isotope_shift
                        end if
                    end if
                else
                    line_wavenumber_cm = (second_energies_hartree(second_level_index)- &
                        first_energies_hartree(first_level_index))*hartree_to_wavenumber_cm
                    if(first_state_name==second_state_name.and.second_level_index>first_level_index) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,shift_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm, &
                                line_mass_shift,line_field_shift,line_isotope_shift
                        else
                            write(isotope_shift_output_unit,shift_lsj_row_format) second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,line_mass_shift, &
                                    line_field_shift,line_isotope_shift
                        end if
                    else if(first_state_name/=second_state_name) then
                        if(use_lsj_labels==0) then
                            write(isotope_shift_output_unit,shift_row_format) second_level_numbers(second_level_index), &
                                adjustl(trim(second_level_symmetries(second_level_index))),first_level_numbers(first_level_index), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm, &
                                line_mass_shift,line_field_shift,line_isotope_shift
                        else
                            write(isotope_shift_output_unit,shift_lsj_row_format) second_level_label(1:max_label_length+3), &
                                adjustl(trim(second_level_symmetries(second_level_index))), &
                                first_level_label(1:max_label_length+3), &
                                adjustl(trim(first_level_symmetries(first_level_index))),line_wavenumber_cm,line_mass_shift, &
                                    line_field_shift,line_isotope_shift
                        end if
                    end if
                end if
            end do
        end do
    end if
    write(isotope_shift_output_unit,*)
    close(isotope_shift_output_unit, iostat=close_status, iomsg=close_message)
    if (close_status /= 0) call io_failure(stage_output, line_shift_report_path, close_message)
    call report%output("Line shifts", line_shift_report_path)
    call finish_run_timer (start_clock_count)
contains
    subroutine read_choice(prompt, answer, choices)
        character(*), intent(in) :: prompt, choices(:)
        character(*), intent(out) :: answer
        integer :: status

        write(output_unit, "(a)") prompt
        call flush_answer_prompt()
        answer = ""
        read(*,*,iostat=status) answer
        if (status /= 0) call fail_input_answer(status, prompt)
        write(output_unit, "(a)") ""
        if (.not. any(answer == choices)) call input_failure("Invalid case-sensitive answer for "//prompt)
    end subroutine

    subroutine input_value(label, value)
        character(*), intent(in) :: label
        real(real64), intent(in) :: value
        character(32) :: text

        write(text, "(g0)") value
        call report%field(label, text)
    end subroutine

    subroutine input_failure(message)
        character(*), intent(in) :: message
        call report%error(stage_input, "isotope-line-shift: "//message)
        error stop 1, quiet=.true.
    end subroutine

    subroutine io_failure(stage, path, message)
        character(*), intent(in) :: stage, path, message
        call report%error(stage, "isotope-line-shift: "//trim(path)//": "//trim(message))
        error stop 1, quiet=.true.
    end subroutine

    subroutine open_report(unit, path, writing)
        integer, intent(out) :: unit
        character(*), intent(in) :: path
        logical, intent(in) :: writing
        integer :: status
        character(512) :: message

        if (writing) then
            open(newunit=unit, file=path, action="write", status="replace", iostat=status, iomsg=message)
            if (status /= 0) call io_failure(stage_output, path, message)
        else
            open(newunit=unit, file=path, action="read", status="old", iostat=status, iomsg=message)
            if (status /= 0) call io_failure(stage_input, path, message)
        end if
    end subroutine

    pure function linearity_discrepancy(leading_factor,higher_order_factor,reference_leading_factor, &
        reference_higher_order_factor) result(discrepancy_per_mille)
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in) :: leading_factor, higher_order_factor, reference_leading_factor, reference_higher_order_factor
        real(real64) :: discrepancy_per_mille, denominator

        denominator = higher_order_factor*reference_leading_factor
        if (abs(denominator) > 0.0_real64) then
            discrepancy_per_mille = 1000.0_real64*(leading_factor*reference_higher_order_factor/denominator-1.0_real64)
        else
            ! Electron-density-only reports have zero higher-order coefficients.
            discrepancy_per_mille = ieee_value(0.0_real64,ieee_quiet_nan)
        end if
    end function linearity_discrepancy

    subroutine write_reference_isotope_data(nucleus_file_path, line_shift_report_path, nuclear_charge)

        character(*), intent(in) :: nucleus_file_path, line_shift_report_path
        real(real64), intent(out) :: nuclear_charge
        type(nucleus_data) :: reference_nucleus
        real(real64) :: fermi_half_density_radius_fm, fermi_skin_thickness_fm, reference_radial_moments(4)
        logical :: finite_nucleus

        call load_nucleus_data(nucleus_file_path, reference_nucleus)
        nuclear_charge = reference_nucleus%nuclear_charge
        finite_nucleus = reference_nucleus%nuclear_mass_number /= 0.0_real64
        reference_radial_moments = 0.0_real64
        fermi_half_density_radius_fm = 0.0_real64
        fermi_skin_thickness_fm = 0.0_real64
        if (finite_nucleus) then
            fermi_half_density_radius_fm = reference_nucleus%fermi_half_density_radius_fm
            fermi_skin_thickness_fm = reference_nucleus%fermi_diffuseness_fm*4.0_real64*log(3.0_real64)
            call fermi_nuclear_distribution(fermi_half_density_radius_fm, fermi_skin_thickness_fm, &
                0.0_real64, 0.0_real64, 0.0_real64, 1, reference_radial_moments)
        end if
        call open_report(isotope_shift_output_unit, line_shift_report_path, .true.)
        write(isotope_shift_output_unit,*)
        write(isotope_shift_output_unit,"(a)") " REFERENCE ISOTOPE DATA FROM ISODATA"
        write(isotope_shift_output_unit,"(a,f10.6)") " Atomic number: ", nuclear_charge
        if (finite_nucleus) then
            write(isotope_shift_output_unit,"(a)") " Fermi nucleus: "
        else
            write(isotope_shift_output_unit,"(a)") " Point nucleus: "
        end if
        write(isotope_shift_output_unit,"(a16,f10.6,a)") "c: ", fermi_half_density_radius_fm, " fm"
        write(isotope_shift_output_unit,"(a16,f10.6,a)") "r_rms: ", sqrt(reference_radial_moments(1)), " fm"
        write(isotope_shift_output_unit,"(a16,f10.6,a)") "t: ", fermi_skin_thickness_fm, " fm"
        write(isotope_shift_output_unit,*)
    end subroutine write_reference_isotope_data

    subroutine next_report_line(report_unit,report_path,section_name,record)
        integer, intent(in) :: report_unit
        character(*), intent(in) :: report_path, section_name
        character(*), intent(out) :: record
        integer :: read_status

        do
            read(report_unit,"(a)",iostat=read_status) record
            if (read_status /= 0) call input_failure("reading "//section_name//" in "//trim(report_path))
            if (len_trim(record) /= 0) return
        end do
    end subroutine next_report_line

    subroutine expect_heading(report_unit,report_path,heading)
        integer, intent(in) :: report_unit
        character(*), intent(in) :: report_path, heading
        character(200) :: record

        call next_report_line(report_unit,report_path,heading,record)
        if (index(record,heading) == 0) call input_failure("expected "//heading//" in "//trim(report_path))
    end subroutine expect_heading

    subroutine expect_field_units(report_unit,report_path,unit_labels)
        integer, intent(in) :: report_unit
        character(*), intent(in) :: report_path, unit_labels(:)
        character(200) :: record
        integer :: column_index, label_position

        call next_report_line(report_unit,report_path,"field factor units",record)
        record = adjustl(record)
        do column_index=1,size(unit_labels)
            label_position = index(record,trim(unit_labels(column_index)))
            if (label_position /= 1) call input_failure("expected "//trim(unit_labels(column_index))//" in "// &
                trim(report_path))
            record = adjustl(record(len_trim(unit_labels(column_index))+1:))
        end do
    end subroutine expect_field_units

    subroutine read_report_values(record,report_path,section_name,field_values)
        character(*), intent(in) :: record, report_path, section_name
        real(real64), intent(out) :: field_values(:)
        integer :: field_index, field_start, parse_status

        if (len_trim(record) < 20+20*size(field_values)) call input_failure("incomplete "//section_name//" in "// &
            trim(report_path))
        do field_index=1,size(field_values)
            field_start = 21+20*(field_index-1)
            if (record(field_start:field_start+19) == "") call input_failure("missing "//section_name// &
                " value in "//trim(report_path))
            read(record(field_start:field_start+19),"(e20.10)",iostat=parse_status) field_values(field_index)
            if (parse_status /= 0) call input_failure("invalid "//section_name//" in "//trim(report_path))
            if (.not.ieee_is_finite(field_values(field_index))) call input_failure("nonfinite "//section_name// &
                " in "//trim(report_path))
            ! Fortran E editing also accepts D and implicit exponents on input.
            if (index(record(field_start:field_start+19),"E") == 0) &
                call input_failure("expected E exponent for "//section_name//" in "//trim(report_path))
        end do
    end subroutine read_report_values

    subroutine read_state_row(report_unit,report_path,section_name,field_values,level_number,level_symmetry,require_atomic_units)
        integer, intent(in) :: report_unit
        character(*), intent(in) :: report_path, section_name
        real(real64), intent(out) :: field_values(:)
        integer, intent(out) :: level_number
        character(11), intent(out) :: level_symmetry
        logical, intent(in) :: require_atomic_units
        character(200) :: record
        integer :: parse_status

        call next_report_line(report_unit,report_path,section_name,record)
        read(record,"(i4,a11)",iostat=parse_status) level_number,level_symmetry
        if (parse_status /= 0 .or. len_trim(record(:4)) == 0) call input_failure("invalid level in "// &
            section_name//" in "//trim(report_path))
        call read_report_values(record,report_path,section_name,field_values)
        if (require_atomic_units .and. adjustl(record(21+20*size(field_values):)) /= "(a.u.)") &
            call input_failure("expected atomic units for "//section_name//" in "//trim(report_path))
    end subroutine read_state_row

    subroutine read_isotope_shift_report(report_path,output_unit_name,has_fitted_field_factors,use_relativistic_mass_terms, &
        level_count,level_numbers,level_symmetries,energies_hartree,nms_factors,sms_factors,mass_factors,field_data)

        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: report_path, output_unit_name
        integer, intent(in) :: has_fitted_field_factors, use_relativistic_mass_terms
        integer, intent(out) :: level_count, level_numbers(:)
        character(len=11), intent(out) :: level_symmetries(:)
        real(real64), intent(out) :: energies_hartree(:), nms_factors(:), sms_factors(:), mass_factors(:), field_data(:,:)

        ! Local declarations
        integer :: report_unit, level_index, mass_term_index, mass_operator_index, row_level_number, parse_status
        character(11) :: row_level_symmetry
        character(3), parameter :: mass_operator_names(2) = ["NMS","SMS"]

        real(real64) :: ghz_to_output, row_mass_terms(3)
        character(len=200) :: level_count_record

        select case (output_unit_name)
        case ("GHz")
            ghz_to_output = 1.0_real64
        case ("MHz")
            ghz_to_output = 1000.0_real64
        case ("meV")
            ghz_to_output = 1.0_real64/mev_to_ghz
        case default
            call input_failure("unsupported output unit "//trim(output_unit_name))
        end select
        mass_term_index = 1
        if (use_relativistic_mass_terms == 1) mass_term_index = 3

        call open_report(report_unit, report_path, .false.)
        call next_report_line(report_unit,report_path,"eigenvalue count",level_count_record)
        if (index(level_count_record,"Number of eigenvalues:") == 0) &
            call input_failure("missing eigenvalue count in "//trim(report_path))
        read(level_count_record,"(24x,i3)",iostat=parse_status) level_count
        if (parse_status /= 0) call input_failure("invalid eigenvalue count in "//trim(report_path))
        if (level_count < 1 .or. level_count > size(level_numbers)) &
            call input_failure("invalid eigenvalue count in "//trim(report_path))
        call expect_heading(report_unit,report_path,"Energy")
        do level_index=1,level_count
            call read_state_row(report_unit,report_path,"energy",energies_hartree(level_index:level_index), &
                level_numbers(level_index),level_symmetries(level_index),.true.)
        end do
        do mass_operator_index=1,2
            if (mass_operator_index == 1) then
                call expect_heading(report_unit,report_path,"Normal mass shift parameter")
            else
                call expect_heading(report_unit,report_path,"Specific mass shift parameter")
            end if
            do level_index=1,level_count
                call expect_heading(report_unit,report_path,"<K^1>")
                call read_state_row(report_unit,report_path,mass_operator_names(mass_operator_index),row_mass_terms, &
                    row_level_number,row_level_symmetry,.true.)
                if (row_level_number /= level_numbers(level_index) .or. row_level_symmetry /= level_symmetries(level_index)) &
                    call input_failure("mismatched "//mass_operator_names(mass_operator_index)// &
                    " level in "//trim(report_path))
                call read_mass_shift(report_unit,report_path,mass_operator_names(mass_operator_index),row_mass_terms)
                if (mass_operator_index == 1) then
                    nms_factors(level_index) = row_mass_terms(mass_term_index)*ghz_to_output
                else
                    sms_factors(level_index) = row_mass_terms(mass_term_index)*ghz_to_output
                end if
            end do
        end do
        mass_factors(:level_count) = nms_factors(:level_count)+sms_factors(:level_count)
        call expect_heading(report_unit,report_path,"Electron density in atomic units")
        call expect_heading(report_unit,report_path,"(a.u.)")
        do level_index=1,level_count
            call read_state_row(report_unit,report_path,"contact density",field_data(1:1,level_index),row_level_number, &
                row_level_symmetry,.false.)
            if (row_level_number /= level_numbers(level_index) .or. row_level_symmetry /= level_symmetries(level_index)) &
                call input_failure("mismatched density level in "//trim(report_path))
            field_data(2:6,level_index) = 0.0_real64
        end do
        if (has_fitted_field_factors == 1) then
            call expect_heading(report_unit,report_path,"electronic factors")
            call expect_field_units(report_unit,report_path,["F0 (GHz/fm^2)","F2 (GHz/fm^4)","F4 (GHz/fm^6)","F6 (GHz/fm^8)"])
            do level_index=1,level_count
                call read_state_row(report_unit,report_path,"field factors",field_data(1:4,level_index),row_level_number, &
                    row_level_symmetry,.false.)
                if (row_level_number /= level_numbers(level_index) .or. row_level_symmetry /= level_symmetries(level_index)) &
                    call input_failure("mismatched field level in "//trim(report_path))
            end do
            call expect_heading(report_unit,report_path,"electronic factors")
            call expect_field_units(report_unit,report_path,["F0VED0 (GHz/fm^2)","F0VED1 (GHz/fm^4)"])
            do level_index=1,level_count
                call read_state_row(report_unit,report_path,"corrected field factors",field_data(5:6,level_index), &
                    row_level_number,row_level_symmetry,.false.)
                if (row_level_number /= level_numbers(level_index) .or. row_level_symmetry /= level_symmetries(level_index)) &
                    call input_failure("mismatched corrected level in "//trim(report_path))
            end do
            field_data(:,:level_count) = field_data(:,:level_count)*ghz_to_output
        end if

        close(report_unit)
    end subroutine read_isotope_shift_report

    subroutine read_mass_shift(report_unit,report_path,parameter_name,mass_terms_ghz_u)
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit
        character(*), intent(in) :: report_path, parameter_name
        real(real64), intent(out) :: mass_terms_ghz_u(3)

        ! Local declarations
        character(len=200) :: record
        character(len=200) :: io_message
        integer :: io_status

        ! Read the unit label on each row because levels can use different units.
        read(report_unit,"(a)",iostat=io_status,iomsg=io_message) record
        if (io_status /= 0) call input_failure("reading "//parameter_name//" in "//trim(report_path)//": "// &
            trim(io_message))
        call read_report_values(record,report_path,parameter_name,mass_terms_ghz_u)
        select case (adjustl(record(81:)))
        case ("(MHz u)")
            mass_terms_ghz_u = mass_terms_ghz_u/1000.0_real64
        case ("(GHz u)")
        ! Already in GHz u.
        case default
            call input_failure("unsupported "//parameter_name//" unit in "//trim(report_path)//" ["// &
                trim(adjustl(record(81:)))//"]")
        end select
    end subroutine read_mass_shift

    subroutine fermi_nuclear_distribution(input_radius_fm,skin_thickness_fm,fermi_omega,quadrupole_deformation, &
        hexadecapole_deformation,radius_input_mode, radial_moments)
        implicit none (type, external)

        ! Local declarations
        integer :: radial_interval_count, polar_interval_count, radial_index, polar_panel_index, radius_iteration, radius_input_mode
        integer :: polar_index
        real(real64) :: half_density_radius_fm, diffuseness_fm, skin_thickness_fm, fermi_omega, quadrupole_deformation, &
            hexadecapole_deformation
        real(real64) :: max_radius_fm, radial_step_fm, polar_step, computed_rms_radius_fm, input_radius_fm, rms_error_fm

        ! Local constants
        real(real64), parameter :: pi = 3.14159265359_real64

        ! Local declarations
        real(real64) :: weight_increment, radial_weight_integral, polar_increment, polar_integral
        real(real64) :: r2_increment, weighted_r2_integral, r4_increment, weighted_r4_integral, r6_increment, &
            weighted_r6_integral, r8_increment, weighted_r8_integral, radial_moments(4)
        real(real64) :: deformed_radii_fm(0:2000), polar_angles(0:2000)
        real(real64), allocatable :: radii_fm(:), radial_density(:)

        diffuseness_fm = skin_thickness_fm/(4.0_real64*log(3.0_real64))

        max_radius_fm = 100.0_real64
        radial_step_fm = 0.01_real64
        radial_interval_count = int(max_radius_fm/radial_step_fm)
        radial_interval_count = radial_interval_count + mod(radial_interval_count,2)

        allocate ( radii_fm(0:radial_interval_count), radial_density(0:radial_interval_count) )

        half_density_radius_fm = input_radius_fm
        radius_iteration = 1
        rms_error_fm = 1.0_real64
        do while (rms_error_fm >= 1.0e-8_real64)
            if(radius_iteration>1) then
                half_density_radius_fm = input_radius_fm/computed_rms_radius_fm*half_density_radius_fm
            end if
            do radial_index=0, radial_interval_count
                radii_fm(radial_index) = radial_step_fm*radial_index
                if(abs(quadrupole_deformation)<0.001_real64.and.abs(hexadecapole_deformation)<0.001_real64) then
                    radial_density(radial_index) = 4.0_real64*pi*(1.0_real64 + fermi_omega*radii_fm(radial_index)**2.0_real64/ &
                        half_density_radius_fm**2.0_real64)/(1.0_real64+exp((radii_fm(radial_index)-half_density_radius_fm)/ &
                        diffuseness_fm))
                end if
            end do

            if(abs(quadrupole_deformation) > 0.0_real64.or.abs(hexadecapole_deformation) > 0.0_real64) then
                polar_interval_count = 360
                polar_step = pi/360.0_real64
                do polar_index=0, polar_interval_count, 1
                    polar_angles(polar_index) = polar_index*pi/360.0_real64
                    deformed_radii_fm(polar_index) = half_density_radius_fm*(1.0_real64 + quadrupole_deformation* &
                        sqrt(5.0_real64/(16.0_real64*pi))*(3.0_real64*(cos(polar_angles(polar_index)))**2.0_real64 - &
                        & 1.0_real64) &
                        + hexadecapole_deformation*3.0_real64/(16.0_real64*sqrt(pi))* &
                            (35.0_real64*(cos(polar_angles(polar_index)))**4.0_real64 - &
                        30.0_real64*(cos(polar_angles(polar_index)))**2.0_real64 + 3.0_real64))
                end do

                do radial_index=0, radial_interval_count, 1
                    polar_integral = 0.0_real64
                    do polar_panel_index=1, polar_interval_count-1, 2
                        polar_increment = polar_step/3.0_real64 &
                            *((1.0_real64 + fermi_omega*radii_fm(radial_index)**2.0_real64/half_density_radius_fm**2.0_real64) &
                                /(1.0_real64 + exp((radii_fm(radial_index) - deformed_radii_fm(polar_panel_index-1))/ &
                                diffuseness_fm))*sin(polar_angles(polar_panel_index-1)) &
                            + 4.0_real64*(1.0_real64 + fermi_omega*radii_fm(radial_index)**2.0_real64/half_density_radius_fm** &
                                2.0_real64)/(1.0_real64 + exp((radii_fm(radial_index) - deformed_radii_fm(polar_panel_index))/ &
                                diffuseness_fm)) &
                            & *sin(polar_angles(polar_panel_index)) &
                            + (1.0_real64 + fermi_omega*radii_fm(radial_index)**2.0_real64/half_density_radius_fm**2.0_real64) &
                                /(1.0_real64 + exp((radii_fm(radial_index) - deformed_radii_fm(polar_panel_index+1))/ &
                                diffuseness_fm))*sin(polar_angles(polar_panel_index+1)))
                        polar_integral = polar_integral + polar_increment
                    end do
                    radial_density(radial_index) = 2.0_real64*pi*polar_integral
                end do
            end if

            radial_weight_integral = 0.0_real64
            weighted_r2_integral = 0.0_real64
            weighted_r4_integral = 0.0_real64
            weighted_r6_integral = 0.0_real64
            weighted_r8_integral = 0.0_real64
            do radial_index=1, radial_interval_count-1, 2
                weight_increment = (radial_step_fm/3.0_real64)*( &
                    radial_density(radial_index-1)*radii_fm(radial_index-1)**2.0_real64 + &
                    4.0_real64*radial_density(radial_index)*radii_fm(radial_index)**2.0_real64 + &
                    radial_density(radial_index+1)*radii_fm(radial_index+1)**2.0_real64)
                r2_increment = (radial_step_fm/3.0_real64)*( &
                    radial_density(radial_index-1)*radii_fm(radial_index-1)**4.0_real64 + &
                    4.0_real64*radial_density(radial_index)*radii_fm(radial_index)**4.0_real64 + &
                    radial_density(radial_index+1)*radii_fm(radial_index+1)**4.0_real64)
                r4_increment = (radial_step_fm/3.0_real64)*( &
                    radial_density(radial_index-1)*radii_fm(radial_index-1)**6.0_real64 + &
                    4.0_real64*radial_density(radial_index)*radii_fm(radial_index)**6.0_real64 + &
                    radial_density(radial_index+1)*radii_fm(radial_index+1)**6.0_real64)
                r6_increment = (radial_step_fm/3.0_real64)*( &
                    radial_density(radial_index-1)*radii_fm(radial_index-1)**8.0_real64 + &
                    4.0_real64*radial_density(radial_index)*radii_fm(radial_index)**8.0_real64 + &
                    radial_density(radial_index+1)*radii_fm(radial_index+1)**8.0_real64)
                r8_increment = (radial_step_fm/3.0_real64)*( &
                    radial_density(radial_index-1)*radii_fm(radial_index-1)**10.0_real64 + &
                    4.0_real64*radial_density(radial_index)*radii_fm(radial_index)**10.0_real64 + &
                    radial_density(radial_index+1)*radii_fm(radial_index+1)**10.0_real64)
                radial_weight_integral = radial_weight_integral + weight_increment
                weighted_r2_integral = weighted_r2_integral + r2_increment
                weighted_r4_integral = weighted_r4_integral + r4_increment
                weighted_r6_integral = weighted_r6_integral + r6_increment
                weighted_r8_integral = weighted_r8_integral + r8_increment
            end do
            radial_moments(1) = weighted_r2_integral/radial_weight_integral
            computed_rms_radius_fm = sqrt(radial_moments(1))
            radial_moments(2) = weighted_r4_integral/radial_weight_integral
            radial_moments(3) = weighted_r6_integral/radial_weight_integral
            radial_moments(4) = weighted_r8_integral/radial_weight_integral
            radial_weight_integral = 1.0_real64/radial_weight_integral
            radius_iteration = radius_iteration + 1
            if(radius_input_mode==0) then
                rms_error_fm = abs(input_radius_fm-computed_rms_radius_fm)
            else
                rms_error_fm = 0.0_real64
            end if
        end do

        deallocate ( radii_fm, radial_density )

        return

    end subroutine fermi_nuclear_distribution

    subroutine read_lsj_report(label_file_path,label_count,level_numbers,level_j_text,level_parities,level_labels,max_label_length)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: iostat_end
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: lsj_label_input_unit
        integer :: label_index, label_count, level_numbers(500), max_label_length, io_status, level_number
        character(len=256) :: io_message
        character(len=4) :: level_j_text(500)
        character(len=1) :: level_parities(500)
        character(len=10) :: level_j_parity_text
        character(len=36) :: label_record_prefix

        character(*), intent(in) :: label_file_path
        character(len=200) :: report_header
        character(len=200) :: level_labels(500)

        call open_report(lsj_label_input_unit, label_file_path, .false.)

        max_label_length = 0
        read(lsj_label_input_unit,"(a)",iostat=io_status,iomsg=io_message) report_header
        if (io_status /= 0) call io_failure(stage_input, label_file_path, io_message)
        label_index=1
        do
            read(lsj_label_input_unit,"(i4,a10)",iostat=io_status,iomsg=io_message) level_number, level_j_parity_text
            if (io_status == iostat_end) exit
            if (io_status /= 0) call io_failure(stage_input, label_file_path, io_message)
            if(level_j_parity_text(10:10)=="+".or.level_j_parity_text(10:10)=="-") then
                if (label_index > size(level_numbers)) call input_failure("Too many LSJ levels in "//label_file_path)
                level_numbers(label_index) = level_number
                level_j_text(label_index) = level_j_parity_text(1:4)
                level_parities(label_index) = level_j_parity_text(10:10)
                read(lsj_label_input_unit,"(a36,a)",iostat=io_status,iomsg=io_message) &
                    label_record_prefix, level_labels(label_index)
                if (io_status /= 0) call io_failure(stage_input, label_file_path, io_message)
                if(len(trim(level_labels(label_index)))>max_label_length) max_label_length = len(trim(level_labels(label_index)))
                label_index = label_index + 1
            end if

        end do
        close(lsj_label_input_unit)
        label_count = label_index-1
    end subroutine read_lsj_report

end program isotope_line_shift_main
