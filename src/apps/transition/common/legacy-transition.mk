TRANSITION_MAIN := $(filter %_main.o,$(OBJS))
APP_TRACKED_MODULES := transition_line_report.mod
ifneq ($(filter %_mpi,$(APP_NAME)),)
APP_TRACKED_MODULES += transition_strengths.mod
APP_RETIRED_MODULES := sort_transition_angular_coefficients_interface.mod write_transition_csf_weights_interface.mod \
    write_transition_level_energies_interface.mod \
    calculate_oscillator_strengths_interface.mod open_transition_angular_cache_interface.mod \
    read_transition_angular_coefficients_interface.mod write_transition_angular_coefficients_interface.mod
else
APP_TRACKED_MODULES += transition_serial_driver.mod
APP_RETIRED_MODULES := calculate_oscillator_strengths_interface.mod write_input_summary_interface.mod
endif
APP_RETIRED_MODULES += resize_transition_label_arrays_interface.mod resize_transition_coefficient_arrays_interface.mod \
    resize_transition_matrix_arrays_interface.mod transition_off_diagonal_flags.mod
APP_RETIRED_MODULES += $(APP_TRACKED_MODULES) write_lsj_transition_probability_interface.mod write_transition_probability_interface.mod \
    load_initial_lsj_labels_interface.mod load_final_lsj_labels_interface.mod transition_lsj_probability.mod
include ../../../lib/legacy-application.mk

# Check the paths and contents used by the last compile and link. GNU Make 3.81
# can miss a change when installation reuses a timestamp or finishes in the same second.
LSJ_MODULE_STATE := .$(APP_NAME).lsj-modules
LSJ_LINK_STATE := .$(APP_NAME).lsj-linked
lsj_quote = '$(subst ','"'"',$(1))'
lsj_checksums = $(if $(strip $(1)),$(shell cksum $(foreach path,$(1),$(call lsj_quote,$(path)))))
lsj_record = printf '%s\n' $(call lsj_quote,$(1)) > "$(2).tmp" && mv -f "$(2).tmp" "$(2)"

LSJ_MODULE_PROVIDERS := $(foreach module,$(APP_TRACKED_MODULES),\
    $(firstword $(wildcard $(addsuffix /$(module),$(GRASP_MODULE_DIRS)))))
TRANSITION_ARCHIVES := $(wildcard $(filter %/libtransition_common.a %/libtransition_serial.a,$(GRASP_ARCHIVES)))
LSJ_MODULE_INPUTS := $(strip $(GRASP_MODULE_ROOT) $(call lsj_checksums,$(LSJ_MODULE_PROVIDERS)))
LSJ_LINK_INPUTS := $(strip $(EXE) $(call lsj_checksums,$(TRANSITION_ARCHIVES)))
APP_EXTRA_CLEAN_FILES += $(LSJ_MODULE_STATE) $(LSJ_MODULE_STATE).tmp $(LSJ_MODULE_STATE).relink \
    $(LSJ_LINK_STATE) $(LSJ_LINK_STATE).tmp
APP_AFTER_LINK = $(call lsj_record,$(LSJ_LINK_INPUTS),$(LSJ_LINK_STATE))

ifneq ($(LSJ_MODULE_INPUTS),$(shell cat "$(LSJ_MODULE_STATE)" 2>/dev/null))
$(EXE) $(TRANSITION_MAIN): lsj-rebuild
endif
ifneq ($(LSJ_LINK_INPUTS),$(shell cat "$(LSJ_LINK_STATE)" 2>/dev/null))
$(EXE): lsj-rebuild
endif
.PHONY: lsj-rebuild

$(TRANSITION_MAIN): $(TRANSITION_MAIN:.o=.f90)
	rm -f "$(LSJ_MODULE_STATE)" "$(LSJ_LINK_STATE)"
	$(APP_COMPILE_FORTRAN) -o "$@" "$(TRANSITION_MAIN:.o=.f90)"
	$(call lsj_record,$(LSJ_MODULE_INPUTS),$(LSJ_MODULE_STATE))

ifneq ($(filter %_mpi,$(APP_NAME)),)
read_transition_options.o: read_multipole_options.o
merge_transition_csf_bases.o: load_final_transition_basis.o load_initial_transition_basis.o merge_transition_basis_records.o
rtransition_mpi_main.o: $(filter-out rtransition_mpi_main.o,$(OBJS))
endif

transition_mpi_coordination.o: transition_collectives.o
