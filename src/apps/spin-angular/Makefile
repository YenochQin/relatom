APP_NAME = spin-angular
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rangular_support spin_angular breit_angular_support core grasp_shared
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	rangular_reuse.o \
	rangular_input.o \
	read_calculation_options.o \
	write_mcp_sparsity_summary.o \
	compute_mcp_angular_coefficients.o \
	configure_debug_output.o \
	open_mcp_outputs.o \
	rangular_main.o

include ../../lib/spin-angular_support/legacy-rangular.mk
