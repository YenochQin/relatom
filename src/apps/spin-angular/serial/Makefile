APP_NAME = spin-angular
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rangular_support angular_runtime relatom_base
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	angular_pair_cache.o \
	rangular_reuse.o \
	rangular_input.o \
	read_calculation_options.o \
	write_mcp_sparsity_summary.o \
	angular_serial_block.o \
	compute_mcp_angular_coefficients.o \
	open_mcp_outputs.o \
	angular_serial_run.o \
	rangular_main.o

include ../common/legacy-rangular.mk
