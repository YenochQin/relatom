# Use the libraries and Fortran modules of a Suite build or installation.
GRASP_MODULE_ROOT ?= $(if $(wildcard $(GRASP)/modules/core $(GRASP)/modules/angular_runtime),$(GRASP)/modules,$(GRASP)/lib)
GRASP_MODULE_DIRS := $(addprefix $(GRASP_MODULE_ROOT)/,$(APP_LIBRARIES))
# Installed archives ship the shared modules in their own directories.
ifneq ($(filter core angular_runtime,$(APP_LIBRARIES)),)
GRASP_MODULE_DIRS += $(wildcard $(GRASP_MODULE_ROOT)/angular_primitives)
endif
# A live build keeps those modules separate from the two collector variants.
ifneq ($(filter spin_angular angular_runtime,$(APP_LIBRARIES)),)
GRASP_MODULE_DIRS += $(wildcard $(GRASP_MODULE_ROOT)/spin_angular_shared)
endif
GRASP_MODULE_FILES := $(filter-out $(addprefix %/,$(APP_TRACKED_MODULES)),\
    $(wildcard $(addsuffix /*.mod,$(GRASP_MODULE_DIRS))))
GRASP_LIBRARIES := $(APP_LIBRARIES) csf_descriptor
GRASP_ARCHIVES := $(foreach library,$(GRASP_LIBRARIES),$(GRASP)/lib/lib$(library).a)
FC_MODULES = $(foreach directory,$(GRASP_MODULE_DIRS),-I"$(directory)")
APP_COMPILE_FORTRAN = $(APP_FC) -c $(APP_FFLAGS) $(FC_MODULES)
ifeq ($(shell uname -s),Darwin)
GRASP_SYSTEM_LIBS ?= -lm -framework CoreFoundation
else
GRASP_SYSTEM_LIBS ?= -lm -ldl -pthread
endif
LIBS = -L "$(GRASP)/lib" $(addprefix -l,$(GRASP_LIBRARIES)) $(GRASP_SYSTEM_LIBS)

$(EXE): $(OBJS) $(APP_EXTRA_OBJECTS) $(GRASP_ARCHIVES)
	mkdir -p "$(@D)"
	$(APP_FC) -o "$@" $(OBJS) $(APP_EXTRA_OBJECTS) $(APP_LDFLAGS) $(LIBS) $(LAPACK_LIBS)
	$(APP_AFTER_LINK)

# Library interfaces carry compiler-visible procedure and type definitions.
$(OBJS) $(APP_EXTRA_OBJECTS): $(GRASP_MODULE_FILES)

# Remove obsolete local modules before any compiler can prefer them to -I paths.
ifneq ($(wildcard $(APP_RETIRED_MODULES)),)
$(EXE) $(OBJS) $(APP_EXTRA_OBJECTS): remove-retired-application-modules
.PHONY: remove-retired-application-modules
# Invalidate objects and their build records before removing the old interfaces.
remove-retired-application-modules:
	rm -f $(OBJS) $(APP_EXTRA_OBJECTS) $(APP_EXTRA_CLEAN_FILES)
	rm -f $(APP_RETIRED_MODULES)
endif

%.o: %.f90
	$(APP_COMPILE_FORTRAN) -o "$@" "$<"

.PHONY: clean
clean:
	rm -f "$(EXE)" $(OBJS) $(APP_EXTRA_OBJECTS) $(APP_EXTRA_CLEAN_FILES) *.mod
