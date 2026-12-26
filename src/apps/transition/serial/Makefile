APP_NAME = transition
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core relatom_base
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	rtransition_main.o

include ../common/legacy-transition.mk
