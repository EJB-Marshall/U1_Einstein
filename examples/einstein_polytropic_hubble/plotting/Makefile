FC = gfortran
# FFLAGS = -Wall -Wextra -O3 -fbounds-check -I/opt/homebrew/include -fopenmp 
FFLAGS = -Wall -Wextra -O3 -I/opt/homebrew/include -fopenmp 
SRC_DIR = ../../../src
LIB_DIR = ../../../src
LIB_NAME = libCS_modules.a
LDFLAGS = -fopenmp -L/opt/homebrew/lib \
		-lhdf5_fortran -lhdf5_f90cstub -lhdf5 

# Include path for modules
INCLUDE_FLAGS = -I$(SRC_DIR)

# Library linking
LIB_FLAGS = -L$(LIB_DIR) -lCS_modules


#-------------------------
# Local SRC and Objects 
#-------------------------
SRC = compute_norm.f90 

# Object files
OBJ = $(SRC:.f90=.o)


#-------------------------
# Compilation
#-------------------------

.PHONY: clean


# Build executable
main: $(OBJ) $(LIB_DIR)/$(LIB_NAME)
	$(FC) $(FFLAGS) -o $@ $(OBJ) $(LIB_FLAGS) $(LDFLAGS)
	@echo "Executable created successfully"

# Check AMR Library is (re)built
$(LIB_DIR)/$(LIB_NAME): force-src
	$(MAKE) -C $(SRC_DIR)

# Force check of SRC (make will decide if rebuild is needed)
force-src:

%.o : %.f90
	$(FC) $(FFLAGS) $(INCLUDE_FLAGS)  -o $@ -c $<


# Clean up object/mod/executable files etc. 

clean:
	@rm -f *.o *.mod

#-------------------------
# Dependencies 
#-------------------------
compute_norm.o: $(LIB_DIR)/$(LIB_NAME)


