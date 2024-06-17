# Compiler
NVCC = nvcc

# Compiler flags
NVCCFLAGS = -use_fast_math -c -O3 -Xcompiler -fPIC

# Source files
SRC = apply_multipole_gpu.cu UpdateWake.cu flowfield_test_gpu.cu UpdateVel.cu UpdateMultipole.cu

# Object files
OBJ = $(SRC:.cu=.o)

all: $(OBJ)

# Rule to compile the CUDA source files into object files
%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -o $@ $<
