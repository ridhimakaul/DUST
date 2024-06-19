# Compiler
NVCC = nvcc

# Compiler flags
NVCCFLAGS = -O3 -use_fast_math -c -Xcompiler -fPIC --device-link

# Source files
SRC = cuda_math.cu cuda_vortpart.cu apply_multipole_gpu.cu UpdateWake.cu flowfield_test_gpu.cu UpdateVel.cu UpdateMultipole.cu

# Object files
OBJ = $(SRC:.cu=.o)

all: $(OBJ)

# Rule to compile the CUDA source files into object files
%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -o $@ $<
