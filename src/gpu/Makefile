# Compiler
NVCC = nvcc

# Compiler flags
NVCCFLAGS = -O3 -use_fast_math -c -Xcompiler -fPIC --device-link

# Source files
SRC = cuda_math.cu cuda_vortpart.cu cuda_apply_multipole.cu cuda_direct_sum.cu cuda_flowfield_part.cu cuda_update_vel.cu

# Object files
OBJ = $(SRC:.cu=.o)

all: cuda_interface.cuh $(OBJ)

# Rule to compile the CUDA source files into object files
%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -o $@ $<

# Rule to clean the object files
clean:
	rm -f $(OBJ) 