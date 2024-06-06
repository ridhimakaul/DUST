# Compiler
NVCC = nvcc

# Compiler flags
NVCCFLAGS = -dc -use_fast_math -c -O3 -Xcompiler -fPIC

# Source files
SRC = math.cu UpdateWake.cu flowfield_test_gpu.cu UpdateVel.cu

# Object files
OBJ = $(SRC:.cu=.o)

# Default target
all: $(OBJ)

# Rule to compile the CUDA source files into object files
%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -o $@ $<

# Clean up
clean:
	rm -f $(OBJ)
