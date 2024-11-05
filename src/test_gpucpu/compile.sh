#!/bin/bash

# Compile the CUDA code
nvcc -c cuda_ker.cu -o cuda_ker.o
if [ $? -ne 0 ]; then
    echo "Error compiling cuda_ker.cu"
    exit 1
fi

# Compile the Fortran modules
gfortran -fopenmp -c cuda_bind.f90 -o cuda_bind.o
if [ $? -ne 0 ]; then
    echo "Error compiling cuda_bind.f90"
    exit 1
fi

gfortran -fopenmp -c main.f90 -o main.o
if [ $? -ne 0 ]; then
    echo "Error compiling main.f90"
    exit 1
fi

# Link all the object files together
gfortran -fopenmp -o main main.o cuda_bind.o cuda_ker.o -lcudart 
if [ $? -ne 0 ]; then
    echo "Error linking object files"
    exit 1
fi

echo "Compilation and linking successful. Run ./main to execute."