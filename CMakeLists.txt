#Specify minimum version of Cmake
CMAKE_MINIMUM_REQUIRED(VERSION 2.6...3.21)

#Project name
OPTION(USE_CUDA "Enable CUDA for acceleration" OFF) 
IF (USE_CUDA) 
  PROJECT(Dust LANGUAGES Fortran CUDA CXX C)
  ADD_DEFINITIONS(-DUSE_CUDA)
ELSE() 
  PROJECT(Dust)   
  ENABLE_LANGUAGE(Fortran) 
ENDIF() 

LIST(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

#BUG in CMake 3.7.x policy error in finding OpenMP raises unwanted warnings
IF(POLICY CMP0012)
  CMAKE_POLICY(SET CMP0012 NEW)
ENDIF()

#CMake 3.15.2 raises blocking warnings unless setting:
IF(POLICY CMP0074)
  CMAKE_POLICY(SET CMP0074 NEW)
ENDIF()

#Set folders
SET(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/bin)
SET(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/include)
SET(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)
SET(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib)


# ======================= OPTIONS ========================
SET(PRECISION "DOUBLE" CACHE STRING "Computation precision")
SET_PROPERTY(CACHE PRECISION PROPERTY STRINGS "DOUBLE" "SINGLE")
IF(PRECISION STREQUAL "SINGLE")
  ADD_DEFINITIONS(-DDUST_PRECISION=1)
ELSEIF(PRECISION STREQUAL "DOUBLE")
  ADD_DEFINITIONS(-DDUST_PRECISION=2)
ELSE()
  MESSAGE(ERROR "Unknown computational precision")
ENDIF()

set(WITH_PRECICE "NO" CACHE STRING "Compile with PreCICE")
SET_PROPERTY(CACHE WITH_PRECICE PROPERTY STRINGS "NO" "YES")
IF(WITH_PRECICE STREQUAL "YES")
  ADD_DEFINITIONS(-DUSE_PRECICE)
ELSEIF(WITH_PRECICE STREQUAL "NO")
  # Do nothing
ELSE()
  MESSAGE(ERROR "Unknown choice for WITH_PRECICE")
ENDIF()

SET(KERNEL "ROSENHEAD" CACHE STRING "Kernel to be used for the FMM") #Switch default to HOA? 
SET_PROPERTY(CACHE KERNEL PROPERTY STRINGS "ROSENHEAD" "HOA")
IF(KERNEL STREQUAL "ROSENHEAD")
  ADD_DEFINITIONS(-DDUST_KERNEL=1)
ELSEIF(KERNEL STREQUAL "HOA")
  ADD_DEFINITIONS(-DDUST_KERNEL=2)
ELSE()
  MESSAGE(ERROR "Unknown computational precision")
ENDIF()

# ======================== COMPILER ========================
OPTION(USE_OpenMP "Use OpenMP to enamble <omp.h>" ON)

# Apple silicon 
IF(APPLE AND USE_OpenMP)
  IF(CMAKE_C_COMPILER_ID MATCHES "Clang")
    SET(OpenMP_C "${CMAKE_C_COMPILER}")
    SET(OpenMP_C_FLAGS "-fopenmp=libomp -Wno-unused-command-line-argument")
    SET(OpenMP_C_LIB_NAMES "libomp" "libgomp" "libiomp5")
    SET(OpenMP_libomp_LIBRARY ${OpenMP_C_LIB_NAMES})
    SET(OpenMP_libgomp_LIBRARY ${OpenMP_C_LIB_NAMES})
    SET(OpenMP_libiomp5_LIBRARY ${OpenMP_C_LIB_NAMES})
  ENDIF()
  IF(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    SET(OpenMP_CXX "${CMAKE_CXX_COMPILER}")
    SET(OpenMP_CXX_FLAGS "-fopenmp=libomp -Wno-unused-command-line-argument")
    SET(OpenMP_CXX_LIB_NAMES "libomp" "libgomp" "libiomp5")
    SET(OpenMP_libomp_LIBRARY ${OpenMP_CXX_LIB_NAMES})
    SET(OpenMP_libgomp_LIBRARY ${OpenMP_CXX_LIB_NAMES})
    SET(OpenMP_libiomp5_LIBRARY ${OpenMP_CXX_LIB_NAMES})
  ENDIF()
ENDIF()

IF(USE_OpenMP)
  FIND_PACKAGE(OpenMP REQUIRED)
ENDIF(USE_OpenMP)

FIND_PACKAGE(OpenMP)
IF (OPENMP_FOUND)
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${OpenMP_Fortran_FLAGS}")
  SET(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
ENDIF()

IF (NOT CMAKE_BUILD_TYPE)
  SET (CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build, options are: Debug or Release." FORCE)
  SET_PROPERTY(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Release Debug)
ENDIF (NOT CMAKE_BUILD_TYPE)

IF (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp ")
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Wno-unused-function -Wno-character-truncation ")
  SET(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS} -O3 -g -fopenmp")
  SET(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS} -O3 -g -fopenmp")
  SET(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS} -ggdb -g -O0 -fopenmp -pedantic -Wall -Wconversion -Wconversion-extra -fcheck=all -fcheck=bounds -fall-intrinsics -finit-real=snan -ffpe-trap=invalid -finit-integer=-666 -Wintrinsics-std -fbacktrace -Wno-unused-dummy-argument")
ELSEIF(CMAKE_Fortran_COMPILER_ID MATCHES "Intel") 
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fpp -heap-arrays 10")
  SET(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS} -O2 -g -xHost")
  SET(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS}  -O2 -g -xHost")
  SET(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS} -g -O0 -stand f08 -check all -check noarg_temp_created -warn all -fpe0 -traceback -ftrapuv -fp-stack-check -assume norealloc_lhs")
ELSE()
  MESSAGE(ERROR "Unknown compiler")
ENDIF()

# CUDA NVCC Compiler 
IF(USE_CUDA) 

  FIND_PACKAGE(CUDAToolkit REQUIRED) 
  IF  (CUDAToolkit_FOUND)
    message( STATUS "Found CUDA ${CUDA_VERSION}" )
    message( STATUS "    CUDA_CUDART_LIBRARY: CUDA::cudart" )
    #message( STATUS "    CUDA_CUBLAS_LIBRARIES: CUDA::cublas" ) 
    include_directories( ${CUDAToolkit_INCLUDE_DIRS} )

        IF (GPU_TARGET)
            # Map names to architectures.
            if (GPU_TARGET MATCHES Fermi)
                set( GPU_TARGET "${GPU_TARGET} sm_20" )
            endif()

            if (GPU_TARGET MATCHES Kepler)
                set( GPU_TARGET "${GPU_TARGET} sm_30 sm_35 sm_37" )
            endif()

            if (GPU_TARGET MATCHES Maxwell)
                set( GPU_TARGET "${GPU_TARGET} sm_50" )
            endif()

            if (GPU_TARGET MATCHES Pascal)
                set( GPU_TARGET "${GPU_TARGET} sm_60" )
            endif()

            if (GPU_TARGET MATCHES Volta)
                set( GPU_TARGET "${GPU_TARGET} sm_70" )
            endif()

            if (GPU_TARGET MATCHES Turing)
                set( GPU_TARGET "${GPU_TARGET} sm_75" )
            endif()

            if (GPU_TARGET MATCHES Ampere)
                set( GPU_TARGET "${GPU_TARGET} sm_80" )
            endif()

            if (GPU_TARGET MATCHES Hopper)
                set( GPU_TARGET "${GPU_TARGET} sm_90" )
            endif()

            # Find all sm_XY and sm_XYZ, then strip off sm_.
            string( REGEX MATCHALL "sm_[0-9][0-9]+" sms "${GPU_TARGET}" )
            string( REPLACE "sm_" "" __cuda_architectures "${sms}" )

            if (NOT __cuda_architectures)
                message( FATAL_ERROR
                         "GPU_TARGET must contain ${CUDA_NAMES}. "
                         "Was: ${GPU_TARGET}" )
            endif()

            set( CMAKE_CUDA_ARCHITECTURES "${__cuda_architectures}" )
  ENDIF()

        message( STATUS "    Compile for CMAKE_CUDA_ARCHITECTURES=${CMAKE_CUDA_ARCHITECTURES}" )
  ENDIF()
  IF (CUDA_FOUND)
    SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${CUDA_NVCC_FLAGS}")
    SET(CUDA_NVCC_FLAGS "${CUDA_NVCC_FLAGS}") 
    SET(CMAKE_CUDA_NVCC_FLAGS_RELEASE "${CUDA_NVCC_FLAGS} -O3 -use_fast_math -c -Xcompiler -fPIC -device-link") 
    SET(CMAKE_CUDA_NVCC_FLAGS_DEBUG   "${CUDA_NVCC_FLAGS} -G -g -O0 -c -Xcompiler -fPIC -device-link --ptxas-options=-v --device-debug -lineinfo")
  ENDIF()
ENDIF()


# ======================== LIBRARIES ============================

#> Lapack -------------------------------------------------------
OPTION(USE_MKL "Use MKL libraries instead of BLAS/LAPACK" OFF)
IF (USE_MKL)
  FIND_PACKAGE(MKL REQUIRED) 
  LIST(APPEND incldirs ${MKL_INCLUDE_DIRS}) 
  LIST(APPEND linkedlibs "-Wl,--start-group" ${MKL_LIBRARIES} "-Wl,--end-group" pthread dl)
  IF(CMAKE_Fortran_COMPILER_ID MATCHES "Intel") 
    SET(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE} -mkl")
    SET(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_PROFILE} -mkl")
    SET(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -mkl")
  ENDIF() 
ELSE()
  FIND_PACKAGE(LAPACK REQUIRED)
  LIST(APPEND linkedlibs ${LAPACK_LIBRARIES})
ENDIF()

#> HDF5 ---------------------------------------------------------
FIND_PACKAGE(HDF5 REQUIRED COMPONENTS C Fortran)
LIST(APPEND linkedlibs ${HDF5_LIBRARIES})

#> CGNS ---------------------------------------------------------
SET(CGNS_INC "/usr/include" CACHE STRING "Include path for cgns headers") 
SET(CGNS_LIB "/usr/lib" CACHE STRING "Path of the cgns library") 
LIST(APPEND linkedlibs cgns)

#> PreCICE ------------------------------------------------------
IF(WITH_PRECICE STREQUAL "YES")
  SET(PRECICE_INC "/usr/include"   CACHE STRING "Include path for PreCICE fortran interface") 
  SET(PRECICE_LIB "/usr/local/lib" CACHE STRING "Path of the PreCICE library") 
  LIST(APPEND linkedlibs precice)
ENDIF()

#set the includes
INCLUDE_DIRECTORIES(${incldirs} ${PRECICE_INC} ${CGNS_INC} ${HDF5_INCLUDE_DIRS})

#set the link path
LINK_DIRECTORIES(${PRECICE_LIB} ${CGNS_LIB} ${HDF5_LIBRARY_DIRS})

# ======================== VERSION ============================

#Generate the version
EXECUTE_PROCESS(COMMAND
  git describe --match=NeVeRmAtCh --always --abbrev=40 --dirty
  WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
  OUTPUT_VARIABLE GIT_SHA1
  ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)

EXECUTE_PROCESS(COMMAND
  git describe
  WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
  OUTPUT_VARIABLE GIT_VERS
  ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)

EXECUTE_PROCESS(COMMAND
  git symbolic-ref -q --short HEAD
  WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
  OUTPUT_VARIABLE GIT_BRAN
  ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)

configure_file( "${PROJECT_SOURCE_DIR}/src/general/mod_version.f90.in" 
                "${PROJECT_SOURCE_DIR}/src/general/mod_version.f90")

# ======================== SOURCE_FILE ============================

#add files
FILE(GLOB_RECURSE F90_SRC ${PROJECT_SOURCE_DIR}/src/geo/*.f90 
                          ${PROJECT_SOURCE_DIR}/src/general/*.f90
                          ${PROJECT_SOURCE_DIR}/src/aeroel/*.f90 
                          ${PROJECT_SOURCE_DIR}/src/linsys/*.f90
                          ${PROJECT_SOURCE_DIR}/src/io/*.f90
                          ${PROJECT_SOURCE_DIR}/src/post/*.f90
                          ${PROJECT_SOURCE_DIR}/src/options/*.f90 
                          ${PROJECT_SOURCE_DIR}/src/viscosity/*.f90
                          ${PROJECT_SOURCE_DIR}/src/fmm/*.f90) 

IF (WITH_PRECICE STREQUAL "YES") # add precice files 
  FILE(GLOB F90_SRC_PRECICE ${PROJECT_SOURCE_DIR}/src/precice/*.f90)
  LIST(APPEND F90_SRC ${F90_SRC_PRECICE})
endif()

IF (USE_CUDA)  # add interface with NVCC 
  FILE(GLOB F90_SRC_CUDA  ${PROJECT_SOURCE_DIR}/src/cuda/mod_cudainterface.f90) 
  LIST(APPEND F90_SRC ${F90_SRC_CUDA}) 
ENDIF()

#create a library DUST
ADD_LIBRARY(dustlibF90 OBJECT ${F90_SRC})
ADD_LIBRARY(dustlib STATIC $<TARGET_OBJECTS:dustlibF90>) 

# CUDA 
IF (USE_CUDA)
  INCLUDE_DIRECTORIES(${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES} ${PROJECT_SOURCE_DIR}/src/cuda) 
  SET(CMAKE_CUDA_SEPARABLE_COMPILATION ON) 
  # add Cuda files  
  FILE(GLOB_RECURSE CUDA_SRC ${PROJECT_SOURCE_DIR}/src/cuda/*.cu) 
  ADD_LIBRARY(cuda_objects OBJECT ${CUDA_SRC}) 
  # create Cuda library 
  SET_TARGET_PROPERTIES(cuda_objects PROPERTIES CUDA_SEPARABLE_COMPILATION ON) 
  ADD_LIBRARY(cuda_functions STATIC $<TARGET_OBJECTS:cuda_objects>) 
  SET_TARGET_PROPERTIES(cuda_functions PROPERTIES CUDA_STANDARD 14)
  TARGET_LINK_LIBRARIES(cuda_functions PRIVATE CUDA::cudart)
ENDIF() 

# ======================== LINK EXECUTABLE ============================

#add executables to be compiled
IF (USE_CUDA) 

  #dust
  ADD_EXECUTABLE(dust  ${PROJECT_SOURCE_DIR}/src/dust.f90)
  ADD_DEPENDENCIES(dust dustlib cuda_functions)
  TARGET_LINK_LIBRARIES(dust PRIVATE dustlib cuda_functions ${linkedlibs} stdc++ CUDA::cudart)  
  TARGET_INCLUDE_DIRECTORIES(dust PRIVATE ${PROJECT_SOURCE_DIR}/src/cuda) 

  #dust_pre
  ADD_EXECUTABLE(dust_pre  ${PROJECT_SOURCE_DIR}/src/dust_pre.f90)
  ADD_DEPENDENCIES(dust_pre dustlib cuda_functions)
  TARGET_LINK_LIBRARIES(dust_pre PRIVATE dustlib cuda_functions ${linkedlibs} stdc++ CUDA::cudart)
  TARGET_INCLUDE_DIRECTORIES(dust_pre PRIVATE ${PROJECT_SOURCE_DIR}/src/cuda) 

  #dust_post 
  ADD_EXECUTABLE(dust_post  ${PROJECT_SOURCE_DIR}/src/dust_post.f90)
  ADD_DEPENDENCIES(dust_post dustlib cuda_functions)
  TARGET_LINK_LIBRARIES(dust_post PRIVATE dustlib cuda_functions ${linkedlibs} stdc++ CUDA::cudart)
  TARGET_INCLUDE_DIRECTORIES(dust_post PRIVATE ${PROJECT_SOURCE_DIR}/src/cuda) 

  #dust_test 
  ADD_EXECUTABLE(dust_test  ${PROJECT_SOURCE_DIR}/src/dust_test.f90)
  ADD_DEPENDENCIES(dust_test dustlib cuda_functions)
  TARGET_LINK_LIBRARIES(dust_test PRIVATE dustlib cuda_functions ${linkedlibs} stdc++ CUDA::cudart) 
  TARGET_INCLUDE_DIRECTORIES(dust_test PRIVATE ${PROJECT_SOURCE_DIR}/src/cuda) 

  #dust_post_test 
  ADD_EXECUTABLE(dust_post_test  ${PROJECT_SOURCE_DIR}/src/dust_post_test.f90)
  ADD_DEPENDENCIES(dust_post_test dustlib cuda_functions)
  TARGET_LINK_LIBRARIES(dust_post_test PRIVATE dustlib cuda_functions ${linkedlibs} stdc++ CUDA::cudart) 
  TARGET_INCLUDE_DIRECTORIES(dust_post_test PRIVATE ${PROJECT_SOURCE_DIR}/src/cuda) 

ELSE() 

  # dust 
  ADD_EXECUTABLE(dust  ${PROJECT_SOURCE_DIR}/src/dust.f90)
  ADD_DEPENDENCIES(dust dustlib)
  TARGET_LINK_LIBRARIES(dust dustlib ${linkedlibs})

  #dust_pre
  ADD_EXECUTABLE(dust_pre  ${PROJECT_SOURCE_DIR}/src/dust_pre.f90)
  ADD_DEPENDENCIES(dust_pre dustlib)
  TARGET_LINK_LIBRARIES(dust_pre  dustlib ${linkedlibs})

  #dust_post
  ADD_EXECUTABLE(dust_post  ${PROJECT_SOURCE_DIR}/src/dust_post.f90)
  ADD_DEPENDENCIES(dust_post dustlib)
  TARGET_LINK_LIBRARIES(dust_post  dustlib ${linkedlibs})

  #dust_test
  ADD_EXECUTABLE(dust_test  ${PROJECT_SOURCE_DIR}/src/dust_test.f90)
  ADD_DEPENDENCIES(dust_test dustlib)
  TARGET_LINK_LIBRARIES(dust_test dustlib ${linkedlibs})

  #dust_post_test
  ADD_EXECUTABLE(dust_post_test  ${PROJECT_SOURCE_DIR}/src/dust_post_test.f90)
  ADD_DEPENDENCIES(dust_post_test dustlib)
  TARGET_LINK_LIBRARIES(dust_post_test dustlib ${linkedlibs})

ENDIF()

# copy binaries in usr/local/bin 
INSTALL(TARGETS dust dust_pre dust_post dust_test dust_post_test DESTINATION bin)


