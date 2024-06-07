#include <iostream>
#include <cuda.h>
#include <math.h>

// Array differences are also something to watch out for!
// Fortran stores arrays in column-major order unlike  C’s row-major order

extern "C" {
    void UpdateMultipole(
                         // Octree Matrix
                         int total_neighbours[],
                         int octree_neighbours[][27],
                         // Cell ID from which the particle is from
                         int particle_cell_id[],      
                         // Particle ID
                         int particle_id[], 
                         // Particle quantities
                         float particle_cen[], 
                         float particle_dir[], 
                         float particle_Vortex[],
                         float particle_mag[], 
                         float particle_vol[],
                         // Number of particles
                         int total_particles,
                         // Output quantities
                         float* result_vel, 
                         float* result_rotu, 
                         float* result_stretch, 
                         float* result_diff,
                         // Boolean
                         bool use_vs, 
                         bool use_divfilt, 
                         bool use_vd);
}

void UpdateMultipole(
                    // Octree Matrix
                    int total_neighbours[],
                    int octree_neighbours[][27],
                    // Cell ID from which the particle is from
                    int particle_cell_id[],      
                    // Particle ID
                    int particle_id[], 
                    // Particle quantities
                    float particle_cen[], 
                    float particle_dir[], 
                    float particle_Vortex[],
                    float particle_mag[], 
                    float particle_vol[],
                    // Number of particles
                    int total_particles,
                    // Output quantities
                    float* result_vel, 
                    float* result_rotu, 
                    float* result_stretch, 
                    float* result_diff,
                    // Boolean
                    bool use_vs, 
                    bool use_divfilt, 
                    bool use_vd){

    // debug print (check the data on the host side transfered from fortran)
    std::cout << "octree_neighbours:" << std::endl;

    for (int j = 0; j < 27; ++j) {
        std::cout << octree_neighbours[j][1] << " ";
    }

    /*
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl; 
    std::cout << "size = " << size << std::endl;*/
}
