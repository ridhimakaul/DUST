#include <iostream>
#include <cuda.h>
#include <math.h>


extern "C" {
    void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        int *p_octree_particles_id, int octree_particles_id_row, int octree_particles_id_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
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

void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        int *p_octree_particles_id, int octree_particles_id_row, int octree_particles_id_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
        // Output quantities
        float* result_vel, 
        float* result_rotu, 
        float* result_stretch, 
        float* result_diff,
        // Boolean
        bool use_vs, 
        bool use_divfilt, 
        bool use_vd){

        // Convert the column-major order array to a 2D array
        int octree_leaves[octree_leaves_row][octree_leaves_col];
        int octree_particles_id[octree_particles_id_row][octree_particles_id_col];
        float octree_leaf_cen[octree_leaf_cen_row][octree_leaf_cen_col];
        int octree_neighbours[octree_neighbours_row][octree_neighbours_col];
        int octree_leaf_neigh[octree_leaf_neigh_row][octree_leaf_neigh_col];

        for (size_t i = 0; i < octree_leaves_row; i++) {
            for (size_t j = 0; j < octree_leaves_col; j++) {
                octree_leaves[i][j] = p_octree_leaves[i + j * octree_leaves_row];
            }
        }

        for (size_t i = 0; i < octree_leaf_cen_row; i++) {
            for (size_t j = 0; j < octree_leaf_cen_col; j++) {
                octree_leaf_cen[i][j] = p_octree_leaf_cen[i + j * octree_leaf_cen_row];
            }
        }

        for (size_t i = 0; i < octree_neighbours_row; i++) {
            for (size_t j = 0; j < octree_neighbours_col; j++) {
                octree_neighbours[i][j] = p_octree_neighbours[i + j * octree_neighbours_row];
            }
        }
        //for (size_t i = 0; i < octree_particles_id_row; i++) {
        //    for (size_t j = 0; j < octree_particles_id_col; j++) {
        //        octree_particles_id[i][j] = p_octree_particles_id[i + j * octree_particles_id_row];
        //        printf("%i ", p_octree_particles_id[i + j * octree_particles_id_row]); // Column-major order
//
        //    }
        //}
        /*
        for (size_t i = 0; i < octree_leaf_cen_row; i++) {
            for (size_t j = 0; j < octree_leaf_cen_col; j++) {
                octree_leaf_cen[i][j] = p_octree_leaf_cen[i + j * octree_leaf_cen_row];
            }
        }

        for (size_t i = 0; i < octree_neighbours_row; i++) {
            for (size_t j = 0; j < octree_neighbours_col; j++) {
                octree_neighbours[i][j] = p_octree_neighbours[i + j * octree_neighbours_row];
            }
        }
        
        for (size_t i = 0; i < octree_leaf_neigh_row; i++) {
            for (size_t j = 0; j < octree_leaf_neigh_col; j++) {
                octree_leaf_neigh[i][j] = p_octree_leaf_neigh[i + j * octree_leaf_neigh_row];
            }
        }*/

        //// Print the matrix
        //for (int i = 0; i < octree_leaf_cen_row; i++) {
        //    for (int j = 0; j < octree_leaf_cen_col; j++) {
        //        printf("%i ", octree_leaf_cen[i][j]); // Column-major order
        //    }
        //    printf("\n");
        //}


        }
