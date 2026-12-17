#ifndef LATTICE_CUH
#define LATTICE_CUH

#include "node.cuh"
#include "structure.cuh"
#include "cuda_utils.cuh"

#define IDX(x, y, width) ((y) * (width) + (x))

// Data layout (Array of Structures) 
typedef struct Lattice
{
    // Grid dimensions.
    int width, height;

    // 1D grid of nodes [height][width], DEVICE copy (used by all kernels).
    Node *d_grid;

    // Device buffer holding the inlet velocity profile [height].
    float *d_inlet_velocity_profile;

    // Physical and numerical parameters.
    float tau, omega;

    // Current simulation timestep.
    int current_step;
} Lattice;

/* ------------------------------------------------------------------ */
/* Host API (same names as the CPU version)                            */
/* ------------------------------------------------------------------ */

// Initialize and allocate the lattice (host + device memory).
__host__ Lattice *lattice_initialize(int width, int height, float tau);

// Initialize the channel flow with a parabolic velocity profile.
// Initializes on the host, then copies the lattice to the device.
__host__ void lattice_initialize_channel_flow(Lattice *lattice, float u_max);

// Copy the grid from host to device.
__host__ void lattice_copy_to_device(Lattice *lattice);

// Copy the grid from device to host (cudaMemcpy of the whole Node array).
__host__ void lattice_copy_to_host(Lattice *lattice);

// Save parameters on CSV file (calls lattice_copy_to_host first).
__host__ int lattice_save_csv(Lattice *lattice, const char *filename);

// Free host and device memory.
__host__ void lattice_destroy(Lattice *lattice);

/* ------------------------------------------------------------------ */
/* Kernels                                                             */
/* ------------------------------------------------------------------ */

// One thread per node, 2D launch. Skips obstacle nodes.
// Computes macroscopic quantities, then BGK collision.
__global__ void lattice_collide_kernel(Lattice *d_lattice);

// One thread per node, 2D launch. Pull-scheme streaming: each node reads the
// post-collision distribution of its neighbors and writes new_distribution.
// Nodes whose upstream neighbor is outside the domain or an obstacle are left
// to the boundary kernels.
__global__ void lattice_stream_kernel(Lattice *d_lattice);

// One thread per node, 2D launch. Copies new_distribution -> distribution.
__global__ void lattice_swap_kernel(Lattice *d_lattice);

// One thread per row (height threads). Zou-He velocity inlet at x = 0.
__global__ void lattice_inlet_kernel(Lattice *d_lattice);

// One thread per row (height threads). Zou-He constant-density outlet at x = width-1.
__global__ void lattice_outlet_kernel(Lattice *d_lattice);

// One thread per node, 2D launch. Halfway bounce-back at top/bottom walls and
// at obstacle neighbors.
__global__ void lattice_bounce_back_kernel(Lattice *d_lattice);

#endif