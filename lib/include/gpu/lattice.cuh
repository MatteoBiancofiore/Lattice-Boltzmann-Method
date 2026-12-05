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

    // 1D grid of nodes [height][width], HOST copy (used for init and CSV output).
    Node *grid;

    // 1D grid of nodes [height][width], DEVICE copy (used by all kernels).
    Node *d_grid;

    // D2Q9 lattice structure (host and device copies).
    const Structure *structure;
    Structure *d_structure;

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
Lattice *lattice_initialize(int width, int height, const Structure *structure, float tau);

// Initialize the channel flow with a parabolic velocity profile.
// Initializes on the host, then copies the grid to the device.
void lattice_initialize_channel_flow(Lattice *lattice, float u_max);

// Free host and device memory.
void lattice_destroy(Lattice *lattice);

// Perform the collision step on all fluid nodes (launches lattice_collide_kernel).
void lattice_collide(Lattice *lattice);

// Stream particle distribution functions across the lattice
// (launches lattice_stream_kernel, then lattice_swap_kernel).
void lattice_stream(Lattice *lattice);

// Apply boundary conditions:
// - Zou-He velocity boundary at the inlet.
// - Zou-He constant-density boundary at the outlet.
// - Halfway bounce-back at walls and obstacle.
// NAIVE: inlet_velocity_profile is a HOST array and is copied to the device
// at every call (visible as a cudaMemcpy HtoD in nsys).
void lattice_apply_boundary_conditions(Lattice *lattice, const float inlet_velocity_profile[], float outlet_density);

// Copy the grid from device to host (cudaMemcpy of the whole Node array).
void lattice_copy_to_host(Lattice *lattice);

// Copy the grid from host to device.
void lattice_copy_to_device(Lattice *lattice);

// Save parameters on CSV file (calls lattice_copy_to_host first).
int lattice_save_csv(Lattice *lattice, const char *filename);

/* ------------------------------------------------------------------ */
/* Kernels                                                             */
/* ------------------------------------------------------------------ */

// One thread per node, 2D launch. Skips obstacle nodes.
// Computes macroscopic quantities, then BGK collision.
__global__ void lattice_collide_kernel(Node *grid, const Structure *structure,
                                       int width, int height, float omega);

// One thread per node, 2D launch. Pull-scheme streaming: each node reads the
// post-collision distribution of its neighbors and writes new_distribution.
// Nodes whose upstream neighbor is outside the domain or an obstacle are left
// to the boundary kernels.
__global__ void lattice_stream_kernel(Node *grid, const Structure *structure,
                                      int width, int height);

// One thread per node, 2D launch. Copies new_distribution -> distribution.
__global__ void lattice_swap_kernel(Node *grid, int width, int height);

// One thread per row (height threads). Zou-He velocity inlet at x = 0.
__global__ void lattice_inlet_kernel(Node *grid, const float *inlet_velocity_profile,
                                     int width, int height);

// One thread per row (height threads). Zou-He constant-density outlet at x = width-1.
__global__ void lattice_outlet_kernel(Node *grid, float outlet_density,
                                      int width, int height);

// One thread per node, 2D launch. Halfway bounce-back at top/bottom walls and
// at obstacle neighbors.
__global__ void lattice_bounce_back_kernel(Node *grid, const Structure *structure,
                                           int width, int height);

#endif