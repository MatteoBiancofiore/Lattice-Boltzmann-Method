#ifndef NODE_CUH
#define NODE_CUH

#include "structure.cuh"

#include <cuda_runtime.h>
#include <stdbool.h>

// Data layout (Array of Structures) 
typedef struct
{
  // Node position.
  int position[D2Q9_DIM];

  // Macroscopic density.
  float rho;

  // Particle distribution function.
  float distribution[D2Q9_Q];
  float new_distribution[D2Q9_Q];

  // Macroscopic velocity of the cell.
  float macroscopic_velocity[D2Q9_DIM];

  // Obstacle identification.
  bool is_obstacle;
} Node;

// Initialize a node (host only). This operation is perfomed on the cpu to initialize each node 
// of the lattice, then lattice_device_copy handles the copy in the device mem.
__host__ void node_initialize(Node *node, const int position[D2Q9_DIM], bool is_obstacle);

// Compute macroscopic density and velocity.
__device__ void node_compute_macroscopic(Node *node, const Structure *structure);

// Compute equilibrium distribution functions.
// NOTE: in the CPU version this writes into node->distribution (init) or is used
// inside collide; keep the same semantics here.
__device__ void node_compute_equilibrium(Node *node, const Structure *structure);

// Perform the BGK collision step.
__device__ void node_collide(Node *node, const Structure *structure, float omega);

// Compute the scalar product of two 2D vectors.
__device__ float vector_dot_product(const float a[D2Q9_DIM], const float b[D2Q9_DIM]);

#endif
