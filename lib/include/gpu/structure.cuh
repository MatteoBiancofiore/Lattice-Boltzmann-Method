#ifndef STRUCTURE_CUH
#define STRUCTURE_CUH

#include <cuda_runtime.h>

#define D2Q9_DIM 2
#define D2Q9_Q 9

/*
D2Q9 lattice
* 6 2 5
* 3 0 1
* 7 4 8
*/

typedef struct
{
    // Lattice weights.
    float weights[D2Q9_Q];

    // Discrete velocities vectors [Q][DIM] (9x2).
    int velocities[D2Q9_Q][D2Q9_DIM];
    
    // Opposite directions for each velocity.
    int opposite[D2Q9_Q];
} Structure;

// Host-side definition (init in CPU), useful for saving results
extern const Structure h_D2Q9;

// Copy a Structure to device global memory. Returns the device pointer.
// NAIVE: the structure lives in global memory and is passed to kernels as a pointer. 
Structure *structure_to_device(void);

// Free a Structure previously allocated with structure_to_device.
void structure_free_device(Structure *device_structure);

#endif




/**
A later optimization is to move the Structure to __constant__ memory.

// Visible to all .cu which includes structure.cuh
extern __constant__ Structure D2Q9;

void init_structure(void);

*/