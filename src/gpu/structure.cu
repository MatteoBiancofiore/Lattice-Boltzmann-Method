#include "cuda_utils.cuh"
#include "structure.cuh"

const Structure h_D2Q9 = {
// Lattice weights.
    .weights = {
        4.0f / 9.0f,

        1.0f / 9.0f,
        1.0f / 9.0f,
        1.0f / 9.0f,
        1.0f / 9.0f,

        1.0f / 36.0f,
        1.0f / 36.0f,
        1.0f / 36.0f,
        1.0f / 36.0f
    },

    // Discrete velocity vectors [Q][DIM].
    // Coordinates: x increases to the right, y increases downward.
    .velocities = {
        { 0,  0},  // 0: Rest
        { 1,  0},  // 1: East
        { 0, -1},  // 2: North
        {-1,  0},  // 3: West
        { 0,  1},  // 4: South
        { 1, -1},  // 5: North-East
        {-1, -1},  // 6: North-West
        {-1,  1},  // 7: South-West
        { 1,  1}   // 8: South-East
    },

    // Opposite direction indices.
    .opposite = {
        0,  // 0 -> 0
        3,  // 1 -> 3
        4,  // 2 -> 4
        1,  // 3 -> 1
        2,  // 4 -> 2
        7,  // 5 -> 7
        8,  // 6 -> 8
        5,  // 7 -> 5
        6   // 8 -> 6
    }
};

// Naive allocation on device ram
Structure *structure_to_device(void){

    Structure *device_structure;

    CHECK(cudaMalloc(&device_structure, sizeof(Structure)));

    // CHECK(cudaMemset(device_structure, sizeof(Structure), 0));

    CHECK(cudaMemcpy(device_structure, &h_D2Q9, sizeof(Structure), cudaMemcpyHostToDevice));

    return device_structure;

}

void structure_free_device(Structure *device_structure){
    CHECK(cudaFree(device_structure));
    return;
}


/**

// For a more efficient solution, use constant memory (allocation with cudaMemcpyToSymbol)

// Init on __constant__ memory, read-only and visible from all __device__ and __global__ kernels
void init_structure(void){
    cudaMemcpyToSymbol(D2Q9, &h_D2Q9, sizeof(Structure));
}

*/