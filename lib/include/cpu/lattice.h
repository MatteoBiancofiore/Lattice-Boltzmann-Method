#ifndef LATTICE_H
#define LATTICE_H

#include "node.h"
#include "structure.h"

#define IDX(x, y, width) ((y) * (width) + (x))

typedef struct Lattice
{
    // Grid dimensions.
    int width, height;    

    // 1D grid of nodes [height][width].
    Node *grid;

    // D2Q9 lattice structure.
    const Structure *structure;

    // Physical and numerical parameters.
    float tau, omega;

    // Current simulation timestep.
    int current_step;
} Lattice;

// Initialize and allocate the lattice.
Lattice *lattice_initialize(int width, int height, const Structure *structure, float tau);

// Initialize the channel flow with a parabolic velocity profile.
void lattice_initialize_channel_flow(Lattice *lattice, float u_max);

// Free the lattice memory.
void lattice_destroy(Lattice *lattice);

// Perform the collision step on all fluid nodes.
void lattice_collide(Lattice *lattice);

// Stream particle distribution functions across the lattice.
void lattice_stream(Lattice *lattice);

// Apply boundary conditions:
// - Zou-He velocity boundary at the inlet.
// - Zou-He constant-density boundary at the outlet.
// - Halfway bounce-back at walls and obstacle.
void lattice_apply_boundary_conditions(Lattice *lattice, const float inlet_velocity_profile[], float outlet_density);

// Save parameters on CSV file.
int lattice_save_csv(const Lattice *lattice, const char *filename);

#endif