#ifndef NODE_H
#define NODE_H

#include "structure.h"
#include <stdbool.h>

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

  // Boundary information.
  int boundary[D2Q9_DIM];
  
  // Obstacle identification.
  bool is_obstacle;
} Node;

// Initialize a node.
void node_initialize(Node *node, const int position[D2Q9_DIM], const int boundary[D2Q9_DIM], bool is_obstacle);

// Compute macroscopic density and velocity.
void node_compute_macroscopic(Node *node, const Structure *structure);

// Compute equilibrium distribution functions.
void node_compute_equilibrium(Node *node, const Structure *structure);

// Perform the BGK collision step.
void node_collide(Node *node, const Structure *structure, float omega);

// Compute the scalar product of two 2D vectors.
float vector_dot_product(const float a[D2Q9_DIM], const float b[D2Q9_DIM]);

#endif // !NODE_H
