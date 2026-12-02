#ifndef NODE_H
#define NODE_H

#include "structure.h"
#include <stdbool.h>

typedef struct Lattice Lattice;

typedef enum
{
  PROBLEM_REST = 0,       // Dominio a riposo / generico
  PROBLEM_LID_CAVITY = 1, // Lid-driven cavity (parete mobile)
  PROBLEM_CHANNEL = 2     // Channel flow (profilo parabolico + ostacoli)
} ProblemType;

typedef struct
{
  // macroscopic density.
  float rho;

  // particle distribution function.
  float distribution[D2Q9_Q];
  float new_distribution[D2Q9_Q];

  // macroscopic velocity of the cell.
  float macroscopic_velocity[D2Q9_DIM];
  int boundary[D2Q9_DIM];
  int position[D2Q9_DIM];

  bool is_obstacle;
} Node;

void node_init(Node *node, const int position[D2Q9_DIM],
               const int boundary[D2Q9_DIM], bool is_obstacle);
void node_update_macro(Node *node, const Structure *structure);
void equilibrium_collision(Node *node, const Structure *structure, float omega);
void init_eq(Node *node, const Structure *structure, ProblemType problem_type);
void streaming(Node *node, Lattice *lattice, const Structure *structure);
void set_boundary_velocity(Node *node, const Lattice *lattice,
                           float u_ref, ProblemType problem_type);
void apply_boundary_conditions(Lattice *lattice, const Structure *structure,
                               float u_ref, ProblemType problem_type);
void init_channel_field(Lattice *lattice, const Structure *structure, float u_max);

float scalar_product_2(const float a[], const float b[]);

// float scalar_product_3(const float a[], const float b[], const float c[]);

#endif // !NODE_H
