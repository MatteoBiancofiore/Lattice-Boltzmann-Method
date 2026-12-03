#include "node.h"

// Compute the scalar product of two 2D vectors.
float vector_dot_product(const float a[D2Q9_DIM],
                         const float b[D2Q9_DIM])
{
    float result = 0.0f;

  for (int d = 0; d < D2Q9_DIM; d++)
    {
        result += a[d] * b[d];
    }

    return result;
}

// Compute the equilibrium distribution function for direction i.
static float equilibrium_distribution(const Structure *structure,
                                      int i,
                                      float rho,
                                      const float velocity[D2Q9_DIM])
{
    const float cs2 = 1.0f / 3.0f;
    const float cs4 = cs2 * cs2;

    float velocity_squared = vector_dot_product(velocity, velocity);

    float velocity_dot_direction =
        structure->velocities[i][0] * velocity[0] +
        structure->velocities[i][1] * velocity[1];

    return structure->weights[i] * rho *
           (1.0f
            + velocity_dot_direction / cs2
            + (velocity_dot_direction * velocity_dot_direction) /
                  (2.0f * cs4)
            - velocity_squared / (2.0f * cs2));
}

// Initialize a node.
void node_initialize(Node *node,
                     const int position[D2Q9_DIM],
                     const int boundary[D2Q9_DIM],
                     bool is_obstacle)
{
    for (int d = 0; d < D2Q9_DIM; d++)
    {
        node->position[d] = position[d];
        node->boundary[d] = boundary[d];
        node->macroscopic_velocity[d] = 0.0f;
    }

    node->rho = 1.0f;
    node->is_obstacle = is_obstacle;

    for (int i = 0; i < D2Q9_Q; i++)
    {
        node->distribution[i] = 0.0f;
        node->new_distribution[i] = 0.0f;
    }
}

// Compute macroscopic density and velocity.
void node_compute_macroscopic(Node *node,
                              const Structure *structure)
{
    float momentum[D2Q9_DIM] = {0.0f, 0.0f};

    node->rho = 0.0f;

    for (int i = 0; i < D2Q9_Q; i++)
    {
        float population = node->distribution[i];

        node->rho += population;

        for (int d = 0; d < D2Q9_DIM; d++)
        {
            momentum[d] += population * structure->velocities[i][d];
        }
    }

    if (node->rho > 0.0f)
    {
        for (int d = 0; d < D2Q9_DIM; d++)
        {
            node->macroscopic_velocity[d] = momentum[d] / node->rho;
        }
    }
    else
    {
        for (int d = 0; d < D2Q9_DIM; d++)
        {
            node->macroscopic_velocity[d] = 0.0f;
        }
    }
}

// Compute equilibrium distribution functions.
void node_compute_equilibrium(Node *node,
                              const Structure *structure)
{
    for (int i = 0; i < D2Q9_Q; i++)
    {
        node->new_distribution[i] =
            equilibrium_distribution(structure,
                                     i,
                                     node->rho,
                                     node->macroscopic_velocity);
    }
}

// Perform the BGK collision step.
void node_collide(Node *node,
                  const Structure *structure,
                  float omega)
{
    node_compute_equilibrium(node, structure);

    for (int i = 0; i < D2Q9_Q; i++)
    {
        node->new_distribution[i] =
            node->distribution[i] +
            omega * (node->new_distribution[i] -
                     node->distribution[i]);
    }
}
