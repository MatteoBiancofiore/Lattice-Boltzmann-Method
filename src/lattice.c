#include "lattice.h"

#include <stdio.h>
#include <stdlib.h>

// Initialize and allocate the lattice.
Lattice *lattice_initialize(int width,
                            int height,
                            const Structure *structure,
                            float tau)
{
    // Validate input parameters.
    if (width <= 0 || height <= 0)
    {
        fprintf(stderr, "Error: lattice dimensions must be positive.\n");
        return NULL;
    }

    if (structure == NULL)
    {
        fprintf(stderr, "Error: structure cannot be NULL.\n");
        return NULL;
    }

    if (tau <= 0.5f)
    {
        fprintf(stderr, "Error: tau must be > 0.5 (received: %f).\n", tau);
        return NULL;
    }

    // Allocate the lattice structure.
    Lattice *lattice = malloc(sizeof(Lattice));

    if (lattice == NULL)
    {
        perror("Error allocating lattice");
        return NULL;
    }

    lattice->width = width;
    lattice->height = height;
    lattice->structure = structure;
    lattice->tau = tau;
    lattice->omega = 1.0f / tau;
    lattice->current_step = 0;

    // Allocate a contiguous 1D array of nodes.
    lattice->grid = calloc((size_t)width * (size_t)height,
                           sizeof(Node));

    if (lattice->grid == NULL)
    {
        perror("Error allocating lattice grid");
        free(lattice);
        return NULL;
    }

    // Initialize every node.
    for (int y = 0; y < height; y++)
    {
        for (int x = 0; x < width; x++)
        {
            int position[D2Q9_DIM] = {x, y};
            int boundary[D2Q9_DIM] = {0, 0};

            // Identify horizontal boundaries.
            if (x == 0)
                boundary[0] = -1;
            else if (x == width - 1)
                boundary[0] = 1;

            // Identify vertical boundaries.
            if (y == 0)
                boundary[1] = -1;
            else if (y == height - 1)
                boundary[1] = 1;

            Node *node = &lattice->grid[IDX(x, y, width)];

            node_initialize(node, position, boundary, false);

            // Initialize distributions at equilibrium.
            node_compute_equilibrium(node, structure);

            for (int i = 0; i < D2Q9_Q; i++)
            {
                node->distribution[i] = node->new_distribution[i];
            }
        }
    }

    return lattice;
}

// Initialize the channel flow with a parabolic velocity profile.
void lattice_initialize_channel_flow(Lattice *lattice, float u_max)
{
    if (lattice == NULL)
        return;

    const float height = (float)lattice->height;

    for (int y = 0; y < lattice->height; y++)
    {
        for (int x = 0; x < lattice->width; x++)
        {
            Node *node = &lattice->grid[IDX(x, y, lattice->width)];

            node->rho = 1.0f;

            // Obstacles remain stationary.
            if (node->is_obstacle)
            {
                node->macroscopic_velocity[0] = 0.0f;
                node->macroscopic_velocity[1] = 0.0f;

                for (int i = 0; i < D2Q9_Q; i++)
                {
                    node->distribution[i] = 0.0f;
                    node->new_distribution[i] = 0.0f;
                }

                continue;
            }

            // Parabolic Poiseuille velocity profile.
            // Halfway walls are located at y = -0.5 and y = H - 0.5.
            const float yy = (float)y + 0.5f;

            node->macroscopic_velocity[0] =
                u_max * 4.0f * yy * (height - yy) /
                (height * height);

            node->macroscopic_velocity[1] = 0.0f;

            // Initialize equilibrium distributions.
            node_compute_equilibrium(node, lattice->structure);

            for (int i = 0; i < D2Q9_Q; i++)
            {
                node->distribution[i] = node->new_distribution[i];
            }
        }
    }
}

// Free the lattice memory.
void lattice_destroy(Lattice *lattice)
{
    if (lattice == NULL)
        return;

    free(lattice->grid);
    free(lattice);
}

// Perform the collision step on all fluid nodes.
void lattice_collide(Lattice *lattice)
{
    if (lattice == NULL)
        return;

    for (int y = 0; y < lattice->height; y++)
    {
        for (int x = 0; x < lattice->width; x++)
        {
            Node *node = &lattice->grid[IDX(x, y, lattice->width)];

            if (!node->is_obstacle)
            {
                node_compute_macroscopic(node, lattice->structure);
                node_collide(node, lattice->structure, lattice->omega);
            }
        }
    }
}

// Stream particle distribution functions across the lattice.
void lattice_stream(Lattice *lattice)
{
    if (lattice == NULL)
        return;

    const int width = lattice->width;
    const int height = lattice->height;
    const Structure *structure = lattice->structure;

    // Clear the destination distributions of fluid nodes.
    for (int y = 0; y < height; y++)
    {
        for (int x = 0; x < width; x++)
        {
            Node *node = &lattice->grid[IDX(x, y, width)];

            if (!node->is_obstacle)
            {
                for (int i = 0; i < D2Q9_Q; i++)
                {
                    node->distribution[i] = 0.0f;
                }
            }
        }
    }

    // Stream post-collision distributions.
    for (int y = 0; y < height; y++)
    {
        for (int x = 0; x < width; x++)
        {
            Node *node = &lattice->grid[IDX(x, y, width)];

            if (node->is_obstacle)
                continue;

            // The rest particle does not move.
            node->distribution[0] = node->new_distribution[0];

            // Stream the moving particle distributions.
            for (int i = 1; i < D2Q9_Q; i++)
            {
                const int new_x = x + structure->velocities[i][0];
                const int new_y = y + structure->velocities[i][1];

                // Bounce-back at the upper and lower walls.
                if (new_y < 0 || new_y >= height)
                {
                    const int opposite = structure->opposite[i];

                    node->distribution[opposite] =
                        node->new_distribution[i];
                }
                // Destination is inside the horizontal domain.
                else if (new_x >= 0 && new_x < width)
                {
                    Node *destination =
                        &lattice->grid[IDX(new_x, new_y, width)];

                    if (!destination->is_obstacle)
                    {
                        destination->distribution[i] =
                            node->new_distribution[i];
                    }
                    else
                    {
                        // Bounce-back at the obstacle.
                        const int opposite = structure->opposite[i];

                        node->distribution[opposite] =
                            node->new_distribution[i];
                    }
                }
                // Distributions leaving the left or right boundary
                // are reconstructed by lattice_apply_boundary_conditions().
            }
        }
    }
}

// Apply inlet and outlet boundary conditions.
void lattice_apply_boundary_conditions(Lattice *lattice,
                                       const float inlet_velocity_profile[],
                                       float outlet_density)
{
    if (lattice == NULL || inlet_velocity_profile == NULL)
        return;

    const int width = lattice->width;
    const int height = lattice->height;
    const Structure *structure = lattice->structure;

    // The outlet requires an adjacent interior node.
    if (width < 3 || outlet_density <= 0.0f)
        return;

    for (int y = 0; y < height; y++)
    {
        // INLET (x = 0): Zou-He velocity boundary.
        Node *inlet = &lattice->grid[IDX(0, y, width)];

        if (!inlet->is_obstacle)
        {
            const float ux = inlet_velocity_profile[y];

            // The transverse velocity is zero.
            inlet->macroscopic_velocity[0] = ux;
            inlet->macroscopic_velocity[1] = 0.0f;

            float *f = inlet->distribution;

            // Reconstruct density from the known populations.
            const float denominator = 1.0f - ux;

            if (denominator > 1.0e-6f)
            {
                const float rho =
                    (f[0] + f[2] + f[4] +
                     2.0f * (f[3] + f[6] + f[7])) /
                    denominator;

                // Reconstruct the unknown populations:
                // f[1], f[5], f[8].
                f[1] = f[3] + (2.0f / 3.0f) * rho * ux;

                f[5] = f[7] +
                       0.5f * (f[4] - f[2]) +
                       rho * ux / 6.0f;

                f[8] = f[6] -
                       0.5f * (f[4] - f[2]) +
                       rho * ux / 6.0f;

                inlet->rho = rho;
            }
        }

        // OUTLET (x = width - 1): constant-density boundary.
        Node *outlet = &lattice->grid[IDX(width - 1, y, width)];

        const Node *previous =
            &lattice->grid[IDX(width - 2, y, width)];

        if (outlet->is_obstacle)
            continue;

        float rho_previous = 0.0f;
        float ux_previous = 0.0f;
        float uy_previous = 0.0f;

        int use_nonequilibrium = !previous->is_obstacle;

        if (use_nonequilibrium)
        {
            // Compute macroscopic quantities from the
            // previous node's post-streaming distributions.
            for (int i = 0; i < D2Q9_Q; i++)
            {
                const float f = previous->distribution[i];

                rho_previous += f;

                ux_previous +=
                    f * structure->velocities[i][0];

                uy_previous +=
                    f * structure->velocities[i][1];
            }

            if (rho_previous > 0.0f)
            {
                ux_previous /= rho_previous;
                uy_previous /= rho_previous;
            }
            else
            {
                use_nonequilibrium = 0;
                ux_previous = 0.0f;
                uy_previous = 0.0f;
            }
        }

        const float velocity[D2Q9_DIM] = {
            ux_previous,
            uy_previous
        };

        // Reconstruct the outlet distributions:
        // f_out = feq(rho_out, u) + f_neq(previous).
        for (int i = 0; i < D2Q9_Q; i++)
        {
            float f_neq = 0.0f;

            if (use_nonequilibrium)
            {
                const float cu_previous =
                    structure->velocities[i][0] * ux_previous +
                    structure->velocities[i][1] * uy_previous;

                const float u2_previous =
                    ux_previous * ux_previous +
                    uy_previous * uy_previous;

                const float f_eq_previous =
                    structure->weights[i] * rho_previous *
                    (1.0f + 3.0f * cu_previous
                     + 4.5f * cu_previous * cu_previous
                     - 1.5f * u2_previous);

                f_neq = previous->distribution[i] - f_eq_previous;
            }

            const float cu =
                structure->velocities[i][0] * velocity[0] +
                structure->velocities[i][1] * velocity[1];

            const float u2 =
                velocity[0] * velocity[0] +
                velocity[1] * velocity[1];

            const float f_eq_outlet =
                structure->weights[i] * outlet_density *
                (1.0f + 3.0f * cu
                 + 4.5f * cu * cu
                 - 1.5f * u2);

            outlet->distribution[i] = f_eq_outlet + f_neq;
            outlet->new_distribution[i] = outlet->distribution[i];
        }

        outlet->rho = outlet_density;
        outlet->macroscopic_velocity[0] = ux_previous;
        outlet->macroscopic_velocity[1] = uy_previous;
    }
}

// Save lattice data to a CSV file.
int lattice_save_csv(const Lattice *lattice, const char *filename)
{
    if (lattice == NULL || filename == NULL)
    {
        fprintf(stderr, "Error: invalid lattice or filename.\n");
        return -1;
    }

    FILE *file = fopen(filename, "w");

    if (file == NULL)
    {
        perror("Error opening CSV file");
        return -1;
    }

    // Write CSV header.
    fprintf(file, "x,y,u_x,u_y,rho,is_obstacle\n");

    // Write data for every lattice node.
    for (int y = 0; y < lattice->height; y++)
    {
        for (int x = 0; x < lattice->width; x++)
        {
            const Node *node =
                &lattice->grid[IDX(x, y, lattice->width)];

            fprintf(file, "%d,%d,%.9g,%.9g,%.9g,%d\n",
                    x,
                    y,
                    node->macroscopic_velocity[0],
                    node->macroscopic_velocity[1],
                    node->rho,
                    node->is_obstacle ? 1 : 0);
        }
    }

    if (fclose(file) != 0)
    {
        perror("Error closing CSV file");
        return -1;
    }

    return 0;
}