#include <stdio.h>
#include <stdbool.h>
#include <sys/stat.h>
#include <errno.h>

#include "lattice.h"

#define WIDTH       300
#define HEIGHT      80
#define RADIUS      8
#define U_MAX       0.05f
#define RE          20.0f
#define MAX_STEPS   100000
#define SAVE_EVERY  100

// Add a circular obstacle to the lattice.
static void add_cylinder(Lattice *lattice,
                         int cx,
                         int cy,
                         int radius)
{
    for (int y = 0; y < lattice->height; y++)
    {
        for (int x = 0; x < lattice->width; x++)
        {
            const int dx = x - cx;
            const int dy = y - cy;

            if (dx * dx + dy * dy <= radius * radius)
            {
                lattice->grid[IDX(x, y, lattice->width)].is_obstacle = true;
            }
        }
    }
}

int main(void)
{
    // Create output directory.
    if (mkdir("results", 0755) != 0 && errno != EEXIST)
    {
        perror("Error creating results directory");
        return 1;
    }

    if (mkdir("results/output", 0755) != 0 && errno != EEXIST)
    {
        perror("Error creating output directory");
        return 1;
    }

    // Compute fluid parameters.
    const float u_mean = (2.0f / 3.0f) * U_MAX;
    const float nu = u_mean * (2.0f * RADIUS) / RE;
    const float tau = 3.0f * nu + 0.5f;

    printf("Re = %.1f, nu = %.4f, tau = %.4f\n",
           RE, nu, tau);

    // Initialize lattice.
    Lattice *lattice = lattice_initialize(WIDTH, HEIGHT, &D2Q9, tau);

    if (lattice == NULL)
    {
        fprintf(stderr, "Error: lattice initialization failed.\n");
        return 1;
    }

    // Add cylinder before initializing the flow field.
    add_cylinder(lattice,
                 WIDTH / 4,
                 (HEIGHT - 1) / 2,
                 RADIUS);

    // Initialize the parabolic channel flow.
    lattice_initialize_channel_flow(lattice, U_MAX);

    // Build the inlet velocity profile.
    float inlet_velocity_profile[HEIGHT];

    for (int y = 0; y < HEIGHT; y++)
    {
        const float yy = (float)y + 0.5f;

        inlet_velocity_profile[y] =
            U_MAX * 4.0f * yy * (HEIGHT - yy) /
            ((float)HEIGHT * HEIGHT);
    }

    // Main simulation loop.
    for (int step = 0; step <= MAX_STEPS; step++)
    {
        lattice->current_step = step;

        // Save simulation snapshot.
        if (step % SAVE_EVERY == 0)
        {
            char filename[64];

            snprintf(filename, sizeof(filename),
        "results/output/output_%06d.csv", step);

            if (lattice_save_csv(lattice, filename) != 0)
            {
                fprintf(stderr, "Error saving step %d.\n", step);
                lattice_destroy(lattice);
                return 1;
            }

            printf("Saved step %d -> %s\n", step, filename);
        }

        if (step == MAX_STEPS)
            break;

        // LBM time step.
        lattice_collide(lattice);
        lattice_stream(lattice);

        lattice_apply_boundary_conditions(
            lattice,
            inlet_velocity_profile,
            1.0f
        );
    }

    lattice_destroy(lattice);

    return 0;
}
