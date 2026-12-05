#include <stdio.h>
#include <sys/stat.h>
#include "lattice.h"
#include "node.h"

#define WIDTH 300
#define HEIGHT 80
#define RADIUS 8
#define U_MAX 0.05f
#define RE 20.0f
#define MAX_STEPS 60000
#define SAVE_EVERY 5000

static void add_cylinder(Lattice *lat, int cx, int cy, int radius)
{
    for (int y = 0; y < lat->height; y++)
        for (int x = 0; x < lat->width; x++)
        {
            const int dx = x - cx, dy = y - cy;
            if (dx * dx + dy * dy <= radius * radius)
                lat->grid[IDX(x, y, lat->width)].is_obstacle = true;
        }
}

int main(void)
{

    mkdir("out", 0755);

    const float u_mean = (2.0f / 3.0f) * U_MAX;  /* 0.0333 */
    const float nu = u_mean * (2 * RADIUS) / RE; /* 0.0267 */
    const float tau = 3.0f * nu + 0.5f;          /* 0.58 */
    printf("Re = %.1f, nu = %.4f, tau = %.4f\n", RE, nu, tau);

    Lattice *lattice = lattice_init(WIDTH, HEIGHT, &D2Q9, tau);

    add_cylinder(lattice, WIDTH / 4.0f, (HEIGHT - 1) / 2.0f, RADIUS);
    init_channel_field(lattice, lattice->structure, U_MAX);

    for (int step = 0; step <= MAX_STEPS; step++)
    {
        if (step % SAVE_EVERY == 0)
        {
            char filename[64];
            snprintf(filename, sizeof(filename), "./out/output_%06d.csv", step);
            lattice_save_csv(lattice, filename);
            printf("Salvato step %d -> %s\n", step, filename);
        }
        lattice_step(lattice, U_MAX, PROBLEM_CHANNEL);
    }

    lattice_destroy(lattice);
    return 0;
}