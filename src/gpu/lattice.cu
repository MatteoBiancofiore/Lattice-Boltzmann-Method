#include "cuda_utils.cuh"
#include "lattice.cuh"


void *lattice_init(Lattice *lattice, int width, int height, float tau) {
    
    lattice = (Lattice*)malloc(sizeof(Lattice));
    if (!lattice) {
        fprintf(stderr, "Host malloc failed for Lattice\n");
        exit(EXIT_FAILURE);
    }

    lattice->width = width;
    lattice->height = height;
    lattice->structure = &h_D2Q9;
    lattice->tau = tau;
    lattice->omega = 1.0f / tau;
    lattice->current_step = 0;

    if (tau <= 0.5f)
    {
        fprintf(stderr, "Error: tau must be > 0.5 (received: %f)\n", tau);
        exit(EXIT_FAILURE);
    }


    lat->grid = (Node *)calloc((size_t)width * height, sizeof(Node));
    if (lat->grid == NULL)
    {
        free(lat);
        perror("Malloc error for Grid");
        exit(EXIT_FAILURE);
    }

    // Inizializzazione di ciascun nodo direttamente
    for (int y = 0; y < height; y++)
    {
        for (int x = 0; x < width; x++)
        {
            int pos[2] = {x, y};
            int idx = IDX(x, y, width);

            // Estrazione del nodo idx-esimo dalla griglia
            Node *n = &lat->grid[idx];

            // Inizializza direttamente la memoria nella posizione idx
            node_init(n, pos, false);

            // Inizializza le distribuzioni f_i al valore di equilibrio
            init_eq(n, structure, PROBLEM_REST);
        }
    }

    return lat;
}

void lattice_destroy(Lattice *lat)
{
    if (lat == NULL)
        return;

    // Si libera l'intera griglia (blocco contiguo in memoria) così da deallocare tutti i nodi
    if (lat->grid != NULL)
    {
        free(lat->grid);
    }
    // Si libera la memoria associata alla struct Lattice
    free(lat);
}

// Realizza la parte di collisione
void lattice_collide(Lattice *lattice)
{
    for (int i = 0; i < lattice->width * lattice->height; i++)
    {
        Node *n = &lattice->grid[i];
        if (!n->is_obstacle)
        {
            node_update_macro(n, lattice->structure);
            equilibrium_collision(n, lattice->structure, lattice->omega);
        }
    }
}

// Realizza la parte di streaming
void lattice_stream(Lattice *lattice)
{
    for (int i = 0; i < lattice->width * lattice->height; i++)
    {
        Node *n = &lattice->grid[i];
        streaming(n, lattice, lattice->structure);
    }
}

// save parameters on CSV file
void lattice_save_csv(const Lattice *lattice, const char *filename)
{
    FILE *fp = fopen(filename, "w");

    if (fp == NULL)
    {
        printf("Error while opening %s", filename);
        exit(1);
    }

    // Intestazione

    fprintf(fp, "x,y,u_x,u_y,rho,is_obstacle\n");

    for (int j = 0; j < lattice->height; j++)
    {
        for (int i = 0; i < lattice->width; i++)
        {
            int idx = IDX(i, j, lattice->width);

            Node *n = &lattice->grid[idx];

            fprintf(fp, "%d,%d,%.6f,%.6f,%.6f,%d\n", i, j, n->macroscopic_velocity[0], n->macroscopic_velocity[1], n->rho, n->is_obstacle);
        }
    }
    fclose(fp);
}

// Realizza un intero step sul lattice
void lattice_step(Lattice *lattice, float u_ref, ProblemType problem_type)
{
    // 1. Collisione sui nodi
    lattice_collide(lattice);

    // 2. Propagazione
    lattice_stream(lattice);

    // 3. Applicazione condizioni al contorno dinamiche (es. profilo velocità inlet)
    apply_boundary_conditions(lattice, lattice->structure, u_ref, problem_type);

    // Incremento step
    lattice->current_step++;
}