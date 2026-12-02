#ifndef LATTICE_H
#define LATTICE_H

#include "node.h"
#include "structure.h"

#define IDX(x, y, width) ((y) * (width) + (x))

typedef struct Lattice
{
    int width;                  /* Dimensione orizzontale della griglia (Nx) */
    int height;                 /* Dimensione verticale della griglia (Ny) */
    Node *grid;                 /* Array contiguo di Node* [height x width] */
    const Structure *structure; /* Puntatore alla struttura (es. &D2Q9) */

    /* Parametri fisici*/
    float tau;        /* Tempo di rilassamento collisionale */
    float omega;      /* Frequenza di rilassamento: 1.0f / tau */
    int current_step; /* Iterazione temporale corrente */
} Lattice;

Lattice *lattice_init(int width, int height, const Structure *structure, float tau);
void lattice_destroy(Lattice *lattice);
void lattice_collide(Lattice *lattice); // wrapper per equilibrium_collision
void lattice_stream(Lattice *lattice);  // wrapper per streaming
void lattice_save_csv(const Lattice *lattice, const char *filename);
void lattice_step(Lattice *lattice, float u_ref, ProblemType problem_type);

#endif