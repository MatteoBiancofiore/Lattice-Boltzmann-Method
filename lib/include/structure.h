#ifndef STRUCTURE_H
#define STRUCTURE_H

#define D2Q9_DIM 2
#define D2Q9_Q 9

/*
D2Q9 lattice
* 6 2 5
* 3 0 1
* 7 4 8
*/

typedef struct
{
    // Lattice weights.
    float weights[D2Q9_Q];

    // Discrete velocities vectors [Q][DIM].
    int velocities[D2Q9_Q][D2Q9_DIM];
    
    // Opposite directions for each velocity.
    int opposite[D2Q9_Q];
} Structure;

extern const Structure D2Q9;

#endif
