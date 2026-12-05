#include "structure.h"

const Structure D2Q9 = {
    // Lattice weights.
    .weights = {
        4.0f / 9.0f,

        1.0f / 9.0f,
        1.0f / 9.0f,
        1.0f / 9.0f,
        1.0f / 9.0f,

        1.0f / 36.0f,
        1.0f / 36.0f,
        1.0f / 36.0f,
        1.0f / 36.0f
    },

    // Discrete velocity vectors [Q][DIM].
    // Coordinates: x increases to the right, y increases downward.
    .velocities = {
        { 0,  0},  // 0: Rest
        { 1,  0},  // 1: East
        { 0, -1},  // 2: North
        {-1,  0},  // 3: West
        { 0,  1},  // 4: South
        { 1, -1},  // 5: North-East
        {-1, -1},  // 6: North-West
        {-1,  1},  // 7: South-West
        { 1,  1}   // 8: South-East
    },

    // Opposite direction indices.
    .opposite = {
        0,  // 0 -> 0
        3,  // 1 -> 3
        4,  // 2 -> 4
        1,  // 3 -> 1
        2,  // 4 -> 2
        7,  // 5 -> 7
        8,  // 6 -> 8
        5,  // 7 -> 5
        6   // 8 -> 6
    }
};