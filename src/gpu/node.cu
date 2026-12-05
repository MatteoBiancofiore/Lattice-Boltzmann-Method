/*

Overall, the LBE concept is straightforward.
It consists of two parts: collision and streaming.

(equilibrium_collision func)
The collision is simply an algebraic local operation.
First, one calculates the density rho and the macroscopic velocity u to find the
equilibrium distributions f_eq[i] and the post-collision distribution
f[i]* (new distribution).

(streaming func)
After collision, we stream the resulting distribution f[i]* to neighbouring nodes.

When these two operations are complete, one time step has elapsed, and the operations are repeated.

*/

#include "node.h"
#include "lattice.h"

// Utils
float scalar_product_2(const float a[], const float b[])
{
  return a[0] * b[0] + a[1] * b[1];
}

/*
float scalar_product_3(const float a[], const float b[], const float c[])
{
  return a[0] * b[0] * c[0] + a[1] * b[1] * c[1];
}
*/

/* Calcolo Equilibrio D2Q9 per una singola direzione */
// static, visibile solo in questo file, inline dice al compilatore di sostituire direttamente il codice
// senza invocare la funz
static inline float feq_i(const Structure *s, int i, float rho, float ux, float uy)
{
  const float cu = s->velocities_by_dir[i][0] * ux + s->velocities_by_dir[i][1] * uy;
  const float u2 = ux * ux + uy * uy;
  return s->weights[i] * rho * (1.0f + 3.0f * cu + 4.5f * cu * cu - 1.5f * u2);
}

/* Inizializzazione nodo con posizione, boundary (se è un nodo boundary o meno)
 * e obstacle (ad esempio un cilindro, inizialmente false) */
void node_init(Node *node, const int position[2], bool is_obstacle)
{
  node->rho = 1.0f;
  node->is_obstacle = is_obstacle;

  for (int i = 0; i < D2Q9_Q; i++)
  {
    node->distribution[i] = 0.0f;
    node->new_distribution[i] = 0.0f;
  }

  for (int i = 0; i < D2Q9_DIM; i++)
  {
    node->macroscopic_velocity[i] = 0.0f;
    node->position[i] = position[i];
  }
}

// Inizializza la distribuzione f al valore di equilibrio
// Equilibrio: f_i^eq = omega_i * rho * [1 + 3(c_i · u) + (9/2)(c_i · u)^2 - (3/2)|u|^2]
void init_eq(Node *node, const Structure *structure, ProblemType problem_type)
{
  if (node->is_obstacle && problem_type == PROBLEM_CHANNEL)
  {
    node->macroscopic_velocity[0] = 0.0f;
    node->macroscopic_velocity[1] = 0.0f;
    return;
  }

  const float velocity_squared =
      scalar_product_2(node->macroscopic_velocity, node->macroscopic_velocity);

  for (int i = 0; i < structure->velocity_number; i++)
  {
    const float three_times_velocity_projection =
        3.0f * scalar_product_2(structure->velocities_by_dir[i],
                                node->macroscopic_velocity);

    node->distribution[i] = structure->weights[i] * node->rho *
                            (1.0f + three_times_velocity_projection +
                             0.5f * three_times_velocity_projection *
                                 three_times_velocity_projection -
                             (1.5f * velocity_squared));

    node->new_distribution[i] = node->distribution[i];
  }
}

// Updates density and macroscopic velocity values which are calculated from the distribution function
void node_update_macro(Node *node, const Structure *structure)
{
  if (node->is_obstacle)
    return;

  float rho = 0.0f;

  /* rho = sum_i f_i */
  for (int i = 0; i < structure->velocity_number; i++)
  {
    rho += node->distribution[i];
  }

  node->rho = rho;

  /* u = (1/rho) * sum_i f_i * c_i */
  for (int d = 0; d < structure->dimensions; d++)
  {
    float velocity = 0.0f;

    for (int i = 0; i < structure->velocity_number; i++)
    {
      velocity += node->distribution[i] * structure->velocities_by_dim[d][i];
    }

    node->macroscopic_velocity[d] = velocity / rho;
  }
}

// Node collision with BGK: f_i_new = f_i + omega * (f_i^eq - f_i)
// This function uses the equilibrium fuction (f_i^eq) (needed for the collision step) and
// mimics collision (calculating the new distribution fuction)
void equilibrium_collision(Node *node, const Structure *structure, float omega)
{
  if (node->is_obstacle)
    return;

  const float ux = node->macroscopic_velocity[0];
  const float uy = node->macroscopic_velocity[1];

  for (int i = 0; i < structure->velocity_number; i++)
  {
    const float f_eq = feq_i(structure, i, node->rho, ux, uy);
    node->new_distribution[i] =
        node->distribution[i] + omega * (f_eq - node->distribution[i]);
  }
}

// Stream the post-collision distribution to adjacent nodes
void streaming(Node *node, Lattice *lattice, const Structure *structure)
{
  if (node->is_obstacle)
    return;

  // The rest particle does not move
  node->distribution[0] = node->new_distribution[0];

  for (int i = 1; i < structure->velocity_number; i++)
  {
    // Calculate the position of the destination node
    int new_x = node->position[0] + structure->velocities_by_dir[i][0];
    int new_y = node->position[1] + structure->velocities_by_dir[i][1];

    // Check that the destination is either inside or outside the lattice

    // 1. Se esce dai bordi superiore o inferiore (pareti solide del canale) -> Bounce-Back
    if (new_y < 0 || new_y >= lattice->height)
    {
      int opp = structure->opposite[i];
      node->distribution[opp] = node->new_distribution[i];
    }
    // 2. Se è dentro la griglia in X e Y
    else if (new_x >= 0 && new_x < lattice->width)
    {
      Node *destination = &lattice->grid[IDX(new_x, new_y, lattice->width)];

      if (!destination->is_obstacle)
      {
        destination->distribution[i] = node->new_distribution[i];
      }
      else
      {
        // Colpisce un nodo ostacolo -> Bounce-Back
        int opp = structure->opposite[i];
        node->distribution[opp] = node->new_distribution[i];
      }
    }
  }
}

/* Imposta la velocità macroscopica su un nodo di bordo. Viene utilizzata dentro apply_boundary_conditions
 * per settare la velocità di inlet al valore di riferimento (parametro dal main)
 * u_ref: nel lid cavity è la velocità del coperchio, nel channel è u_max. */
void set_boundary_velocity(Node *node, const Lattice *lattice, const float u_ref, ProblemType problem_type)
{
  if (node->is_obstacle)
    return;

  switch (problem_type)
  {
  case PROBLEM_LID_CAVITY:
    // DA RIVEDERE: serve un bounce-back con parete mobile, non basta impostare u.
    if (node->position[0] == 0 || node->position[1] == 0 ||
        node->position[0] == lattice->width - 1 || node->position[1] == lattice->height - 1)
    {
      node->macroscopic_velocity[0] = 0.0f;
      node->macroscopic_velocity[1] = 0.0f;
    }
    if (node->position[1] == 0)
      node->macroscopic_velocity[0] = u_ref;
    break;

  case PROBLEM_CHANNEL:
    // Solo l'inlet: profilo parabolico coerente con pareti half-way a y=-0.5 e y=H-0.5.
    // L'outlet è gestito in apply_boundary_conditions.
    if (node->position[0] == 0)
    {
      const float H = (float)lattice->height;
      const float yy = (float)node->position[1] + 0.5f;
      const float profile = 4.0f * yy * (H - yy) / (H * H); // max = 1 al centro

      node->macroscopic_velocity[0] = u_ref * profile;
      node->macroscopic_velocity[1] = 0.0f;
    }
    break;

  default:
    break;
  }
}

/* Applica le condizioni al contorno di inlet (x = 0) e outlet (x = W-1)
 * per il channel flow. Va chiamata dopo lo streaming di ogni passo.
 *
 * Le pareti superiore e inferiore non sono gestite qui: sono trattate dal
 * bounce-back half-way dentro streaming().
 *
 * INLET: velocità imposta con Zou-He
 *   Dopo lo streaming, le popolazioni con c_x = +1 (1, 5, 8) sul nodo x = 0
 *   non vengono scritte da nessuno, perché dovrebbero arrivare da fuori
 *   dominio. Sono le tre incognite. Si determinano imponendo:
 *     - u_x = profilo parabolico (da set_boundary_velocity), u_y = 0
 *     - bounce-back della parte di non-equilibrio nella direzione normale
 *   La densità non è imposta ma ricavata dalle popolazioni note:
 *     rho = (f0 + f2 + f4 + 2*(f3 + f6 + f7)) / (1 - u_x)
 *   Così la velocità in ingresso è esatta e rho è libera di adattarsi al
 *   gradiente di pressione richiesto dal flusso di Poiseuille.
 *   (Convenzione: y verso il basso, quindi 2 = (0,-1) e 4 = (0,+1).)
 *
 * OUTLET: pressione imposta (rho = 1)
 *   Si prende il nodo interno adiacente (x = W-2), si ricavano rho e u dalle
 *   sue popolazioni, e si costruisce f_outlet = f_eq(rho = 1, u) + f_neq,
 *   dove f_neq = f - f_eq è la parte di non-equilibrio copiata dal vicino.
 *   Fissa la pressione di riferimento e lascia uscire il flusso senza
 *   riflessioni forti. Se il vicino è un ostacolo, f_neq = 0.
 *
 * Il ciclo copre tutte le righe, angoli inclusi, perché con il bounce-back
 * half-way anche le righe 0 e H-1 sono nodi fluidi.
 *
 * Parametri:
 *   lattice       griglia di nodi
 *   structure     struttura D2Q9
 *   u_ref         velocità massima al centro dell'inlet (u_max)
 *   problem_type  tipo di problema (per set_boundary_velocity)

///////////////////////////////
///// SPIEGAZIONE ZOU-HE  /////
///////////////////////////////

 Zou-He serve a imporre la velocità in ingresso in modo esatto (il profilo parabolico, ovvero come cambia la velocità lungo una direzione, lo decide set_boundary_velocity (parabolico perchè ha la forma di una parabola); Zou-He fa sì che le popolazioni sul nodo siano coerenti con quel valore).

Zou-He risolve un problema preciso, dopo lo streaming, sul nodo x = 0 le popolazioni con c_x = +1 (la 1, la 5 e la 8) non vengono scritte da nessuno, perché dovrebbero arrivare da un nodo che non esiste (x = -1). Sono tre incognite. Le altre sei (0, 2, 3, 4, 6, 7) sono note.
Si potrebbero riempire (come facevamo prima) con f_eq(rho = 1, u). Funziona, ma è una approssimazione molto blanda

Zou-He : tre incognite in tre equazioni:

Densità: rho = Σ f_i
Quantità di moto in x: rho · u_x = Σ f_i c_x
Quantità di moto in y: rho · u_y = Σ f_i c_y, con u_y = 0

Imponendo u_x (dal profilo, tramite set_boundary_velocity) e u_y = 0, la prima e la seconda ti danno rho in funzione delle f note e di u_x: è la formula rho = (f0 + f2 + f4 + 2(f3 + f6 + f7)) / (1 - ux). La terza, insieme al bounce-back della parte di non-equilibrio nella direzione normale (f1 - f1eq = f3 - f3eq), dà le formule di f[1], f[5], f[8].

Risultato: dopo Zou-He, Σ f_i c_x / Σ f_i sul nodo inlet vale esattamente il u_x che hai imposto.

Punto chiave: rho libera

Zou-He non impone la densità, la ricava. È importante per Poiseuille, perché serve un gradiente di pressione (cioè di rho) tra ingresso e uscita. Con velocità imposta all'inlet e rho = 1 all'outlet, il sistema si adatta da solo: rho all'ingresso sale al valore che serve a spingere quella portata.

                                                Chi decide cosa
Forma del profilo (parabola)	               set_boundary_velocity
Rispetto esatto di quella velocità	                Zou-He
Pressione in ingresso	                       si adatta liberamente
Pressione in uscita	                     fissata (rho = 1) dall'outlet

 */
void apply_boundary_conditions(Lattice *lattice, const Structure *structure, float u_ref, ProblemType problem_type)
{
  const int width = lattice->width;
  const int height = lattice->height;

  // Tutte le righe, angoli inclusi: con bounce-back half-way sono nodi fluidi.
  for (int y = 0; y < height; y++)
  {
    // --- INLET (x = 0): velocità parabolica imposta con Zou-He, rho libera ---
    Node *inlet = &lattice->grid[IDX(0, y, width)];
    if (!inlet->is_obstacle)
    {
      set_boundary_velocity(inlet, lattice, u_ref, problem_type);
      const float ux = inlet->macroscopic_velocity[0];
      float *f = inlet->distribution;

      /* Zou-He, inlet a sinistra, y verso il basso (2 = (0,-1), 4 = (0,+1)).
       * Incognite: 1, 5, 8 (quelle con c_x = +1). Assume u_y = 0. */
      const float rho = (f[0] + f[2] + f[4] + 2.0f * (f[3] + f[6] + f[7])) / (1.0f - ux);

      f[1] = f[3] + (2.0f / 3.0f) * rho * ux;
      f[5] = f[7] + 0.5f * (f[4] - f[2]) + rho * ux / 6.0f;
      f[8] = f[6] - 0.5f * (f[4] - f[2]) + rho * ux / 6.0f;

      inlet->rho = rho;
    }

    // --- OUTLET (x = width-1): rho = 1 imposta, parte di non-equilibrio copiata ---
    Node *outlet = &lattice->grid[IDX(width - 1, y, width)];
    const Node *prev = &lattice->grid[IDX(width - 2, y, width)];

    if (outlet->is_obstacle)
      continue;

    float rho_p = 1.0f, ux_p = 0.0f, uy_p = 0.0f;

    if (!prev->is_obstacle)
    {
      // Macro ricalcolati dalla f post-streaming (quelle salvate sono "vecchie")
      rho_p = 0.0f;
      ux_p = 0.0f;
      uy_p = 0.0f;
      for (int i = 0; i < structure->velocity_number; i++)
      {
        const float f = prev->distribution[i];
        rho_p += f;
        ux_p += f * structure->velocities_by_dir[i][0];
        uy_p += f * structure->velocities_by_dir[i][1];
      }
      ux_p /= rho_p;
      uy_p /= rho_p;
    }

    for (int i = 0; i < structure->velocity_number; i++)
    {
      const float f_neq = prev->is_obstacle
                              ? 0.0f
                              : prev->distribution[i] - feq_i(structure, i, rho_p, ux_p, uy_p);

      outlet->distribution[i] = feq_i(structure, i, 1.0f, ux_p, uy_p) + f_neq;
      outlet->new_distribution[i] = outlet->distribution[i];
    }

    outlet->rho = 1.0f;
    outlet->macroscopic_velocity[0] = ux_p;
    outlet->macroscopic_velocity[1] = uy_p;
  }
}

/* Inizializza l'intero campo del channel flow con il profilo di Poiseuille a regime.
 * Serve solo per impostare lo stato a t=0 (profilo parabolico) e inizializza direttamente i nodi
 *
 * Per ogni nodo fluido:
 *   rho = 1
 *   u_x(y) = u_max * 4 * yy * (H - yy) / H^2,  con yy = y + 0.5
 *   u_y = 0
 * poi imposta f_i = f_i^eq(rho, u) tramite init_eq.
 *
 * Lo shift di 0.5 in yy tiene conto del bounce-back half-way: le pareti
 * stanno a y = -0.5 e y = H - 0.5, quindi il profilo si annulla lì e non
 * sui nodi di riga 0 e H-1.
 *
 * Partire già da un campo coerente con l'inlet evita l'onda di pressione
 * che si genera con un avvio impulsivo (u = 0 ovunque e inlet a u_max).
 *
 * Gli ostacoli restano fermi (init_eq azzera la loro velocità).
 *
 * Da chiamare una sola volta, prima del ciclo principale, dopo aver creato
 * la griglia e marcato gli ostacoli.
 *
 * Parametri:
 *   lattice   griglia di nodi (width x height)
 *   structure struttura D2Q9 (pesi e velocità)
 *   u_max     velocità massima al centro del canale (in unità di lattice, <~ 0.1)
 *
 */
void init_channel_field(Lattice *lattice, const Structure *structure, float u_max)
{
  for (int y = 0; y < lattice->height; y++)
    for (int x = 0; x < lattice->width; x++)
    {
      Node *n = &lattice->grid[IDX(x, y, lattice->width)];
      n->rho = 1.0f;
      if (!n->is_obstacle)
      {
        const float H = (float)lattice->height;
        const float yy = (float)y + 0.5f;
        n->macroscopic_velocity[0] = u_max * 4.0f * yy * (H - yy) / (H * H);
        n->macroscopic_velocity[1] = 0.0f;
      }
      init_eq(n, structure, PROBLEM_CHANNEL);
    }
}