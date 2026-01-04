## Paper ↔ code map: arXiv:2507.01604 (Budd, Németh)

This note maps the main model definitions and Markov chain logic from
*Phases of Tree-decorated Dynamical Triangulations in 3D* (arXiv:2507.01604) to
their implementation in this repository.

### State space: \((\mathcal{T}, \mathcal{S}, \mathcal{S}^*)\)
- **Paper**: Section 3.1 (“Markov chain”) uses states consisting of a triangulation \(\mathcal{T}\) plus a vertex spanning tree \(\mathcal{S}\) and a tetrahedron (dual) spanning tree \(\mathcal{S}^*\).
- **Code**:
  - Triangulation core type: `core/triangulation.h`, `core/simp_struct.h`
  - Vertex tree bits: `Simplex::in_spanning_tree_[6]` (`core/simp_struct.h`)
  - Dual tree bits: `Simplex::in_dual_spanning_tree_[4]` (`core/simp_struct.h`)

### Middle graph and its invariants (loops + connected components)
- **Paper**: middle graph \(\mathcal{G}\) is the complement of the two trees; invariants:
  - number of connected components \(N_C\),
  - number of loops \(N_L\) (computed via Euler-type relation).
- **Code**:
  - Dynamic connectivity structure: `DynamicConnectivity mid_graph_` (`core/triangulation.h`)
  - Connected components counter: `num_connected_` and `getMiddleGraphNumConnected()`
  - Loops are computed as `nl = nc + E - V`:
    - in action: `mc/triangulation_action.h` (`nl = nc + getMiddleGraphEdgeSize() - getMiddleGraphNodeSize()`)
    - in output: `mc/triangulation_print.h` (`nLoop = nComp + nEdges - nNodes`)

### Action / Boltzmann weight
- **Paper**: DT part \(S_{DT}=-\kappa_0 N_0 + \kappa_3 N_3\) plus couplings for \(N_L\) and \(N_C\). Sampling uses \(e^{-S}\).
- **Code** (`mc/triangulation_action.h`):
  - `action = kappa3*n3 - kappa0*n0 + epsilon*(n3-n3bar)^2 - betaL*nl - betaC*nc`
  - Acceptance uses `exp(SA - SB)` (equivalent to \(e^{-(S_B-S_A)}\)).

### Proposal kernel: move selection
- **Paper**: local moves + their inverses plus tree-update moves (Section 3.1.1–3.1.4).
- **Code**:
  - Move selection: `MonteCarloGraphMove()` (`mc/mc.h`)
  - Tunable weights: `probm1/probm2/probm3/probmtv/probmtd` from config (`main.cpp`, `core/globals.h`)

### Local moves on triangulation (Section 3.1.1–3.1.3)
#### Triangular pillow (0↔2)
- **Paper**: Eq. (15)–(16) (acceptance) and Sec. 3.1.1.
- **Code**:
  - Forward 0→2: `moves/triangular_pillow.h` (`TryGraphMove02`)
  - Inverse 2→0: `moves/triangular_pillow_inverse.h` (`TryGraphMove20`)
  - Key detail: the paper notes multi-stage accept/reject (footnote in Sec. 3.1.1). The code implements this by “early rejection” (cheap Bernoulli filters) to effectively fold parts of the proposal-ratio (e.g. the `f` factor for dual-tree options) into the proposal step rather than the final Metropolis acceptance.

#### Bistellar flip (2↔3)
- **Paper**: Sec. 3.1.2, Eq. (17)–(18). Includes a lookup-table factor \(B_1/B_2\) for dual-tree local configurations.
- **Code**:
  - Forward 2→3: `moves/bistellar_flip.h` (`TryGraphMove23`)
  - Inverse 3→2: `moves/bistellar_flip_inverse.h` (`TryGraphMove32`)
  - Dual-tree lookup tables + option counting: `graphs/tree_functions.h` (`getDualSpanningTreeMove23Id`, `getDualSpanningTreeMove32Id`)
  - As in the paper, the code does multi-stage acceptance: it applies a cheap Bernoulli filter using `options/return_options` to account for asymmetry in the lookup table, then uses a simpler MH test for the remaining ratio.

#### Quadrangular pillow (edge 0↔2)
- **Paper**: Sec. 3.1.3, Eq. (19)–(20), with factors `f1`/`f2` depending on whether relevant elements are in \(\mathcal{S}\) or \(\mathcal{S}^*\).
- **Code**:
  - Forward: `moves/quadrangular_pillow.h` (`TryGraphMoveEdge02`)
  - Inverse: `moves/quadrangular_pillow_inverse.h` (`TryGraphMoveEdge20`)
  - Code computes the same structure via `factor` branches and (again) uses early rejections for cheap constraints.

### Tree update moves (Section 3.1.4)
- **Paper**: acceptance \(\min(1,e^{-\Delta S})\) (Eq. (21)).
- **Code** (`moves/graphmoves.h`):
  - Vertex-tree move: `TryGraphTreeMove`
  - Dual-tree move: `TryGraphDualTreeMove`
  - Both use `getProbabilityNow(..., prob=1)`.

### Selection primitives: “uniform random triangle/edge”
- **Paper**: local moves select triangles uniformly; inverse moves select special coordination objects uniformly.
- **Code**:
  - “Triangle handle” is a `(simplex, face, edge)` corner `Handle` (see `core/simp_struct.h`).
  - `getRandomEdge(rng)` samples uniformly over all such handles, which is uniform over triangles up to a constant factor (each triangle has 6 handles).
  - Inverses sample from maintained pools:
    - coord-2 vertices: `coord_2_nodes_`
    - coord-2 edges: `coord_2_edges_`
    - coord-3 edges: `coord_3_nodes_`

