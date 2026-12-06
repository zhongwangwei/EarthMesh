#!/usr/bin/env bash
set -euo pipefail

readonly MESH_SRC="rust/earthmesh_mesh/src"
readonly METHOD_C_SRC="rust/earthmesh_refine_method_c/src"

printf "\n[Method-C neighbor coverage]\n"
grep -rnE "pub fn derive_icosahedron_m_neighbors_canonical\(" \
  "$MESH_SRC/icosahedron_m_neighbors/mod.rs"
grep -rnE "fn (method_c_refinement_start_point_with_neighbors|method_c_march_from_nearby_pentagon_to_region_with_neighbors|method_c_thirdm_neighbors_canonical_with_neighbors|opposite_ring_u_edge_with_neighbors|mark_fill_rad3_faces_with_neighbors|selected_region_thirdm_seed_points_with_neighbors)" \
  "$METHOD_C_SRC"

printf "\n[Potential bypass calls]\n"
if grep -rnE "\.(method_c_refinement_start_point|method_c_march_from_nearby_pentagon_to_region|method_c_thirdm_neighbors_canonical|opposite_ring_u_edge|mark_fill_rad3_faces|selected_region_thirdm_seed_points)[[:space:]]*\(" \
  "$MESH_SRC" rust/earthmesh_mesh/tests "$METHOD_C_SRC" rust/earthmesh_refine_method_c/tests; then
  printf "\n[FAILED] found a call that bypasses explicit neighbor connectivity.\n"
  exit 1
fi

printf "[PASSED] Method-C selection paths use explicit neighbor connectivity.\n"
