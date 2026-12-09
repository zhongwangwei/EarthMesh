# CMRC Dual Voronoi Transition-Zone Repair (`dual_repair`)

`dual_repair` eliminates dual Voronoi edge-ratio (`aspect_ratio > 4.0`) and edge-length CV (`cell_edge_cv > 0.35`) warnings across CMRC reverse-coarsening transition zones while preserving:

- **Zero core distortion**: finest-level (`max_level`) interior vertices are frozen during primary optimization (`Phases 1–3`) so finest core cells remain bit-identical to baseline when untouched.
- **Full certification**: zero physical, conservation-balance, remap-closure, Delaunay, or Voronoi-validity errors, plus strict primal triangle angle bounds and adjacent-resolution-ratio guardrails.
- **Explicit opt-out (`Off` / `EARTHMESH_CMRC_DUAL_REPAIR=0`)**: high-level `CertifiedRefinementRecipe` and `CertifiedRunOptions` enable `coupled` by default, while low-level `DualRepairOptions::default()` stays `Off` and setting `off` produces bit-exact baseline output.

---

## 1. Architecture & Algorithm

1. **Dual-Aware Topology Lookahead** (`rust/earthmesh_refine_certified/src/coarsen/component_transaction.rs`):
   - Evaluates candidate transition topologies via `dual_window_score` using `dual_cell_metrics_and_area`, tracking `aspect_ratio`, `cell_edge_cv`, and adjacent cell resolution ratio `sqrt(max(A_u, A_v) / min(A_u, A_v))`.
   - Triggers bounded alternate topology lookahead when any dual warning exists or `max_adj_ratio > max_adjacent_resolution_ratio_warn * 0.975` (`1.95` under default `2.0`).
   - Rejects alternates that increase warning counts or breach thresholds / adjacent-ratio safety margin.
2. **Post-Epoch Whole-Mesh Coupled Repair** (`rust/earthmesh_refine_certified/src/coarsen/dual_repair.rs`, orchestrated by `scheduler.rs`):
   - **Core freeze**: fixes open-region boundary sites plus all non-edge vertices at `max_level` during Phases 1–3.
   - **Cached patch-local evaluator (`DualMeshCache` + `DualPatchEvaluator` + `DualPatchScratch`)**: stores only global `triangles` and `cell_faces`, constructs dense patch-local vertex/face/cell index tables (`DualPatchScratch::default()` + `prepare_patch`), and updates only patch-affected circumcenters and cell areas in tangent coordinates via exact exponential map (zero global-sized buffers per patch or Rayon worker thread).
   - **4-Phase schedule**:
     - *Phase 1*: Gauss-Seidel coordinate sweeps with batch-first certification and per-move fallback.
     - *Phase 2*: Warning-targeted `(1 -> 2 -> 3)`-ring L-BFGS (`Normal` then `Polish`) focusing movable neighbors around remaining warnings (including coarser neighbors adjacent to frozen core seams).
     - *Phase 3*: Partitioned `Minimax` L-BFGS (`partition_movable_components` splits movable transition sites into 3-hop-decoupled connected components; single-component meshes run directly while multi-component meshes solve independent regions in parallel via `solve_dual_lbfgs_patch` + `rayon::par_iter()` with batch-first certification and per-component halving damping fallback) to compress tail extremes without cross-region coupling or rollback.
     - *Phase 4*: Targeted `(1 -> 2 -> 3)`-ring unfreeze around stubborn boundary seams to resolve remaining warnings while respecting primal angle bounds, dual-angle soft regularization, and adjacent-resolution-ratio walls.
3. **Incremental Local Certification** (`scheduler.rs`):
   - Per-patch and batch checks validate only `changed_faces` and touching cells via `Certificate::verify_geometry_region_within`, `VoronoiRemapSource::remap_sites_to`, and `row_required_level`.
   - Followed by a single whole-mesh `max_adjacent_resolution_ratio`, `certify_stage_geometry`, and `certify_stage_cells` gate with full rollback to pre-repair coordinates on rejection.

---

## 2. Configuration & Precedence

All controls are represented by `DualRepairMode` / `DualRepairOptions` (in `rust/earthmesh_refine_certified/src/coarsen/dual_repair.rs`) and threshold-parameterized via `earthmesh_quality::QualityThresholds`.

### `project.yaml` (`earthmesh_project`)
Under `refinement.certified`:
- `dual_repair`: `coupled` (default, omitted in YAML/Namelist) | `off` | `per_component`
- `dual_topology_lookahead`: `true` | `false` (optional override; defaults to `true` when `dual_repair: coupled`, otherwise `false`)

### Tauri Desktop GUI (`gui-tauri`)
Under CMRC refinement controls (`set_certified_options` / `ProjectSummary`):
- `certifiedDualRepair`: `coupled` (default) | `per_component` | `off`
- `certifiedDualTopologyLookahead` (expert): `auto` (null, mode default) | `on` | `off`
- The CMRC certificate card renders the effective resolved `dual_repair` (`mode` + `topology_lookahead`) record alongside geometry and balance provenance.

### Engine Namelist (`&certified` and `&quality`)
- `&certified` (via `CertifiedRunOptions::default()`, default `coupled`):
  - `NL%dual_repair = 'coupled' | 'per_component' | 'off'` (also accepts `.true.` / `.false.`)
  - `NL%dual_topology_lookahead = .true. | .false.` (field-order independent)
- `&quality`: `aspect_ratio_warn`, `cell_edge_cv_warn`, `max_adjacent_resolution_ratio_warn`, and `angle_deviation_warn_deg` are threaded directly into lookahead, patch objectives, and post-repair checks.

### Environment Variable Overrides
`DualRepairOptions::resolve_with_env` resolves environment overrides in precedence order:
1. `EARTHMESH_CMRC_DUAL_REPAIR` (`off|none|0|false`, `per_component|ratio_only`, `coupled|whole_mesh|1|true|on`) sets the preset and takes precedence over the legacy variables.
2. Otherwise, the three legacy experimental flags (`EARTHMESH_CMRC_DUAL_EDGE_REPAIR`, `EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR`, `EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD`, each `"1"`/`"0"`) override `DualRepairOptions` field-by-field.

### Certificate Provenance
`certified_certificate.json` records the resolved effective execution state under `"dual_repair"`:
```json
"dual_repair": {
  "mode": "off | per_component | coupled",
  "topology_lookahead": false
}
```

---

## 3. Multi-Case Benchmark Summary (`v14` on `7920ts`)

Run `codex-70a109a4880e4b7ea7036b0c98359773` with `EARTHMESH_CMRC_DUAL_REPAIR=1` (16 CPUs, comparing against `v13` `codex-77b5b4770f894920a1afbb91ab2f0d10` and `8dd7bb88` baseline). All 7 runs reported `0` physical/balance/remap/Delaunay/Voronoi-invalid residuals:

| Case | Baseline (`aspect / cv`) | `v14` (`aspect / cv`) | `adj_ratio` (`tw`) | Repair / Wall Time |
| --- | --- | --- | --- | --- |
| `pearl_nxp96` (2,525 parent / 108 core) | WARN (`5.5503 / 0.5027`) | Parent **PASS (`3.0938 / 0.3393`)**, Core **PASS (`1.2114 / 0.0799`)** (`dev=3.61°`) | `1.9778` (`0`) | `2.17 s` / `107.35 s` |
| `chinasea_n32` (4,745 parent / 1,786 core) | WARN (`5.0337 / 0.4867`) | Parent **PASS (`2.9877 / 0.3298`)**, Core **PASS (`2.8680 / 0.3211`)** | `1.9331` (`0`) | `2.29 s` / `10.92 s` |
| `a3_5ring` (63,810 global atmos) | WARN (`5.0227 / 0.4879`) | **PASS (`3.2582 / 0.3419`)** | `1.8492` (`0`) | `10.50 s` / `33.32 s` (`7.1×` repair speedup over `v12`) |
| `a3_3ring` (62,752 global atmos) | WARN (`5.1786 / 0.4921`) | **PASS (`3.4087 / 0.3474`)** | `1.8836` (`0`) | `10.20 s` / `33.00 s` (`7.7×` repair speedup over `v12`) |
| `global_atmos_n6` (856 coarse) | WARN (`4.169 / 0.4549`) | **PASS (`3.2215 / 0.3423`)** | `1.9748` (`0`) | `3.76 s` / `5.88 s` |
| `global_land_n12` (8,469 global land) | WARN (`4.996 / 0.4910`) | Shape/topology **PASS (`3.4864 / 0.3499`)** (only inherent 3-level `cell_area_cv=1.5605` warn) | `1.9774` (`0`) | `5.12 s` / `26.51 s` |

With `EARTHMESH_CMRC_DUAL_REPAIR=0` (`optout_off`) on `pearl_nxp96`, both `gridfile_NXP0096_hex_earthmesh_regional_parent.nc4` and `gridfile_NXP0096_hex_earthmesh.nc4` are SHA-256 identical to the unmodified `8dd7bb88` baseline.

---

## 4. Production Default-ON & Scale-Up Validation (`v15` on `7920ts`)

Run `codex-8f0e21ae21d842c18d1367049fd0c419` (16 CPUs, 64 GB RAM) verified default-ON `Coupled` behavior with **zero** `EARTHMESH_CMRC_DUAL_*` environment variables set (`v15_default`), explicit `EARTHMESH_CMRC_DUAL_REPAIR=0` opt-out (`optout_off`), Phase 3 multi-component partitioning, and scale-up stress runs (all 9 runs reported `0` physical/balance/remap/Delaunay/Voronoi-invalid residuals):

- **Default-ON & Certificate Audit**: All 8 `v15_default` runs recorded `"dual_repair": {"mode": "coupled", "topology_lookahead": true}`, and all 6 existing cases reproduced `v14` `aspect_ratio_max`, `cell_edge_length_cv_max`, and `max_adjacent_resolution_ratio` identically.
- **Bit-exact Opt-out**: `pearl_nxp96 [optout_off]` recorded `"dual_repair": {"mode": "off", "topology_lookahead": false}` and matched both `8dd7bb88` baseline `.nc4` files byte-for-byte (`407db1f4...`, `41fdfb9b...`).
- **Multi-component & Scale-Up Highlights**:
  - `global_land_n24` (21,512 cells, global land): **PASS** (`aspect 5.1873->3.4423`, `cv 0.5090->0.3498`, `adj=1.9669`, `tw=0`), Phase 3 split into 5 independent components (`proposed=4, accepted=4`), repair `14.54 s` / wall `28.87 s`, peak RSS `418,816 KB`.
  - `a3_n128_5ring` (235,906 cells, `NXP=128` MPAS): **PASS** (`aspect 5.1301->3.7358`, `cv 0.4950->0.3496`, `adj=1.8757`, `tw=0`), repair `19.39 s` / wall `112.04 s`, peak RSS `6,859,592 KB` (`6.54 GiB`); exported MPAS `mesh.nc4` (`707,712` edges) has zero non-positive `dcEdge`/`dvEdge`/`areaCell` and `(dv/dc)_min = 0.192909`.

---

## 5. Patch-Local Memory Refactor & ~1M-Cell `NXP=256` Validation (`v16` on `7920l`)

Runs `codex-e2764b988cd44b3b93e547588db73712` (parity suite) and `codex-a9c5b177546140eea62f5eedd214653d` (`a3_n256_5ring`, `--max-tris 30000000`, 16 CPUs) validated the patch-local `DualPatchEvaluator` / `DualPatchScratch` refactor and scaled up to ~909k cells:

- **Exact parity vs `v15`**: `pearl_nxp96`, `global_land_n24`, `a3_5ring`, and `a3_n128_5ring` matched `v15` quality metrics identically (`exact=True`), while `a3_n128_5ring` repair time improved from `19.39 s` to `18.28 s`.
- **`a3_n256_5ring` (`NXP=256`, 908,899 cells / 2,726,691 MPAS edges / 20,971,520 finest mother triangles)**:
  - **PASS** (`aspect 4.9250->3.4269` clearing `108->0` warnings, `cv 0.5401->0.3493` clearing `1171->0` warnings, `adj=1.9080`, `tw=0`, `dev=30.28°`, `primal=[38.201°, 81.799°]`, zero certification/Delaunay/Voronoi residuals).
  - Dual repair `34.26 s` (`movable=13,086`, `accepted=16,714`, `phase4=3`), `certified_construction` `340.14 s`, wall `402.69 s`, peak RSS `26,443,200 KB` (`25.22 GiB`).
  - Exported MPAS `mesh.nc4` has `dcEdge_le0 = 0`, `dvEdge_le0 = 0`, `areaCell_le0 = 0`, and `(dv/dc)_min = 0.197242`.

## 6. Scale-Up Optimizations & ~3.6M-Cell `NXP=512` Validation (`v17` on `7920l`)

To scale cleanly past `NXP=256` without excessive peak RSS or `RefCell` / depth-map bottlenecks in `elastic_component_epochs` and `transition_topology`:
- `build_mixed_from_raster` (`construction/mod.rs`) passes `&fine.mesh` to `run_elastic_component_epochs_ref` (`coarsen/scheduler.rs`) instead of cloning the full initial `fine.mesh` up front, scoping temporary planning arrays before epochs execute.
- `core_promotion_depths` (`coarsen/component_transaction.rs`) bounds promotion depth propagation to `limits.halo_expansions` when `parents.len() > 65_536` and uses `AddressSet` (`HashSet<TriangleAddress, BuildHasherDefault<AddressHasher>>` in `mother_grid/mod.rs`).
- `preflight` (`coarsen/transition_topology.rs`) uses `AddressSet` lookups and Rayon parallel prefill (`parents.len() >= 4096`) with a single `patches.known` borrow instead of millions of repeated `RefCell` borrows.

Run `codex-95c1b112c5b54e758a97fac3835bd334` (`7920l`, `--max-tris 100000000`, 16 CPUs) validated:
- **`a3_n256_5ring` bit-exact parity + speedup/RSS savings vs `v16`**: `quality_summary.json` (except `mesh_name`), `angle_metrics.json`, and `mpas_metrics.json` matched `v16` bit-for-bit, while wall time dropped `402.69 s -> 374.01 s` (`-7.1%`), `certified_construction` dropped `340.14 s -> 311.06 s` (`-8.5%`), and peak RSS dropped `26,443,200 KB (25.22 GiB) -> 23,394,852 KB (22.31 GiB)` (`-11.5%`).
- **`a3_n512_5ring` (`NXP=512`, `initial_mother_subdivision=2048`, 83,886,080 finest mother triangles -> 3,564,902 cells / 10,694,700 MPAS edges / 7,129,800 primal triangles)**:
  - **PASS** (`aspect 5.1264->3.4393` clearing `219->0` warnings, `cv 0.5009->0.3491` clearing `2,644->0` warnings, `adj=1.9731`, `tw=0`, `dev=29.30°`, `hex=[98.201°, 141.799°]`, `primal=[38.201°, 81.799°]`, Euler `2`, charge `12`, zero `balance_residuals`/`physical_residuals`/`remap_closure_errors`/Delaunay/Voronoi errors).
  - Dual repair `82.71 s` (`movable=27,186`, `accepted=38,353`, `phase4=8`), `elastic_component_epochs` `976.22 s`, `certified_construction` `1,229.63 s`, wall `1,506.77 s` (`~25.1 min`), peak RSS `92,083,736 KB` (`87.82 GiB`).
  - Exported MPAS `mesh.nc4` has `dcEdge_le0 = 0`, `dvEdge_le0 = 0`, `areaCell_le0 = 0`, and `(dv/dc)_min = 0.199686`.
