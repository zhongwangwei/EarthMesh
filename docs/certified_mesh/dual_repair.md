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

## 7. Bit-Exact Remap/Topology Optimization & ~14.2M-Cell `NXP=1024` Milestone (`v18` on `7920l`)

Targeted the dominant `NXP=512` hotspots while keeping mathematical semantics and output artifacts bit-exact:
- **`remap/mod.rs`**: Parallelized `prepare_cells` and `SphericalCapIndex::new`, streamed target polygon preparation directly inside `ConservativeRemap::overlap_prepared`, and dropped raw `cells` storage from `PreparedRemapSource`.
- **`coarsen/component_transaction.rs`**: Parallelized `validate_level_mapping` and `validate_physical_eligibility` (`parents.len() >= 4096`), eliminated 20.5M-entry `BTreeSet`/`AddressSet` allocations in `validate_preflight` and `core_promotion_depths` when `component.parents` is strictly sorted, and added an identity `level_source_slots` fast-path for `source_degree_forecast` in `remap_transition_trial`.
- **`coarsen/transition_topology.rs`**: Deferred `SearchWindow::around` `BTreeSet` construction past the `> half` check, parallelized `uncovered` parent scanning, eliminated duplicate 20.5M `BTreeMap<TriangleAddress, ParentPatch>` in `solve_once` by borrowing `patches.known`, replaced `base_degree_forecast` hash/tree updates with dense `Vec<i16>` accumulation, and restricted `coarse_boundary_edges` to scan only `transition` neighbors instead of all `core` parents.

Runs on `7920l` validated:
- **Parity + speedup/RSS (`codex-ac7a0308b0a14094a729209b880d312f`, 16 CPUs)**:
  - `a3_n256_5ring`: `quality_summary.json` (except `mesh_name`), `mpas_metrics.json`, and `certified_certificate.json` matched `v17` bit-for-bit; wall time dropped `374.01 s -> 285.56 s` (`-23.7%`), `certified_construction` `311.06 s -> 221.70 s` (`-28.7%`), and peak RSS `22.31 GiB -> 20.94 GiB` (`-6.1%`).
  - `a3_n512_5ring`: `quality_summary.json` (except `mesh_name`), `mpas_metrics.json`, and `certified_certificate.json` matched `v17` bit-for-bit; wall time dropped `1,506.77 s -> 1,166.47 s` (`-22.6%`), `initial_requirement_projection` `189.06 s -> 49.16 s` (`-74.0%`), `component_topology_search component=0` `179.32 s -> 132.49 s` (`-26.1%`), `component_remap component=0` `102.77 s -> 30.70 s` (`-70.1%`), `certified_construction` `1,229.63 s -> 883.48 s` (`-28.2%`), and peak RSS `92,083,736 KB (87.82 GiB) -> 85,888,020 KB (81.91 GiB)` (`-6.7%`).
  - `global_land_n64` (multi-component landmesh, 10 coarsening components, `gradation_rings_per_level=2`, 72,073 closed-sphere / 36,179 published cells, `135.03 s`, `1.65 GiB`): `product_outcome="certified_adaptive"`, `aspect=3.9113` (`545->0` warnings), `cv=0.3500` (`3,945->0` warnings), and zero certification/topology residuals, with `verdict="warn"` (`max_adjacent_resolution_ratio=2.0241`, `transition_continuity_warning_count=17`). Log analysis traced this to component `6` (`1->0`) rejecting an `adj=1.8896` / `adj_warnings=0` alternate topology (`ratio_warnings=446`, `cv_warnings=3595` vs baseline `545`, `3945`) because `DualWindowScore::improves` vetoes pre-repair candidates with higher `max_cv`; deferred to `v19` to keep `v18` strictly bit-exact.
- **`a3_n1024_5ring` (`NXP=1024`, `codex-290ed56fc10d44bdb283226dc1a95ae1`, 32 CPUs / 512 GB, `initial_mother_subdivision=4096`, 335,544,320 finest mother triangles -> 14,161,177 cells / 42,483,525 MPAS edges / 28,322,350 primal faces)**:
  - **PASS** (25/25 gates pass, zero `topology_issues`): `aspect 5.3219->3.5076` clearing `657->0` warnings, `cv 0.5084->0.3500` (`0.349981`) clearing `5,070->0` warnings, `adj=1.9528`, `tw=0`, `isolated_refined=0`, `dev=30.21°`, `hex=[98.201°, 141.800°]`, `primal=[38.201°, 81.799°]`, Euler `2`, charge `12`, zero `balance_residuals`/`physical_residuals`/`remap_closure_errors`/Delaunay/Voronoi errors.
  - `initial_requirement_projection` `205.14 s`, `elastic_component_epochs` `3,186.58 s`, `post_epoch_dual_repair` `201.35 s` (`movable=46,911`, `accepted=68,140`, `phase4=52`), `certified_construction` `3,620.61 s`, wall `4,807.74 s` (`~80.1 min`), peak RSS `333,944,480 KB` (`318.47 GiB`).
  - Exported MPAS `mesh.nc4` has `dcEdge_le0 = 0`, `dvEdge_le0 = 0`, `areaCell_le0 = 0`, and `(dv/dc)_min = 0.187433`.

## 8. Adjacent-Resolution Preference & Active `adj_ratio` Repair (`v19` on `7920l`)

Addressed the `global_land_n64` adjacent-resolution warning (`gradation_rings_per_level=2`) without changing healthy `a3` meshes:
- **`coarsen/component_transaction.rs`**: Updated `DualWindowScore::improves` so reducing `adj_warnings` (without increasing `ratio_warnings`, `cv_warnings`, or `max_adj_ratio`) is no longer blocked by minor pre-repair `max_cv`/`peak` increases.
- **`coarsen/dual_repair.rs`**: Separated penalty target `adj_ratio_target` (`0.995 * warn`, `1.99`) from per-site/per-patch/per-component hard ceilings `max(before_adj, adj_target)` across Phases 1–4; added `PatchEvalResult.max_adj_ratio` / `adj_warnings`, `patch_eval_improves`, `collect_warnings_with_adj` seeding for `adj > warn` pairs, active `adj_ratio` acceptance/damping in GS sweeps and Phase 3, and `max_adj`/`adj_warnings` summary logging.

Run `codex-0cd458765fa14eff8d66f91271f3d6a4` (`7920l`, 16 CPUs) validated:
- **`a3_n256_5ring` parity vs `v18`**: `quality_summary.json` (except `mesh_name`), `mpas_metrics.json`, and `certified_certificate.json` matched `v18` bit-for-bit (`wall=292.60 s`, peak RSS `21,975,192 KB` = `20.96 GiB`).
- **`global_land_n24` (`gradation_rings_per_level=2`, 21,512 closed-sphere / 12,049 land cells)**: **PASS** (`aspect=3.4423`, `cv=0.3498`, `adj=1.9669`, `tw=0`, `non_pass=[]`, `32.70 s`, `366,684 KB`).
- **`global_land_n64` (`gradation_rings_per_level=2`, 72,073 closed-sphere / 36,158 land cells)**: upgraded **`warn -> PASS`**: component `6` selected the `adj=1.8894` (`adj_warnings=0`) alternate topology, `post_epoch_phase3_components` accepted `1/2`, and `post_epoch_dual_repair` (`63.98 s`, `81,536` moves) finished at `aspect=3.9113` (`443->0`), `cv=0.3500` (`3,573->0`), `adj=1.9900`, `tw=0`, `non_pass=[]`, wall `136.46 s`, peak RSS `1,632,592 KB` (`1.56 GiB`).
- **`global_land_n128` (`gradation_rings_per_level=2`, 197,719 closed-sphere / 77,014 land cells, 15 components, `191.31 s`, `5.59 GiB`)**: closed-sphere certification and `post_epoch_dual_repair` (`90.01 s`, `101,659` moves, `phase3=7/9`) eliminated all `ratio` and `adj` warnings (`aspect=5.9886->3.8233`, `610->0`; `max_adj=1.9457->1.9900`, `adj_warnings=0`) and reduced `cv_warnings` from `4,223` to `9` (`max_cv=0.5374->0.4128`); `final_quality/refinement/quality_summary.json` reported `verdict="warn"` with `cell_edge_length_cv_max=0.4128` and `4` landmask-edge isolated refined cells (and `0` `orphan_cell_count`).

## 9. Phase 4 4-Ring Escalation & Surviving-Cluster L-BFGS (`v20` on `7920l`)

Eliminated the residual 9-cell Honshu CV cluster on `global_land_n128` without affecting any mesh cleared in earlier rounds:
- **`coarsen/dual_repair.rs`**: Extended Phase 4's per-site round schedule with `(4, 0.85, 200)` and `(4, 0.95, 240)` rounds (with `rings >= 4 && round_accepted == 0` early break) and added up to 2 surviving-cluster joint L-BFGS passes (4-hop neighborhood expansion partitioned via `partition_movable_components(..., 3)` with damped `0.5 / 0.25 / 0.125` certification fallback). Because cleared meshes exit at the top of rounds 1–4, healthy runs stay bit-exact with zero extra cost.

Run `codex-c883625dcd534005ae76e99ca467e102` (`7920l`, 16 CPUs) validated:
- **Exact parity vs `v19`**:
  - `global_land_n64`: closed-sphere `quality_summary.json` (except `mesh_name`) and `certified_certificate.json` matched `v19` bit-for-bit (`PASS`, `asp=3.9113`, `cv=0.3500`, `adj=1.9900`, `tw=0`, `non_pass=[]`, `139.05 s`, `1.59 GiB`).
  - `a3_n256_5ring`: `quality_summary.json` (except `mesh_name`), `mpas_metrics.json`, and `certified_certificate.json` matched `v19` bit-for-bit (`PASS`, `asp=3.4269`, `cv=0.3493`, `adj=1.9080`, `tw=0`, `294.09 s`, `21.00 GiB`).
- **`global_land_n128` (`gradation_rings_per_level=2`, 197,719 closed-sphere / 77,014 land cells, 15 components, `193.50 s`, `5,826,480 KB` = `5.56 GiB`)**:
  - Closed-sphere `quality_parent`: **PASS** (`aspect=3.8233` clearing `610->0`, `cv=0.3500` clearing `4,223->0`, `adj=1.9900`, `tw=0`, `dev=30.37°`, `non_pass=[]`).
  - `phase4_dual_repair` accepted `70` (up from `59` in `v19`), `post_epoch_dual_repair` took `92.61 s` (`101,670` accepted moves), `certified_construction` `178.80 s`, `product_outcome="certified_adaptive"` with zero balance/physical/remap/Delaunay/Voronoi errors.
  - `final_quality/refinement/quality_summary.json` on the landmask-clipped mesh (`77,014` cells) cleared all CV and aspect warnings (`asp=3.8233`, `cv=0.3500`, `adj=1.9900`), leaving only `4` landmask-edge `isolated_refined_cell_count` warnings (`verdict="warn"`).

## 10. On-Demand Sub-Kilometer Regional Validation (`v21` on `7920l`)

Validated EarthMesh's on-demand regional reverse-coarsening path (`build_region_certified_construction`) at **~0.87 km (`subdivision = 8192`)** and **~435 m (`subdivision = 16384`)** while fixing two sub-km blockers exposed by the first `7920l` run (`codex-13db9562db304635874c32dd8ac119f0`):
- **`earthmesh_delivery/src/mpas_unstructured_mesh_builders/full.rs`**: Preserved legacy integer division `(7680 / nxp / 2^(step - 1))` when `subdivision <= 7680` and fell back to exact float `7680.0 / (nxp * 2^(step - 1))` when `subdivision > 7680`, fixing `nominal_min_dc = 0` (`MPAS nominalMinDc is not positive`) at `8192` / `16384` (+ regression test `mpas_full_builder_nominal_min_dc_uses_float_fallback_for_sub_km_subdivisions` in `mpas_full_builder.rs`).
- **`earthmesh_cli/src/refine_pipeline/certified_pipeline.rs`**: Short-circuited `required_levels[row_offset + i] >= requested` before polygon point-in-polygon checks in `requirement_planning`, cutting `pearl_*` planning time on `7200 x 3600` rasters from **`~378.7 s` -> `30.0–32.4 s`** (`>11x` faster).

Run `codex-a74d09247b9c4aca9a69127f14a6ff99` (`7920l`, 32 CPUs / 256 GiB) validated all 4 cases cleanly (`rc=0`, zero balance/physical/remap/Delaunay/Voronoi/topology residuals, `le0=0` on all MPAS exports):
- **`pearl_1km_n1024_l3`** (`NXP=1024 + L3`, `subdivision=8192`, `built=482,176 / 1,342,177,280` = **`0.036%`** of whole sphere, `wall=52.42 s`, `peak_rss=1.31 GiB`):
  - `final_quality` (`12,001` cells): **PASS** (`non_pass=[]`, `aspect=3.1673`, `cv=0.3490`, `adj=1.8158`, `tw=0`, `L3` mean cell area `0.734 km²`); `MPAS`: `dcEdge=0.590/0.929/2.327 km`, `(dv/dc)_min=0.2269`.
- **`prd_1km_n512_l4`** (`NXP=512 + L4`, `subdivision=8192`, 4-level cascade, `built=2,501,120 / 1.34B` = **`0.186%`**, `wall=77.25 s`, `peak_rss=3.50 GiB`):
  - `final_quality` (`18,542` cells) & `quality_parent` (`22,518` cells, `L4` mean `0.731 km²`): all shape/topology/transition gates pass (`aspect=3.1545`, `cv=0.3437`, `adj=1.9272`, `tw=0`); only multi-level `cell_area_cv` warns; `MPAS`: `dcEdge=0.621/1.775/18.203 km`, `(dv/dc)_min=0.2488`.
- **`southchina_1km_n1024_l3`** (`NXP=1024 + L3`, `subdivision=8192`, `built=2,911,232 / 1.34B` = **`0.217%`**, `wall=131.43 s`, `peak_rss=3.91 GiB`):
  - `final_quality` (`192,867` cells) & `quality_parent` (`196,436` cells, `L3` `113,982` cells mean `0.736 km²`): all shape/topology/transition gates pass (`aspect=3.9291`, `cv=0.3500`, `adj=1.9455`, `tw=0`); only multi-level `cell_area_cv` warns; `MPAS`: `dcEdge=0.591/0.948/9.413 km`, `(dv/dc)_min=0.1853`.
- **`pearl_500m_n2048_l3`** (`NXP=2048 + L3`, `subdivision=16384`, equiv. `5,368,709,120` global triangles, `built=776,192` = **`0.014%`**, `wall=66.83 s`, `peak_rss=1.55 GiB`):
  - `final_quality` (`46,433` cells): **PASS** (`non_pass=[]`, `aspect=3.1503`, `cv=0.3489`, `adj=1.8827`, `tw=0`, `L3` `47,368` cells mean `0.184 km²`); `MPAS`: `dcEdge=0.307/0.465/1.133 km`, `(dv/dc)_min=0.2674`.

## 11. Global On-Demand Mixed Reverse Coarsening & Sub-km Closed-Sphere Validation (`v22` on `7920l`)

Enabled global variable-resolution runs (`mask_domain_global = .TRUE.`) to materialize the finest mother only over `R ∪ F` and assemble the settled base faces `S` into a certified closed sphere (`build_global_on_demand_mixed_construction`), plus fixed the `v21` CI `"zero_nominal"` regression (`mpas_final_delivery`, `step = usize::BITS`):
- **`earthmesh_delivery/src/mpas_unstructured_mesh_builders/full.rs`**: Guarded `nominal_min_dc_km` against `usize` subdivision overflow (`nxp * 2^(step - 1)`), keeping `legacy_km` when `> 0`, `7680.0 / subdivision` for all valid sub-km subdivisions (`8192`, `16384`, ...), and `0.0` on overflow (`mpas_delivery` 59 + `mpas_full_builder` 6 + `mpas_final_delivery` 16 all pass).
- **`coarsen/region_plan.rs` & `coarsen/region_assembly.rs`**: Added streaming `assemble_region_sphere_with_built` using `HashMap<VertexOrigin, _>` + sorted two-pointer leaf/settled merge and stack-oriented `finest_corner_origin` without requiring `SettledRegion::listed_faces()` (`assemble_with_built_matches_listed_assembly_bit_for_bit` in `region_epochs.rs`).
- **`remap/mod.rs`**: Sorted `ConservativeRemap::renumbered` rows by `target` when renumbering into a closed assembled sphere changes site ordering.
- **`construction/mod.rs`**: Wired `build_global_on_demand_mixed_construction` into `build_mixed_certified_construction_impl` whenever `local_update.is_none()`, `extent.settled_faces > 0`, `!extent.region.is_empty()`, and either `required_cells > budget` or `built * 2 <= required_cells` (`global_on_demand_mixed_construction_matches_whole_sphere` verifies bit-exact match vs whole-sphere control).

Run `codex-3f700ca5a2f64042bef965dbac87f64b` (`7920l`, 32 CPUs / 256 GiB) validated all 3 global closed-sphere cases (`rc=0`, `Euler=2`, `charge=12`, zero balance/physical/remap/Delaunay/Voronoi/topology errors, `le0=0` on all MPAS exports):
- **`a3_n256_5ring` parity & speedup vs `v20`**: `quality_summary.json` (`908,899` cells, **PASS**, `aspect=3.4269`, `cv=0.3493`, `adj=1.9080`, `tw=0`) and `mpas_metrics.json` matched `v20` **exact-equal** (`built=1,030,752 / 20,971,520` = **`4.91%`**), while cutting `certified_construction` **`229.76 s -> 60.78 s` (-73.5%)**, total wall time **`294.09 s -> 126.98 s` (-56.8%)**, and peak RSS **`21.00 GiB -> 5.24 GiB` (-75.1%)**.
- **`global_prd_1km_n512_l4`** (`NXP=512 + L4`, `subdivision=8192`, equiv. `1.34B` finest triangles, `built=2,501,120` = **`0.186%`**, `wall=294.36 s`, `peak_rss=14.96 GiB`):
  - Closed sphere (`2,639,196` cells / `7,917,582` MPAS edges): `final_quality` & `quality_main` **PASS** (`non_pass=[]`, `aspect=3.1545`, `cv=0.3437`, `adj=1.9272`, `tw=0`, `L4` `8,056` cells mean area `0.731 km²`); `MPAS`: `dcEdge=0.621/15.173/18.378 km`, `(dv/dc)_min=0.2488`.
- **`global_sc_1km_n1024_l3`** (`NXP=1024 + L3`, `subdivision=8192`, equiv. `1.34B` finest triangles, `built=2,626,432` = **`0.196%`**, `wall=987.07 s`, `peak_rss=57.54 GiB`):
  - Closed sphere (`10,659,752` cells / `31,979,250` MPAS edges): `final_quality` & `quality_main` **PASS** (`non_pass=[]`, `aspect=3.9291`, `cv=0.3500`, `adj=1.9455`, `tw=0`, `L3` `113,982` cells mean area `0.736 km²`); `MPAS`: `dcEdge=0.591/7.580/9.413 km`, `(dv/dc)_min=0.1853`.

## 12. Parallel Delivery Builders, Parallel Base Assembly & Multi-Level Within-Level Area CV Gate (`v23` on `7920`)

Eliminated the serial post-construction bottlenecks exposed at 10M-cell global scale and fixed false-positive `cell_area_cv` warnings on legitimate multi-level meshes:
- **`earthmesh_mesh/src/` (11 post-construction Voronoi/MPAS builders)**: Parallelized per-cell, per-vertex, and per-edge loops with bit-exact Rayon execution and small fixed stack scratch buffers (`mesh_triangle_topology`, `mesh_vertex_ordering`, `mesh_edge_production`, `mesh_vertex_array_ordering`, `mesh_cell_vertex_ordering`, `edge_connectivity`, `mesh_area`, `mesh_area_production`, `edge_distance_angle`, `edge_weights`, `voronoi_pcvt`).
- **`earthmesh_refine_certified/src/coarsen/region_assembly.rs`**: Parallelized `assemble_region_sphere_with_built` on the `settled_n == base_subdivision` fast path across the 20 icosahedron base faces (`base_face_settled_in_order`, Rayon collection + `par_sort_unstable_by_key` + 20-face parallel leaf/settled triangle merge), preserving canonical vertex and triangle ordering bit-for-bit.
- **`earthmesh_quality/src/lib.rs`**: Computed `RefineLevelQualitySummary` prior to gate evaluation so multi-level meshes (`refine_level_groups.len() > 1`) evaluate `cell_area_cv` against `max_within_level_cv <= area_cv_warn` (1.5) instead of flagging deliberate cross-level area ratios, while keeping single-level global CV behavior unchanged.

Run `codex-083c0419b0dd4eb9ac7d68b3270ce339` (`7920`, 32 CPUs / 256 GiB) validated all 4 cases (`rc=0`, zero balance/physical/remap/topology residuals, `le0=0` on all MPAS exports):
- **Exact MPAS parity + end-to-end speedup vs `v22`**:
  - **`global_prd_1km_n512_l4`** (`2,639,196` cells / `7,917,582` edges): `mpas_metrics.json` **exact-equal** to `v22` (`PASS`); `assemble_region_sphere` **`13.16 s -> 3.50 s` (`3.76x`)**, total wall **`294.36 s -> 256.79 s` (`-12.8%`)**, peak RSS **`14.96 GiB -> 13.33 GiB`**.
  - **`global_sc_1km_n1024_l3`** (`10,659,752` cells / `31,979,250` edges): `mpas_metrics.json` **exact-equal** to `v22` (`PASS`); `assemble_region_sphere` **`53.31 s -> 16.21 s` (`3.29x`)**, `certified_construction` **`151.60 s -> 114.73 s` (`1.32x`)**, total wall **`987.07 s -> 843.80 s` (`-14.5%`, `-143.27 s`)**, peak RSS **`57.54 GiB -> 53.78 GiB`**.
- **`southchina_1km_n1024_l3` (`warn -> PASS`)**: Both `quality_main` (`192,867` cells, `max within-level CV = 0.192`) and `quality_parent` (`196,436` cells, `max within-level CV = 0.165`) now report **`verdict=pass`** (`non_pass=[]`, `wall=129.66 s`, `peak_rss=3.93 GiB`).
- **`chinasea_1km_n2048_l2` (new ~0.87 km regional China Sea)**: `NXP=2048 + L2` (`mother_subdivision=8192`, `built=18,459,792` / `1.34B` = `1.38%`), delivered `5,904,010` MPAS cells / `17,718,366` edges (`L2` `5,716,446` cells mean `0.811 km²`, `dcEdge=0.608/0.972/4.929 km`, `(dv/dc)_min=0.1813`), both `quality_main` and `quality_parent` **`PASS`** (`non_pass=[]`, `aspect=3.6835`, `cv=0.3500`, `adj=1.9900`, `tw=0`, `max within-level CV=0.499`), `wall=1,668.14 s` (`27.8 min`), peak RSS `32.57 GiB`.

## 13. Compact Edge-Table & Parallel Quality Admission / CMRC Voronoi Pipeline (`v24` on `7920`)

Replaced the serial `BTreeMap` / `BTreeSet` / `HashMap` bottlenecks in quality admission, regional dual auditing, and CMRC Voronoi gridfile construction with CSR/stack-buffered data structures and Rayon parallelism:
- **`earthmesh_quality/Cargo.toml` & `src/topology.rs` & `src/lib.rs`**: Introduced `CompactEdgeTable` (chunked parallel half-edge collection, stable `par_sort_by_key`, per-`v0` CSR lookup, inline 1–2 cell storage + overflow slice) and `PrecomputedTopology`, eliminating the dual `BTreeMap` allocations, redundant Euler/boundary/component/fan passes, and the 60M-element `edge_lengths: Vec<f64>` allocation; converted `connected_component_count_from_edges` to Union-Find, `non_manifold_vertex_fans_from_edges` to CSR + parallel stack-buffered BFS, and parallelized per-cell geometry, topology checks, and `collect_worst_cells` with Rayon.
- **`earthmesh_cli/src/refine_pipeline/cmrc_region.rs`**: Collapsed 6 separate full-mesh traversals in `audit_regional_dual` into a single `earthmesh_quality::compute` pass (+ parallel ring distinctness check) and parallelized `publish_regional_hex` bounds checks.
- **`earthmesh_cli/src/project_quality.rs`**: Replaced the `HashMap<(usize, [[u64; 2]; 7]), usize>` in `final_mesh_contract` with parallel splitmix64 footprint hashing + `par_sort_unstable_by_key` + collision-only exact comparison, and parallelized clockwise ring reversal.
- **`earthmesh_cli/src/refine_pipeline/certified_pipeline.rs`**: Removed ~63M per-site/per-face `BTreeSet` allocations in `build_certified_cmrc_gridfile` via `[usize; 16]` / `[usize; 8]` stack sort/dedup and parallelized both loops with Rayon.
- **`earthmesh_mesh/src/voronoi_grid/mod.rs` & `src/grid_xyz2lonlat/mod.rs`**: Parallelized `voronoi_grid_from_triangular_mesh_with_projection` and `grid_xyz2lonlat_*` array transforms.

Verified on `7920` (`v24_parallel_quality`, `RAYON_NUM_THREADS=32`, `rc=0`, zero balance/physical/remap residuals) vs `v23`:
- **Exact parity**: `mpas_metrics.json` **exact-equal** to `v23` on all 4 cases; `quality_main`, `quality_parent`, and `final_quality` all **`verdict=pass`** (`non_pass=[]`), zero integer metric differences across all geometry/topology counts, and `<= 8.1e-13` max relative float diff solely on chunked `edge_length_km.{mean,cv}`.
- **End-to-end speedups (`v24` vs `v23`, and cumulative vs `v22`)**:
  - **`southchina_1km_n1024_l3`**: wall **`129.66 s -> 115.00 s` (`-11.3%`)**, `domain_export_and_audit` **`8.81 s -> 3.13 s` (`2.81x`)**, peak RSS `3.93 -> 3.86 GiB`.
  - **`global_prd_1km_n512_l4`**: wall **`256.79 s -> 182.89 s` (`1.40x`, `-28.8%` vs `v23`; `1.61x` / `-37.9%` vs `v22` `294.36 s`)**, `final_certification_and_dual` `22.69 s -> 18.99 s`, peak RSS `13.33 -> 13.06 GiB`.
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells): wall **`843.80 s -> 539.51 s` (`1.56x`, `-36.1%` / `-304.29 s` vs `v23`; `1.83x` / `-45.3%` vs `v22` `987.07 s`)**, `final_certification_and_dual` `93.89 s -> 79.71 s`, peak RSS `53.78 -> 52.81 GiB`.
  - **`chinasea_1km_n2048_l2`** (`5.90M` China Sea cells): wall **`1,668.14 s -> 1,210.41 s` (`1.38x`, `-27.4%` / `-457.73 s`)**, `domain_export_and_audit` **`366.19 s -> 154.84 s` (`2.36x`, `-211.35 s`)**, peak RSS `32.57 -> 32.24 GiB`.

## 14. Peak-Memory Lifetime Governance, Parallel Triangle Rebuild & Single-Pass MPAS Delivery (`v25` on `7920`)

Eliminated overlapping peak-memory lifetimes across `final_certification_and_dual -> deliver_certified -> final_delivery -> write_final_mpas`, parallelized the remaining serial Method-C triangle rebuild / topology / gridfile-conversion bottlenecks, and collapsed redundant MPAS final topology passes:
- **`earthmesh_mesh/src/`**: Replaced `BTreeMap` / `BTreeSet` in `assign_method_c_triangle_seed_w_ids` (`mesh_rebuild_seeds`) and `method_c_mesh_from_triangle_seeds` (`mesh_rebuild`, bit-exact parallel half-edge sort + `first_ordinal` sort when `reserved_u_ids` is empty); parallelized `fill_method_c_w_face_neighbors_from_edges` (`mesh_rebuild_neighbors`), `derive_icosahedron_u_neighbors_canonical` (`icosahedron_u_neighbors`), `derive_method_c_m_neighbors_from_incidence` via flat CSR (`mesh_incidence`), and `TriangularMesh::validate_topology` (`mesh_topology_validation`).
- **`earthmesh_quality/src/topology.rs`**: Added single-pass `audit_topology_summary(mesh)` (one `CompactEdgeTable` + one `PrecomputedTopology` + validator pass).
- **`earthmesh_delivery/Cargo.toml` & `src/`**: Added `rayon = "1"`, replaced `HashMap` in `derive_shared_edge_neighbors` with parallel half-edge sort + added allocation-free `validate_gridfile_hex_native_rings` (`gridfile_quality_input`), replaced `HashMap`/`HashSet` + parallelized `same_cycle` checks in `verify_whole_cell_lineage` (`gridfile_lineage`), switched `validate_final_mpas_topology` to `audit_topology_summary` and staged `read_unstructured_mesh_netcdf` after `points` drop + `drop(mesh, cellwidth_km)` before MPAS subset/write (`mpas_gridfile_writers`), and parallelized `gridfile_mesh_from_one_based_state` (`from_state`) and hex winding checks (`finalize`).
- **`earthmesh_cli/src/refine_pipeline/`**: Dropped `VoronoiGridState` (`nwa > 100,000`), `final_mesh`, `remap`, and `output_mesh` immediately after last use and replaced `requested_center_lineages`/`retained_lineages` `BTreeSet`s with sorted `Vec` two-pointer intersection (`certified_pipeline.rs`, `global_source.rs`, `final_delivery.rs`).

Verified on `7920ts` (`v25_memory_and_delivery`, `RAYON_NUM_THREADS=32`, `rc=0`, zero balance/physical/remap residuals) vs `v24`, `v23`, and `v22`:
- **Bit-exact parity (`0.000e+00`)**: `mpas_metrics.json` matches `v24`/`v23` identically on all 4 cases; `quality_main`, `quality_parent`, and `final_quality` all **`verdict=pass`** (`non_pass=[]`, `int_diffs=[]`, `max_rel_vs_v24=0.000e+00`).
- **Peak RSS & wall-time reductions**:
  - **`southchina_1km_n1024_l3`**: wall **`115.00 s -> 111.40 s`** (`-3.1%` vs `v24`; `-14.1%` vs `v23`), `domain_export_and_audit` **`3.13 s -> 0.91 s` (`3.44x`)**, peak RSS `3.92 GiB`.
  - **`global_prd_1km_n512_l4`**: wall **`182.89 s -> 144.69 s`** (`1.26x` / `-20.9%` vs `v24`; **`2.03x` / `-50.8%`** vs `v22` `294.36 s`), `final_certification_and_dual` **`18.99 s -> 8.82 s` (`2.15x`)**, peak RSS **`13.06 -> 10.44 GiB` (`-20.1%` vs `v24`, `-30.2%` vs `v22` `14.96 GiB`)**.
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells): wall **`539.51 s -> 370.41 s` (`6.17 min`)** (`1.46x` / `-31.3%` vs `v24`; **`2.66x` / `-62.5%`** vs `v22` `987.07 s`), `final_certification_and_dual` **`79.71 s -> 35.24 s` (`2.26x`)**, peak RSS **`52.81 -> 41.81 GiB` (`-11.00 GiB` / `-20.8%` vs `v24`, `-27.3%` vs `v22` `57.54 GiB`)**.
  - **`chinasea_1km_n2048_l2`** (`5.90M` China Sea cells): wall **`1,210.41 s -> 921.45 s` (`15.36 min`)** (`1.31x` / `-23.9%` vs `v24`; **`1.81x` / `-44.8%`** vs `v23` `1,668.14 s`), `domain_export_and_audit` **`154.84 s -> 31.51 s` (`4.91x` vs `v24`, `11.62x` vs `v23` `366.19 s`)**, peak RSS **`32.24 -> 30.78 GiB`**.

## 15. Certified-Construction Parallelism, Single-Pass Stage Certification, MPAS Peak-RSS Reduction & 42M-Cell Scale (`v26` on `7920ts`)

Accelerated the dominant `elastic_component_epochs` / `certification` / `rebuild` / `dual_repair` / `region_mother_grid` bottlenecks in `earthmesh_refine_certified`, cut intermediate allocation overlap in `earthmesh_delivery` MPAS assembly, and fixed the `v25` CI error-string mismatch (`"5–7"` -> `"5..=7"`):
- **`earthmesh_refine_certified/src/certificate/mod.rs` & `coarsen/scheduler.rs`**: Parallelized `verify_face_orientations` and `verify_geometry_within` (`verify_dual_within`, dense `is_edge` lookup + parallel `inside_open_edges`); added `Certificate::verify_geometry_pair` so `certify_stage_geometry` verifies internal + final-delivery angle bounds without repeating orientation, topology, Delaunay, or Voronoi sweeps; reused `post_epoch_dual_repair`'s validated `ConservativeRemap` instead of rerunning `certify_stage_cells` in `elastic_final_cells`; parallelized `region_parent_requirements` with `par_sort_unstable()` + `into_par_iter()`.
- **`earthmesh_refine_certified/src/coarsen/dual_repair.rs`**: Parallelized `DualMeshCache::build`, `max_adjacent_resolution_ratio`, `vertex_neighbors` sort/dedup, `initial_scales`, and the before/after `summarize_parallel` Voronoi + `other == 0 || face < other` edge scans (eliminating both the duplicate initial `summarize` sweep and the full-mesh `BTreeSet<(usize, usize)>`), while preserving exact GS/L-BFGS/Phase-3/4 iteration order.
- **`earthmesh_refine_certified/src/mother_grid/region.rs` & `coarsen/core_condensation.rs`**: Parallelized `MotherGrid::generate_faces` (parallel face validation, vertex origin mapping, sorted origin deduplication, coordinate calculation, triangle orientation, and atomic outer-boundary marking) and `rebuild_within` (`!sparse` path using atomic coverage flags, parallel leaf resolution with stack-sorted corner checks, parallel site-liveness scan, and parallel triangle orientation).
- **`earthmesh_delivery/src/mpas_netcdf_rows/`, `mpas_topology/`, `mpas_unstructured_mesh_builders/{placeholder_rows,full}.rs`**: Parallelized MPAS row conversion helpers + added `pad_f64_rows_in_place`; added `normalize_mpas_placeholder_inputs_cow` (`Cow::Borrowed` when placeholders are already present) and `Cow::Borrowed(&edge_output.cells_on_edge)` for `!open` weight calculation; dropped each intermediate array (`mesh_cow`, `vertices_on_cell`, degree vectors, `weighed_cells_on_edge`, `cells_on_triangle`, `vertices`, `cells`, `edge_points`, lon/lat vectors, `cellwidth_cow`, raw `usize` connectivity tables) immediately before allocating the next `MpasMesh` field.
- **`earthmesh_delivery/src/mpas_gridfile_writers.rs`**: Aligned `"MPAS final cells require 5..=7 corners"` with `validate_published_cell_degrees` so `lepp_post_quality_cli` (`cli_lepp_resolved_demand_delivers_global_and_regional_mpas`) passes with zero peak-RSS regression.

Verified on `7920ts` (`v26_certified_accel_and_n2048`, `RAYON_NUM_THREADS=32`, `rc=0`, zero balance/physical/remap residuals):
- **Bit-exact parity (`0.000e+00`) across all 4 baseline cases**: `mpas_metrics.json` is exact-equal to `v25`, `quality_main`/`quality_parent` all report **`verdict=pass`** (`int_diffs=[]`, `max_rel_vs_v25=0.000e+00`):
  - **`southchina_1km_n1024_l3`**: wall **`111.40 s -> 87.33 s`** (**`-21.6%`**), `initial_geometry_certificate` `4.36 -> 0.46 s`, `elastic_level 3..0 certification_ms` `5.12 -> 0.42 s`, peak RSS `3.92 -> 3.89 GiB`.
  - **`global_prd_1km_n512_l4`**: wall **`144.69 s -> 122.84 s`** (**`-15.1%`**; vs `v22` **`2.40x`**), peak RSS **`10.44 -> 6.98 GiB` (`-33.1%`**; vs `v22` **`-53.3%`**).
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells / `31.98M` edges): wall **`370.41 s -> 325.66 s` (`5.43 min`)** (`-12.1%`; vs `v22` **`3.03x`**), peak RSS **`41.81 -> 26.37 GiB` (`-15.44 GiB / -36.9%`**; vs `v22` **`-54.2%`**).
  - **`chinasea_1km_n2048_l2`** (`5.90M` China Sea cells): wall **`921.45 s -> 624.87 s` (`10.41 min`)** (**`-32.2%` / `-296.58 s`** vs `v25`; **`2.67x` / `-62.5%`** vs `v23` `1,668.14 s`), `initial_geometry_certificate` `29.93 -> 2.97 s` (`10.1x`), `elastic_level` certification `83.55 -> 5.60 s` (`14.9x`), `final_geometry_certificate` `17.14 -> 2.10 s` (`8.1x`), `post_epoch_dual_repair` `174.06 -> 130.23 s`, `elastic_component_epochs` `589.44 -> 358.99 s` (`-39.1%`), `certified_construction` `738.67 -> 456.05 s` (`-38.3%`), peak RSS **`30.78 -> 24.09 GiB` (`-21.7%`)**.
- **`global_sc_1km_n2048_l2` (new 42.28M-cell global variable-resolution milestone)**: `NXP=2048 + L2` (`mother_subdivision=8192`, `built=1,821,392 / 1,342,177,280` = **`0.136%`**), delivered **`42,283,520` MPAS cells / `126,850,554` edges** (global `L0` `41,905,198` cells mean `12.16 km²`, `L1` `84,058` cells, `L2` South China `294,264` cells mean `0.741 km²`, edge length `0.207 / 2.147 / 3.036 km`) in **`1,041.91 s` (`17.37 min`)** at peak RSS **`104.28 GiB` (`109,347,420 KiB`**, ~`2.47 KiB/cell`); `quality_main` **`verdict=pass`** (`non_pass=[]`, `aspect=3.9261`, `cv=0.3499`, `adj=1.8919`, `tw=0`, `cell_area_cv=0.1590`, `max within-level CV=0.134`), zero geometry/Delaunay/Voronoi/physical/balance/remap residuals, `dcEdge_le0=dvEdge_le0=areaCell_le0=0`.

## 16. Chunked MPAS/Gridfile NetCDF Writes, Parallel `graph.info` & Owned Subsetting (`v27` on `7920ts`)

Eliminated multi-gigabyte whole-matrix flattening buffers in NetCDF delivery/gridfile writes, parallelized METIS `graph.info` formatting, eliminated redundant source-gridfile reads in `write_final_mpas`, and added field-by-field owned MPAS subsetting (`earthmesh_delivery`):
- **`mesh_conversion_support/{mod,netcdf_rows}.rs` & `mpas_full_writer.rs`**: Parallelized `f64_matrix_width`, `matrix_width`, `rows_from_flat_i32`, `one_to_n_i32`, `usize_values_to_i32`, `boundary_vertex`, and `write_mpas_ocean_quality_fields`; switched `write_i32_matrix_rows`, `write_i32_pair_rows`, `write_f64_matrix_rows`, `write_one_to_n_i32_chunked`, `write_scaled_f64_1d`, and `write_scaled_f64_matrix_rows` to reusable `262,144`-row chunked NetCDF hyperslab writes (replacing `>20 GiB` temporary `weightsOnEdge` / `edgesOnEdge` flat copies with `<= 40 MiB` buffers).
- **`mpas_graph_info_writer.rs`**: Parallelized validation, `interior_edges` counting, and `65,536`-cell chunk ASCII formatting via `push_width10_i32` (`8 MiB` `BufWriter`, writing 42.28M cells in **`2.76 s`**), byte-exact against `write!("{:10}")`.
- **`unstructured_mesh_io/{read,write}.rs`**: Parallelized `m_points`/`w_points`/`m_to_w`/`w_to_m` assembly in `read_unstructured_mesh_netcdf` with immediate drops, and chunked `GLON*/GLAT*/itab_*` NetCDF writes in `write_unstructured_mesh_netcdf_with_metadata`.
- **`mpas_subset.rs` & `mpas_gridfile_writers.rs`**: Parallelized `subset_mpas_mesh_in_cell_order` and added `subset_mpas_mesh_in_cell_order_owned` (dropping each `MpasMesh` vector immediately after subsetting); added `unstructured_mesh_from_gridfile_points` in `write_final_mpas` to reuse the already-loaded `GridfileMeshPoints` instead of reopening and re-reading the NetCDF gridfile a second time, plus `EARTHMESH_CMRC_TIMING=1` instrumentation (`mpas_read_and_validate`, `mpas_build_full`, `mpas_subset`, `mpas_write_netcdf`, `mpas_write_graph_info`).

Verified on `7920ts` (`v27_mpas_delivery_accel`, `RAYON_NUM_THREADS=32`, `rc=0`, zero balance/physical/remap residuals) alongside **`v26` CI green** (`CI` `13m11s` `✓`, `Python release artifacts` `15m3s` `✓`):
- **Bit-exact parity (`0.000e+00`) across all 5 cases**: `mpas_metrics.json` matches `v26` identically on all 5 cases, and `quality_main`/`quality_parent` all report **`verdict=pass`** (`int_diffs=[]`, `max_rel_vs_v26=0.000e+00`):
  - **`southchina_1km_n1024_l3`**: `87.54 s` (`v26` `87.33 s`), peak RSS **`3.88 GiB`** (`mpas_*` total `1.72 s`).
  - **`global_prd_1km_n512_l4`**: `122.57 s` (`v26` `122.84 s`), peak RSS **`6.99 GiB`** (`mpas_write_graph_info=0.14 s`).
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells / `31.98M` edges): **`325.66 s -> 305.94 s` (`5.10 min`, `-6.1%`)**, peak RSS **`26.37 -> 23.46 GiB` (`-2.91 GiB / -11.0%` vs `v26`, `-59.2%` vs `v22` `57.54 GiB`)** (`mpas_read=15.32 s`, `mpas_build=33.24 s`, `mpas_write_nc=56.59 s`, `graph.info=0.52 s`).
  - **`chinasea_1km_n2048_l2`** (`5.90M` China Sea cells): **`624.87 s -> 611.25 s` (`10.19 min`)**, peak RSS **`24.09 -> 20.65 GiB` (`-3.44 GiB / -14.3%`)** (`mpas_read=16.99 s`, `mpas_build=15.27 s`, `mpas_subset=8.05 s`, `mpas_write_nc=26.39 s`, `graph.info=0.27 s`).
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells / `126.85M` edges): `1,054.10 s` (`17.57 min`, vs `v26` `1,041.91 s`), peak RSS **`104.28 -> 92.99 GiB` (`-11.29 GiB / -10.8%`, `97,506,684 KiB`, ~`2.20 KiB/cell`)** (`mpas_read=62.39 s`, `mpas_build=133.01 s`, `mpas_write_nc=315.37 s`, `graph.info=2.76 s`).

## 17. `NC_NOFILL`, Admitted `GridfileMeshPoints` Reuse, Parallel `mpas_build` & Real-Coastline `MPAS-Ocean` (`v28` on `7920ts`)

Eliminated redundant source-gridfile NetCDF reads and closed-sphere topology re-validation in final MPAS delivery, enabled `NC_NOFILL` on full-write NetCDF variables, parallelized remaining `mpas_build` array conversions, and added a real USGS coastline `MPAS-Ocean` benchmark:
- **`earthmesh_mesh/src/coordinates/mod.rs` & `earthmesh_delivery/src/`**: Parallelized `lonlat_points_to_unit_xyz`, `mesh_connectivity.rs` (`cells_on_triangle_one_based_from_mesh`, `triangles_on_cell_one_based_from_mesh`, `n_edges_on_cell_usize_from_mesh`), `primitives.rs` (`lonlat_degrees_from_points`, `split_cartesian_components`, `scale_cartesian_points_by_earth_radius`, `usize_values_to_i32`), `mpas_netcdf_rows/coordinates.rs` (`mpas_lat_lon_radians`), and `full.rs` degree/open-weight slices; eliminated duplicate `get_edge_from_unstructured_mesh` re-extraction in `mpas_unstructured_mesh_builders/full.rs` by invoking `triangle_neighbors_from_cell_membership_one_based` and `get_edge_production_one_based` directly, plus `mpas_build_*` `EARTHMESH_CMRC_TIMING=1` sub-phase logs.
- **`netcdf_rows.rs`, `mesh_conversion_support/mod.rs`, `mpas_full_writer.rs` & `unstructured_mesh_io/write.rs`**: Added `enable_nofill` (`unsafe { var.set_nofill() }` when non-empty) across all full-write 1D/2D NetCDF variables before writing hyperslabs.
- **`earthmesh_cli/src/{project_quality.rs, refine_pipeline/{final_delivery,model_delivery}.rs}` & `mpas_gridfile_writers.rs`**: Added `admit_staged_final_gridfile_with_points`, `write_mpas_from_admitted_gridfile`, and `write_mpas_from_admitted_gridfile_with_parent` so `write_final_mpas` reuses the already-read `GridfileMeshPoints` and skips redundant closed-sphere `validate_final_mpas_topology` when `final_admission` has verified `euler=2`, `boundary_edge_count=0`, `components=1`, and zero topology failures.

Verified on `7920ts` (`v28_nofill_and_ocean`, `RAYON_NUM_THREADS=32`, all 6 cases `rc=0`) alongside **`v27` CI green** (`f2456b1a`, `CI` `13m22s` `✓`, `Python release artifacts` `14m26s` `✓`):
- **Bit-exact parity (`0.000e+00`) across all 5 baseline cases**: `mpas_metrics.json` matches `v27` identically on all 5 cases, and `quality_main`/`quality_parent`/`final_quality` all report **`verdict=pass`** (`int_diffs=[]`, `max_rel_vs_v27=0.000e+00`, zero geometry/topology/metric residuals):
  - **`southchina_1km_n1024_l3`**: `92.45 s` (`wall_ms=92445`, peak RSS `3.90 GiB`, `mpas_build=0.39 s`, `mpas_write_nc=0.77 s`).
  - **`global_prd_1km_n512_l4`**: `122.84 -> 122.57 ->` **`120.92 s`**, peak RSS **`6.97 GiB`** (`mpas_read_and_validate` **`3.50 s -> 0.041 s`**, `mpas_build` **`8.12 s -> 6.59 s`**, `-18.8%`).
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells / `31.98M` edges): **`305.94 s -> 300.62 s`** (`5.01 min`), peak RSS **`23.46 -> 23.34 GiB`** (`mpas_read_and_validate` **`15.32 s -> 0.175 s`**, `mpas_build` **`33.24 s -> 27.12 s`**, `-18.4%`).
  - **`chinasea_1km_n2048_l2`** (`5.90M` China Sea cells): `734.96 s`, peak RSS `21.14 GiB` (`mpas_build` **`15.27 s -> 11.49 s`**, `-24.8%`; `mpas_subset=8.23 s`).
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells / `126.85M` edges): **`1,054.10 s -> 924.97 s` (`15.42 min`, `-129.13 s / -12.3%`)**, peak RSS **`92.99 -> 90.78 GiB` (`95,192,448 KiB`)** (`mpas_read_and_validate` **`62.39 s -> 1.25 s`**, `-98.0%`; `mpas_build_full` **`133.01 s -> 106.87 s`**, `-19.7%`; `mpas_write_netcdf` **`315.37 s -> 282.42 s`**, `-10.4%`; `graph.info=2.22 s`).
- **New real-coastline `MPAS-Ocean` benchmark (`global_ocean_sc_n512_l2`, `oceanmesh`/`hex` + `landtype_usgs_update.nc`, `isolated_ocean=.TRUE.`, `output_format='MPAS-Ocean'`)**:
  - Finished with `rc=0`, **`verdict=pass`** in **`148.13 s`** (`wall_ms=148125`) at peak RSS **`7.51 GiB`** (`7,878,744 KiB`), delivering **`1,865,494` ocean cells** (`222` pentagons, `1,865,058` hexagons, `214` heptagons) / **`5,633,217` edges** / `1` connected ocean component (`73,478` coastline boundary edges across `1,134` loops, `euler=-1132`).
  - Zero geometry/topology residuals (`zero_area=negative_area=non_finite=self_intersection=invalid_polygon=0`), `min_angle_deg=98.21°`, `max_angle_deg=141.78°`, `max_adjacent_resolution_ratio=1.8460`, `compactness_mean=0.9046`; `MPAS-Ocean` metric ranges in physical metres/m²: `dcEdge=2,503.44 / 15,199.54 / 17,976.05 m`, `dvEdge=1,182.85 / 8,917.87 / 11,815.27 m`, `areaCell=9.20e6–2.35e8 m²`, `le0=0`.

## 18. `CompactMpasMesh` Streaming Delivery, Parallel Ocean/Landtype Carving & 1 km Real-Coastline `MPAS-Ocean` (`v29` on `7920ts`)

Implemented both `v29` bit-exact acceleration tracks without adding any external dependency:
- **Mainline A — Ocean/Landtype Carving & `domain_export_and_audit` Acceleration**:
  - **`earthmesh_mesh/src/mask_postproc_components/mod.rs` & `mask_postproc_final_data/mod.rs`**: Replaced `BTreeMap` in `retain_largest_component_pass_one_based` with dense `vec![usize::MAX; ...]`, replaced per-cell `BTreeMap` in `edge_neighbors_into_one_based` with a stack-buffered `[(usize, u8); 32]` accumulator, replaced `BTreeSet` fan checks in `split_non_manifold_vertex_fans_one_based` with allocation-free `cells_share_edge` + parallel `vertex_has_multiple_fans` discovery feeding an ascending `BTreeSet::pop_first` worklist, and switched `vertex_neighbors_final` copy to `std::mem::take`.
  - **`earthmesh_inputs/.../landtype.rs` & `earthmesh_delivery/.../primitives.rs`**: Parallelized `sample_landtype_values_for_points_one_based` finiteness validation + `whole_variable` sampling loop and `m_to_w_as_usize_rows` / `i32_rows_as_usize` / `i32_counts_as_usize` / `lonlat_*` / `rows_to_triangle_connectivity` / `usize_rows_to_i32`.
  - **`earthmesh_delivery/.../unstructured_mesh_support/topology.rs`, `mpas_gridfile_writers.rs`, `earthmesh_cli/.../{landtype,certified_pipeline}.rs`**: Parallelized `check_unstructured_mesh_topology` reciprocity scans and consolidated 4 topology passes into single `audit_topology_summary(&input)`; exposed `unstructured_mesh_from_gridfile_points_borrowed` to eliminate duplicate NetCDF reads in `publish_certified_domain` (`domain_export_and_audit`); reused `quality_report.topology.connected_component_count` and `quality_report.topology_issues` instead of recomputing them; added `landtype_*` timing instrumentation.
- **Mainline B — `CompactMpasMesh` Fixed-Width Contiguous Arrays & Owned Streaming NetCDF Delivery**:
  - **`earthmesh_mesh/src/edge_weights/mod.rs` & `lib.rs`**: Shared `compute_edge_weights_kernel` and added `FixedWeightsOnEdgeOutput` + `set_weights_on_edge_fixed_one_based` (`Vec<[f64; 20]>`, `Vec<[i32; 20]>`, zero per-edge heap allocations).
  - **`earthmesh_delivery/src/` (`mpas_mesh_types`, `mpas_netcdf_rows/`, `mpas_unstructured_mesh_builders/`, `mpas_subset`, `mesh_conversion_support/netcdf_rows`, `mpas_full_writer`, `mpas_graph_info_writer`, `mpas_gridfile_writers`)**: Introduced `CompactMpasMesh` (`[i32; 10]`, `[i32; 3]`, `[f64; 3]`, `[i32; 20]`, `[f64; 20]`), zero-copy `write_i32_fixed_rows`/`write_f64_fixed_rows` (`as_flattened()` + `NC_NOFILL`), owned subsetting `subset_compact_mpas_mesh_in_cell_order_owned`, field-by-field freeing `write_compact_mpas_mesh_netcdf_owned` / `write_compact_mpas_ocean_mesh_netcdf_owned`, and shared generic `write_mpas_graph_info_impl`. Verified bit-exact equality against reference `MpasMesh` (`compact_mpas_build_subset_and_write_match_reference_bit_for_bit`).

Verified on `7920ts` (`v29_compact_mpas_and_ocean_1km`, `RAYON_NUM_THREADS=32`, all 7 cases `rc=0`) alongside **`v28` CI green** (`f2a18cef`, `CI` `13m54s` `✓`, `Python release artifacts` `9m45s` `✓`):
- **Bit-exact parity (`0.000e+00`) across all 6 baseline cases vs `v28`**: `quality_summary.json` (`int_diffs=[]`, `max_rel_vs_v28=0.000e+00`) and `mpas_metrics.json` match `v28` identically, all report **`verdict=pass`** with zero residuals:
  - **`southchina_1km_n1024_l3`**: `92.78 s` (`domain_export_and_audit` **`5.19 s -> 0.90 s`, `5.79x`**; `model_delivery` `2.06 s -> 1.31 s`), peak RSS **`3.90 GiB`**.
  - **`global_prd_1km_n512_l4`**: `128.36 s` (`domain_export` `1.37 s -> 1.00 s`, `mpas_build_pack` `2.40 s -> 1.37 s`), peak RSS **`6.95 GiB`**.
  - **`global_ocean_sc_n512_l2`** (`1.87M` ocean cells / `5.63M` edges): **`148.13 s -> 98.42 s` (`-33.6%`)**, `domain_export_and_audit` **`71.67 s -> 20.46 s` (`3.50x` / `-71.5%`)** (`landtype_*` total `9.50 s`), peak RSS **`7.51 -> 7.10 GiB`**.
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells / `31.98M` edges): `312.32 s` (`mpas_build_pack` `9.24 s -> 5.37 s`, `-41.9%`), peak RSS **`23.34 -> 23.04 GiB`**.
  - **`chinasea_1km_n2048_l2`** (`5.90M` cells): **`734.96 s -> 646.74 s` (`-12.0%`)**, `domain_export_and_audit` **`163.37 s -> 31.18 s` (`5.24x`)**, `mpas_subset` **`8.23 s -> 5.31 s`**, peak RSS `23.45 GiB`.
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells / `126.85M` edges): `930.61 s` (`15.51 min`), **`mpas_build_pack` `34.66 s -> 22.36 s` (`-35.5%`)**, `mpas_build_full` **`106.87 s -> 97.39 s`**, `model_delivery` **`420.75 s -> 398.86 s`**, peak RSS **`90.78 -> 86.12 GiB` (`-4.66 GiB / -5.1%` vs `v28`, `-18.16 GiB / -17.4%` vs `v26` `104.28 GiB`, ~`2.04 KiB/cell`)**.
- **New 1 km localized real-coastline `MPAS-Ocean` benchmark (`global_ocean_sc_n1024_l3`, `NXP=1024+L3` global ~7 km + South China ~0.87 km)**:
  - Finished with `rc=0`, **`verdict=pass`** in **`365.10 s` (`6.08 min`)** at peak RSS **`27.48 GiB`** (`28,814,760 KiB`), delivering **`7,491,767` ocean cells** (`737` pentagons, `7,490,306` hexagons, `724` heptagons) / **`15,070,486` vertices** / **`22,564,708` edges** in **`1` connected ocean component** (`178,827` coastline edges across `2,459` loops, `euler=-2457`).
  - Zero geometry/topology residuals (`zero_area=negative_area=non_finite=self_intersection=invalid_polygon=0`, `aspect=3.7303`, `cv=0.3496`, `adj=1.9455`, `tw=0`, `min_angle_deg=98.20°`, `max_angle_deg=141.80°`, `compactness_mean=0.9046`); `MPAS-Ocean` metric ranges in physical metres/m²: `dcEdge=591.43 / 7,597.16 / 9,207.24 m`, `dvEdge=215.10 / 4,456.75 / 6,055.90 m`, `areaCell=5.63e5–5.87e7 m²` (`0.563–58.70 km²`), `le0=0` (`domain_export=71.48 s`, `final_admission=13.39 s`, `model_delivery=109.63 s`).

## 19. Direct Closed-Sphere Dual Builder, Per-Phase RSS Telemetry & 29.83M-Cell Real-Coastline `MPAS-Ocean` (`v30` on `7920ts`)

Implemented Mainline A + Mainline B in `v30`:
- **Per-phase Linux `/proc/self/status` `VmRSS`/`VmHWM` telemetry (`EARTHMESH_CMRC_TIMING=1`)**:
  - Added `format_cmrc_memory_suffix()` in `earthmesh_refine_certified::construction` and `earthmesh_delivery::format_cmrc_memory_suffix()` in `earthmesh_delivery`, appending `rss_mib=... hwm_mib=...` to every `cmrc_timing` line across `construction/mod.rs`, `coarsen/scheduler.rs`, `final_delivery.rs`, `landtype.rs`, `mpas_gridfile_writers.rs`, and `mpas_unstructured_mesh_builders/full.rs` (unit-tested in `parses_linux_proc_status_memory_fields`).
- **Direct closed-sphere dual builder (`build_certified_cmrc_gridfile_direct`)**:
  - In `rust/earthmesh_cli/src/refine_pipeline/certified_pipeline.rs`, added `build_certified_cmrc_gridfile_direct` + `same_unit_direction` for closed-sphere meshes with `active_vertex_slots().count() + 1 > 100_000`, building `UnstructuredMesh` (`m_points`, `w_points`, `m_to_w`, `w_to_m`, `n_w_to_m`) directly in parallel from `final_mesh.primal()` without allocating throwaway intermediate `TriangularMesh` or `VoronoiGridState` structures. Preserves bit-for-bit equality with `to_triangular_mesh -> spherical_voronoi_state -> build_certified_cmrc_gridfile` (verified in unit test `direct_closed_builder_matches_voronoi_state_builder_bit_for_bit`).
- **Parent lineage reuse, verified selected-topology fast path & parallel quality inputs**:
  - `rust/earthmesh_delivery/src/gridfile_lineage.rs`: Added `verify_whole_cell_lineage_with_parent` reusing an already-loaded parent `GridfileMeshPoints`.
  - `rust/earthmesh_delivery/src/mpas_gridfile_writers.rs` & `rust/earthmesh_cli/src/refine_pipeline/model_delivery.rs`: Added `write_mpas_from_admitted_gridfile_with_parent_verified`, reusing parent points during lineage verification and replacing duplicate `validate_final_mpas_topology` when `final_admission` has verified manifold open topology and Euler consistency.
  - `rust/earthmesh_delivery/src/gridfile_quality_input.rs`: Parallelized `quality_input_from_gridfile`, `quality_input_from_gridfile_hex`, `quality_input_from_gridfile_hex_native`, `hex_quality_cells_from_gridfile`, and `tri_quality_cells_from_gridfile` via Rayon, and factored `authoritative_w_corners_unchecked` out of the per-row shape check.

Verified on `7920ts` (`v30_direct_dual_and_ocean_30m`, `RAYON_NUM_THREADS=32`, all 8 cases `rc=0`) alongside **`v29` CI green** (`7e0270f3`, `CI` `14m35s` `✓`, `Python release artifacts` `8m20s` `✓`):
- **Bit-exact parity (`0.000e+00`) across all 7 baseline cases vs `v29`**: `quality_summary.json` (only `.mesh_name` workdir path differs; `max_rel=0.000e+00`) and `mpas_metrics.json` (`int_diffs=[]`, `max_rel=0.000e+00`) match `v29` identically, all reporting **`verdict=pass`**:
  - **`southchina_1km_n1024_l3`**: `92.78 -> 89.01 s`, peak RSS `3.90 -> 3.91 GiB`.
  - **`global_prd_1km_n512_l4`** (`2.64M` cells): **`128.36 -> 105.21 s` (`-18.0%`)**, peak RSS **`6.95 -> 5.33 GiB` (`-23.4%`)** (`final_certification_and_dual` **`9.37 -> 1.02 s`**).
  - **`global_ocean_sc_n512_l2`** (`1.87M` ocean cells): **`98.42 -> 92.57 s` (`-5.9%`)**, peak RSS **`7.10 -> 6.92 GiB`**.
  - **`global_ocean_sc_n1024_l3`** (`7.49M` ocean cells): **`365.10 -> 338.54 s` (`-7.3%`)**, peak RSS **`27.48 -> 26.54 GiB`** (`final_certification_and_dual` **`36.51 -> 3.80 s` (`9.6x`)**; `mpas_read_and_validate` **`27.21 -> 17.20 s` (`-36.8%`)**).
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells / `31.98M` edges): **`312.32 -> 284.22 s` (`-9.0%`)**, peak RSS **`23.04 -> 19.87 GiB` (`-13.8%`)** (`final_certification_and_dual` **`37.01 -> 3.96 s` (`9.3x`)**).
  - **`chinasea_1km_n2048_l2`** (`5.90M` cells): `646.74 -> 649.78 s`, peak RSS `23.45 -> 23.34 GiB`.
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells / `126.85M` edges): **`930.61 -> 791.95 s` (`13.20 min`, `-14.9%`)**, peak RSS **`86.12 -> 77.81 GiB` (`-8.30 GiB / -9.6%`, `81,592,536 KiB`, ~`1.84 KiB/cell`; `-25.4%` vs `v26` `104.28 GiB`)**; **`final_certification_and_dual` `145.29 -> 14.44 s` (`10.1x`)**, keeping upstream peak RSS through construction, dual build, and gridfile export capped at **`19.20 GiB`** (pinpointing the true remaining peak at `77.81 GiB` inside `mpas_build_weights` -> `mpas_build_pack`).
- **New 29.83M-cell real-coastline `MPAS-Ocean` benchmark (`global_ocean_sc_n2048_l2`, `NXP=2048+L2` global ~3.5 km ocean + South China ~0.87 km real USGS coastlines, `isolated_ocean=.TRUE.`, `output_format='MPAS-Ocean'`)**:
  - Finished with `rc=0`, **`verdict=pass`** in **`992.99 s` (`16.55 min`)** at peak RSS **`103.63 GiB`** (`108,663,124 KiB`, peaking during `mpas_subset`), compressing `1,342,177,280` initial uniform faces (`15.87x`) into a `42,283,520`-cell global parent and carving **`29,832,802` connected ocean cells** (`864` pentagons, `29,831,088` hexagons, `850` heptagons) / **`59,875,263` vertices** / **`89,713,608` edges** (`1` connected ocean component, `430,418` coastline boundary edges across `5,547` loops, `euler=-5545`).
  - Zero geometry/topology residuals (`zero_area=negative_area=non_finite=self_intersection=invalid_polygon=0`, `aspect=3.9261`, `cv=0.3497`, `adj=1.8919`, `tw=0`, `min_angle_deg=98.20°`, `max_angle_deg=141.80°`, `compactness_mean=0.9046`); `MPAS-Ocean` metric ranges in physical metres/m²: `dcEdge=588.72 / 3,800.16 / 4,631.94 m`, `dvEdge=206.67 / 2,229.67 / 2,969.52 m`, `areaCell=544,589.6–14,673,928.4 m²` (`0.545–14.67 km²`), `dcEdge_le0 = dvEdge_le0 = areaCell_le0 = 0`, `dv_over_dc_min=0.2007`.

## 20. Streaming Edge Weights, Early `UnstructuredMesh` Drop & 103.22M-Cell / 309.66M-Edge Global Mesh (`v31` on `7920ts`)

Implemented streaming MPAS edge weights (`weightsOnEdge`, `edgesOnEdge`, `nEdgesOnEdge`, `error_segment`) + owned early `UnstructuredMesh` release in `v31` without altering any delivered value, alongside fixing the two `earthmesh_cli` `scripts/check_architecture.py` violations from `v30`:
- **On-the-fly chunked edge-weight kernel (`earthmesh_mesh/src/edge_weights/mod.rs`, `lib.rs`)**:
  - Factored shared `EdgeWeightsView` trait + `compute_edge_weights_core` and added `compute_compact_edge_weights_row` operating directly on 1-based file-indexed `CompactMpasMesh` arrays (`cells_on_edge`, `vertices_on_edge`, `kite_cells_on_vertex`, `edges_on_vertex`, `area_triangle`, `lat_vertex`, `lon_vertex`, `xyz_vertex`).
- **Removed materialized `weightsOnEdge` / `edgesOnEdge` / `nEdgesOnEdge` & owned `UnstructuredMesh` drop (`earthmesh_delivery/src/`)**:
  - `mpas_mesh_types.rs` & `mpas_netcdf_rows/validation.rs`: Dropped `n_edges_on_edge`, `edges_on_edge`, `weights_on_edge`, and `error_segment` (~`432 B/edge`) from `CompactMpasMesh`, storing compact `kite_cells_on_vertex: Vec<[i32; 3]>` instead.
  - `mpas_unstructured_mesh_builders/{placeholder_rows,full,mod}.rs`: Added `needs_placeholder_normalization`, `normalize_mpas_placeholder_inputs_owned`, `build_compact_mpas_mesh_from_unstructured_one_based_owned`, and `build_compact_mpas_mesh_from_open_parent_one_based_owned` so `UnstructuredMesh` is dropped immediately after `mpas_build_prepare` before building edge/area/pack arrays.
  - `mpas_subset.rs`: Added `SubsetMaps`, `remap_id`, `compute_compact_subset_maps`, and `subset_compact_mpas_mesh_with_maps_owned` so subsetted `MPAS` / `MPAS-Ocean` deliveries stream edge weights via original-edge mapping without materializing full weight matrices.
  - `mesh_conversion_support/{mod,netcdf_rows}.rs` & `mpas_full_writer.rs` & `mpas_gridfile_writers.rs`: Split compact NetCDF writing into `begin_compact_mpas_netcdf_file` + `stream_compact_edge_weights_to_netcdf` (`262,144` rows/chunk, logging `mpas_stream_weights`) + `finish_compact_mpas_netcdf_file_owned`, chunked `write_i32_1d`/`write_f64_1d` at `262,144` rows to avoid `> 2 GiB` single NetCDF-4 writes above 250M edges, and wired both global and subsetted paths in `write_final_mpas`.
- **Architecture boundary cleanup (`v30` CI follow-up)**:
  - Exposed `earthmesh_delivery::format_cmrc_memory_suffix` as `pub` in `rust/earthmesh_delivery/src/lib.rs` and switched `rust/earthmesh_cli/src/refine_pipeline/final_delivery.rs` and `rust/earthmesh_cli/src/regional_gridfile_writers/landtype.rs` to call `earthmesh_delivery::format_cmrc_memory_suffix()` so `python3 scripts/check_architecture.py` passes cleanly.

Verified on `7920ts` (`v31_streaming_weights_and_100m`, `RAYON_NUM_THREADS=32`, all 9 cases `rc=0`) and locally (`check_architecture.py`, `cargo fmt`, `cargo clippy -- -D warnings`, `earthmesh_delivery` 62 passed, `mpas_final_delivery` 16 passed):
- **Bit-exact parity (`0.000e+00`) across all 8 baseline cases vs `v30`**: `quality_summary.json` (ignoring `.mesh_name` workdir path), `mpas_metrics.json`, and `certified_certificate.json` match `v30` identically with zero differences and `verdict=pass`, while slashing peak RSS by **42.9%–55.0%** on every global run:
  - **`southchina_1km_n1024_l3`** (`192,867` cells): `89.01 -> 87.18 s`, peak RSS `3.91 -> 3.90 GiB`.
  - **`global_prd_1km_n512_l4`** (`2.64M` cells): `105.21 -> 103.69 s`, peak RSS **`5.33 -> 3.72 GiB` (`-30.2%`)**.
  - **`global_ocean_sc_n512_l2`** (`1.87M` ocean cells): **`92.57 -> 75.91 s` (`-18.0%`)**, peak RSS **`6.92 -> 3.11 GiB` (`-55.0%`)**.
  - **`global_ocean_sc_n1024_l3`** (`7.49M` ocean cells): **`338.54 -> 296.66 s` (`-12.4%`)**, peak RSS **`26.54 -> 12.03 GiB` (`-54.7%`)**.
  - **`global_sc_1km_n1024_l3`** (`10.66M` cells): **`284.22 -> 244.56 s` (`-14.0%`)**, peak RSS **`19.87 -> 11.25 GiB` (`-43.4%`)**.
  - **`chinasea_1km_n2048_l2`** (`5.90M` cells): **`649.78 -> 571.71 s` (`-12.0%`)**, peak RSS **`23.34 -> 20.26 GiB` (`-13.2%`)**.
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells / `126.85M` edges): **`791.95 -> 736.91 s` (`12.28 min`, `-6.9%`)**, peak RSS **`77.81 -> 44.43 GiB` (`-42.9%`, `46,588,544 KiB`, ~`1.10 KiB/cell`; `-57.4%` vs `v26` `104.28 GiB`)**; `mpas_stream_weights=19.63 s` with zero RSS increase.
  - **`global_ocean_sc_n2048_l2`** (`29.83M` ocean cells / `89.71M` edges): `992.99 -> 1,095.27 s` (`18.25 min`), peak RSS **`103.63 -> 48.44 GiB` (`-53.3%`, `50,794,216 KiB`)**; `mpas_stream_weights=21.77 s`, `mpas_write_netcdf=315.39 s`.
- **New 103.22M-cell / 309.66M-edge global-to-550m benchmark (`global_sc_550m_n3200_l2`, `NXP=3200+L2`)**:
  - Finished with `rc=0`, **`verdict=pass`** in **`2,285.94 s` (`38.10 min`)** at peak RSS **`107.68 GiB`** (`112,905,748 KiB`, `hwm_mib=110259.5`, ~`1.09 KiB/cell` on `750 GiB` host), compressing **`3,276,800,000`** initial mother triangles (`15.87x`) into **`103,221,528` cells** (`0: 102,307,536`, `1: 202,101`, `2: 711,891`) / `206,443,052` faces / **`309,664,578` edges**.
  - Zero geometry/topology/contract violations across all 27 gates (`delaunay_violations=0`, `voronoi_invalid_cells=0`, `euler=2`, `min_angle_deg=98.20°`, `aspect_ratio_max=3.8955`, `cell_edge_length_cv_max=0.3496`, `max_adjacent_resolution_ratio=1.9855`, `tw=0`, `isolated=0`; primal angles `38.20°–81.80°`), and `mpas_metrics.json` confirms `dcEdge=5.87e-5–4.90e-4`, `dvEdge=2.18e-5–3.05e-4`, `dv_over_dc_min=0.188282`, `areaCell=5.36e-9–1.48e-7`, `le0=0` (`certified_construction=416.91 s` / HWM `44.47 GiB`, `final_admission=215.03 s`, `mpas_build_full=184.75 s`, `mpas_stream_weights=54.41 s` with 0 RSS growth, `mpas_write_graph_info=4.92 s`, `mpas_write_netcdf=855.94 s`, `model_delivery=1,103.71 s`).

---

## 21. Streaming Quality Audit, Bucketed Edge Topology, Larger NetCDF Write Chunks & 72.83M-Cell Real-Coastline MPAS-Ocean (`v32` on `7920ts`)

Eliminated the `final_admission` `+56 GiB` memory spike and widened NetCDF write chunks without altering any delivered mesh geometry or topology (`v31` committed as `fe985638` and CI double-green):
- **Streaming `earthmesh_quality` & `24 B` bucketed edge topology (`rust/earthmesh_quality/src/{lib.rs,topology.rs}`)**:
  - Replaced full-metric `Vec<f64>` allocations with online Chan `Stat5Accumulator` parallel chunked reduction (`QUALITY_CELL_CHUNK = 4096`), compact `cell_scales: Vec<f64>` (`NaN` sentinel), single-pass edge-length reuse, and `interior_angle_stats`.
  - Shrunk `EdgeEntry` from `48 B` to `24 B` (`u32` fields + `count_and_dir`) with `overflow_cells: Vec<u32>`, switched `CompactEdgeTable::build` from global `par_sort_unstable` to `v0`-bucketed counting sort, shrunk `connected_component_count_from_edges` DSU `parent` to `Vec<u32>`, and compacted `non_manifold_vertex_fans_from_edges` via early buffer drops + `inc_cells: Vec<u32>`.
- **Bucketed `gridfile_quality_input` & direct `final_mesh_contract` (`rust/earthmesh_delivery/src/gridfile_quality_input.rs`, `rust/earthmesh_cli/src/project_quality.rs`)**:
  - Added `v0`-bucketed `derive_shared_edge_neighbors_bucketed` and refactored `final_mesh_contract` via generic `verify_unique_cell_footprints` collecting `Result<Vec<(u64, u32)>, String>` directly.
- **64 MiB NetCDF write chunks, `2M`-row weight streaming & parallel in-place scaling (`rust/earthmesh_delivery/src/{mesh_conversion_support/,mpas_full_writer.rs}`)**:
  - Raised `NETCDF_WRITE_1D_CHUNK_ROWS = 8_388_608` (`NETCDF_TARGET_CHUNK_BYTES = 64 MiB`), `MPAS_WEIGHT_STREAM_CHUNK_ROWS = 2_097_152`, wrote contiguous `Vec<u8>` `n_edges_on_edge` in one pass after the edge-weight streaming loop, parallelized in-place f64 scaling (`put_existing_scaled_f64_1d_owned`, `put_existing_scaled_f64_fixed_rows_owned`), and moved `write_mpas_ocean_quality_fields_slices_impl` prior to scaling `dvEdge`/`dcEdge`.

Verified locally (`check_architecture.py` ✓, `cargo fmt` ✓, `cargo clippy -- -D warnings` ✓, `earthmesh_quality` 94 passed, `earthmesh_delivery` 62 passed, `earthmesh_cli` 31 passed) and across all 10 cases on `7920ts` (`v32_quality_mem_and_ocean_73m`, `RAYON_NUM_THREADS=32`, all `10/10` `rc=0`, `run_suite.exit=0`):
- **Strict 9-case parity vs `v31`**:
  - `mpas_metrics.json` & `certified_certificate.json`: **0 diffs (`0.000e+00`)** across all 9 baseline cases.
  - `quality_summary.json` (ignoring `.mesh_name`): **0 diffs** on all integers, booleans, verdicts, gate statuses, topology counts, and `min`/`max` fields; parallel Chan `Stat5Accumulator` reduction introduces only normal IEEE-754 summation-order drift on `mean`/`std`/`cv` (`max_rel <= 8.394e-13` on 8 cases, `1.274e-12` on `global_sc_1km_n2048_l2` `angle_deviation_deg.cv`; `max_abs <= 2.728e-11` on `O(100)` `cell_area.mean`).
- **Baseline 9-case wall time / peak RSS / HWM (`v31 -> v32`)**:
  - **`southchina_1km_n1024_l3`**: `87.18 -> 87.91 s`, peak RSS `3.90 -> 3.88 GiB` (`final_admission=0.35 -> 0.27 s`).
  - **`global_prd_1km_n512_l4`**: `103.69 -> 102.74 s`, peak RSS `3.72 -> 3.66 GiB` (`final_admission=4.58 -> 2.96 s`).
  - **`global_ocean_sc_n512_l2`**: **`75.91 -> 72.04 s` (`-5.1%`)**, peak RSS `3.11 -> 3.35 GiB` (`final_admission=3.38 -> 2.15 s`, `mpas_write_netcdf=11.08 -> 9.89 s`).
  - **`global_ocean_sc_n1024_l3`**: **`296.66 -> 266.19 s` (`-10.3%`)**, peak RSS `12.03 -> 11.92 GiB` (`domain_export=62.98 -> 53.52 s`, `final_admission=14.01 -> 8.20 s`, `mpas_write_netcdf=48.53 -> 39.74 s`).
  - **`global_sc_1km_n1024_l3`**: **`244.56 -> 233.15 s` (`-4.7%`)**, peak RSS `11.25 -> 11.13 GiB` (`final_admission`: **`20.33 s @ 11.22 GiB -> 12.21 s @ 7.12 GiB`**, `0` HWM growth above construction).
  - **`chinasea_1km_n2048_l2`**: `571.71 -> 590.57 s`, peak RSS `20.26 -> 20.22 GiB` (`domain_export=31.45 -> 24.85 s`, `final_admission=11.35 -> 6.86 s`).
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells): `736.91 -> 772.19 s`, peak RSS `44.43 -> 44.43 GiB` (`final_admission`: **`80.77 s @ 41.98 GiB -> 50.80 s @ 24.04 GiB`** (`-37.1%` / `-42.7%` HWM); `mpas_stream_weights=19.63 -> 17.65 s`).
  - **`global_ocean_sc_n2048_l2`** (`29.83M` ocean cells): **`1,095.27 -> 863.21 s` (`14.39 min`, `-21.2%`**, beating `v30` `992.99 s` by `-13.1%`!), peak RSS `48.44 -> 47.98 GiB` (`domain_export=296.90 -> 222.61 s`, `final_admission=55.28 -> 36.35 s`, `mpas_stream_weights=21.77 -> 15.57 s`, `mpas_write_netcdf=315.39 -> 201.83 s`).
  - **`global_sc_550m_n3200_l2`** (`103.22M` cells / `309.66M` edges): **`2,285.94 -> 2,184.28 s` (`38.10 -> 36.40 min`, `-4.4%`)**, peak RSS `107.68 -> 107.68 GiB` (`112,910,556 KiB`), **`final_admission` HWM slashed `101.03 -> 58.11 GiB` (`-42.92 GiB / -42.5%`) & time `215.03 -> 142.68 s` (`-33.6%`)**, `domain_export=97.63 -> 64.77 s` (`-33.7%`), `mpas_stream_weights=54.41 -> 48.34 s`, `mpas_write_netcdf=855.94 -> 770.85 s` (`-9.9%`), delivering `135 GiB` `mesh.nc4` + `5.9 GiB` `graph.info`.
- **New 72.83M-cell real-coastline `MPAS-Ocean` benchmark (`global_ocean_sc_n3200_l2`, `NXP=3200+L2`, `isolated_ocean=.TRUE.`, `output_format='MPAS-Ocean'`)**:
  - Finished `rc=0`, **`verdict=pass`** in **`2,126.00 s` (`35.43 min`)** at peak RSS **`112.59 GiB`** (`118,054,888 KiB`), compressing `3,276,800,000` initial mother triangles (`15.87x`) into a `103,221,528`-cell global parent and carving **`72,834,974` single-connected ocean cells** (`1,415` pentagons, `72,832,158` hexagons, `1,401` heptagons) / **`146,039,807` vertices** / **`218,883,558` edges** (`227,368` isolated inland water cells dropped, `0` pinched vertex fans; `8,781` coastline loops / `757,286` boundary edges, `euler=-8779`).
  - Zero geometry/topology/contract violations across all 25 quality gates (`min_angle_deg=98.20°`, `max_angle_deg=141.80°`, `aspect_ratio_max=3.8955`, `cell_edge_length_cv_max=0.3496`, `max_adjacent_resolution_ratio=1.9855`, `transition_continuity_warning_count=0`, `isolated_refined_cell_count=0`, `compactness_mean=0.9046`, closed parent `delaunay_violations=0` & `voronoi_invalid_cells=0`), and `mpas_metrics.json` confirms `dcEdge=373.84 / 2,432.13 / 3,065.17 m`, `dvEdge=138.80 / 1,427.01 / 1,879.71 m`, `dv_over_dc_min=0.194000`, `areaCell=217,707.3–6,010,442.9 m²` (`0.218–6.01 km²`), `dcEdge_le0 = dvEdge_le0 = areaCell_le0 = 0`, delivering **`99 GiB` `mesh.nc4` + `4.2 GiB` `graph.info`** (`104 GiB` total; `certified_construction=416.46 s @ 44.58 GiB`, `domain_export=560.86 s @ 103.25 GiB`, `final_admission=93.88 s @ 103.25 GiB` with `0` HWM growth, `mpas_build_full=168.42 s @ 112.59 GiB`, `mpas_stream_weights=35.62 s`, `mpas_subset=8.94 s`, `mpas_write_graph_info=3.06 s`, `mpas_write_netcdf=476.52 s`, `model_delivery=810.02 s`).

---

## 22. Zero-Copy Delivery Staging, `ext4` Fast NetCDF Close & Async Edge-Weight Streaming (`v33` on `7920ts`)

Identified and removed two filesystem/staging bottlenecks dominating multi-hundred-gigabyte deliveries (`v32` committed as `3687b1fc` and CI double-green):
- **Eliminated `ext4` `auto_da_alloc` synchronous close stall (`rust/earthmesh_delivery/src/netcdf_io/error.rs`)**:
  - Pre-creating an empty inode via `std::fs::File::create` immediately before `netcdf::create` (`NC_CLOBBER` / `O_TRUNC`) triggered Linux `ext4`'s `auto_da_alloc` heuristic, forcing synchronous full-file dirty writeback inside `close()` (`16.856 s -> 0.002 s` on a controlled `4 GiB` probe; `mpas_nc_close` `60.644 s -> 1 ms` on `14 GiB`, and **`1 ms`** on `99–135 GiB`). Gated pre-creation to `#[cfg(windows)]` and added unit test `create_netcdf_creates_new_file_and_roundtrips_variable`.
- **Zero-copy `final_delivery` staging (`rust/earthmesh_cli/src/refine_pipeline/final_delivery.rs`)**:
  - Replaced `fs::copy(source, staged)` with `move_or_copy_staged_artifact` (`fs::rename` with cross-device `fs::copy` fallback) + `delivery_stage_publish` timing, eliminating the `~153 GiB` / `~430 s` post-delivery duplicate copy on 103M (`delivery_stage_publish = 0.232 s`) and `~125 GiB` / `~134 s` copy on 73M ocean (`2.77 s`). Added unit test `move_or_copy_staged_artifact_renames_within_same_filesystem`.
- **Early global attributes & double-buffered async weight streaming (`rust/earthmesh_delivery/src/{mpas_gridfile_context.rs, mpas_full_writer.rs, mpas_gridfile_writers.rs}`)**:
  - Added `write_delivery_provenance_to_open_file` and wrote all 9 MPAS global attributes + provenance in `begin_compact_mpas_netcdf_file` prior to dataset writes (removing the post-close `netcdf::append` reopen), added 2-buffer (`1M`-row) compute/write overlap in `stream_compact_edge_weights_to_netcdf`, and logged `mpas_nc_{coords,ocean_diag,connectivity,metrics,close}` sub-phases.

Verified locally (`cargo fmt` ✓, `check_architecture.py` ✓, `clippy -- -D warnings` ✓, `earthmesh_delivery` 63 passed, `mpas_final_delivery` 16, `mpas_gridfile_context` 10, `project_final_admission` 8, `final_delivery::tests` 1) and across all 10 cases on `7920ts` (`v33_zero_copy_and_fast_nc_close`, `RAYON_NUM_THREADS=32`, all `10/10` `rc=0`, `run_suite.exit=0`):
- **Bit-exact 10-case parity vs `v32`**: **`0` diffs (`0.000e+00`)** across every `mpas_metrics.json`, `certified_certificate.json`, `quality_main/quality_summary.json`, and `quality_parent/quality_summary.json` (ignoring `.mesh_name`) on all 10 cases.
- **10-case wall time / peak RSS / NetCDF speedups (`v32 -> v33`)**:
  - **`southchina_1km_n1024_l3`**: `87.91 -> 86.00 s` (`-2.2%`), peak RSS `3.88 -> 3.85 GiB` (`mpas_write_netcdf=0.21 -> 0.07 s`).
  - **`global_prd_1km_n512_l4`**: `102.74 ->` **`89.28 s` (`-13.1%`)**, peak RSS `3.66 -> 3.72 GiB` (`mpas_write_netcdf=12.04 ->` **`1.05 s`**).
  - **`global_ocean_sc_n512_l2`**: `72.04 ->` **`59.28 s` (`-17.7%`)**, peak RSS `3.35 -> 3.31 GiB` (`mpas_write_netcdf=9.89 ->` **`0.88 s`**).
  - **`global_ocean_sc_n1024_l3`**: `266.19 ->` **`219.08 s` (`-17.7%`)**, peak RSS `11.92 -> 12.20 GiB` (`mpas_write_netcdf=39.74 ->` **`3.64 s`**).
  - **`global_sc_1km_n1024_l3`**: `233.15 ->` **`166.87 s` (`-28.4%`)**, peak RSS `11.13 -> 11.21 GiB` (`mpas_write_netcdf=60.37 ->` **`4.11 s`**, `domain_export=6.04 -> 1.94 s`).
  - **`chinasea_1km_n2048_l2`**: `590.57 ->` **`525.65 s` (`-11.0%`)**, peak RSS `20.22 -> 20.31 GiB` (`mpas_write_netcdf=35.29 ->` **`1.93 s`**).
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells): `772.19 ->` **`404.86 s` (`6.75 min`, `-47.6%`)**, peak RSS `44.43 -> 44.43 GiB` (`domain_export=21.23 -> 6.95 s`, `mpas_write_netcdf=334.14 ->` **`19.18 s` (`17.4x`)**, `model_delivery=428.22 -> 112.39 s`).
  - **`global_ocean_sc_n2048_l2`** (`29.83M` ocean cells): `863.21 ->` **`609.18 s` (`10.15 min`, `-29.4%`)**, peak RSS `47.98 ->` **`47.63 GiB`** (`domain_export=222.61 -> 183.67 s`, `mpas_write_netcdf=201.83 ->` **`15.03 s` (`13.4x`)**, `model_delivery=345.28 -> 155.50 s`, `delivery_stage_publish=0.022 s`).
  - **`global_sc_550m_n3200_l2`** (`103.22M` cells / `309.66M` edges / `135 GiB` `mesh.nc4`): **`2,184.28 -> 1,010.49 s` (`36.40 -> 16.84 min`, `-53.7%` / `2.16x`, `-19.56 min` saved!)**, peak RSS `107.68 -> 108.45 GiB` (`113,717,032 KiB`), `domain_export=64.77 ->` **`17.02 s` (`3.81x`)**, `mpas_stream_weights=48.34 -> 45.76 s`, `mpas_write_netcdf=770.85 ->` **`92.13 s` (`8.37x`, `mpas_nc_close=1 ms`)**, `model_delivery=1,014.30 ->` **`328.30 s` (`3.09x`)**, `delivery_stage_publish=0.232 s`.
  - **`global_ocean_sc_n3200_l2`** (`72.83M` ocean cells / `218.88M` edges / `99 GiB` `mesh.nc4`): **`2,126.00 -> 1,466.82 s` (`35.43 -> 24.45 min`, `-31.0%`, `-10.99 min` saved!)**, peak RSS `112.59 -> 113.48 GiB` (`118,995,100 KiB`), `domain_export=560.86 ->` **`464.20 s`**, `mpas_stream_weights=35.62 -> 34.77 s`, `mpas_write_netcdf=476.52 ->` **`42.44 s` (`11.23x`, `mpas_nc_close=1 ms`)**, `model_delivery=810.02 ->` **`371.01 s`**, `delivery_stage_publish=2.768 s`.

---

## 23. Parallel Ocean Component Retention, Lightweight Domain Audit, O(1) Contiguous Lineage & Zero-HashMap Sphere Assembly (`v34` on `7920ts`)

Eliminated the dominant `v33` bottlenecks in ocean domain export (`domain_export_and_audit`), `mpas_read_and_validate`, and global sphere assembly (`assemble_region_sphere`) with zero change to delivered mesh geometry or topology (`v33` committed as `7e8d7c7a` and CI double-green):
- **Parallel lock-free min-root DSU & single-pass convergence (`rust/earthmesh_mesh/src/mask_postproc_components/mod.rs`)**:
  - Replaced serial BFS in `retain_largest_component_pass_one_based` with parallel lock-free `AtomicU32` min-root Union-Find (preserving the exact smallest-seed-id tie-break and hard-demand reporting) and dropped the redundant second component pass whenever `split_non_manifold_vertex_fans_one_based` removes zero cells (`landtype_components`: **`115.87 -> 2.79 s` (`41.5x`)** on 73M ocean, **`45.70 -> 1.04 s` (`43.9x`)** on 30M ocean).
- **Parallel `mask_postproc` finalization, early frees & single-handle `refine_levels_from_gridfile` (`rust/earthmesh_mesh/src/{mask_postproc_data/mod.rs, mask_postproc_final_data/mod.rs, mask_postproc_reindex/mod.rs}`, `rust/earthmesh_delivery/src/{gridfile_levels.rs, mask_postproc_layout/finalize.rs}`, `rust/earthmesh_cli/src/regional_gridfile_writers/landtype.rs`)**:
  - Switched `refine_levels_from_gridfile` from full `read_gridfile_mesh_points` to single-handle dimension + optional level/lineage reads; added `finalize_mask_postproc_centers_one_based`, fused `extract_and_reindex_unique_vertices_one_based`, in-place parallel vertex reindexing, parallel atomic scatter + ascending-sort `rebuild_final_vertex_neighbors_from_reindexed_centers`, and early drops of `mesh`, `layout`, and temporary buffers in `landtype.rs` (`landtype_finalize`: **`83.98 -> 29.64 s` (`2.83x`)**, HWM **`94.8 -> 71.3 GiB`** on 73M ocean).
- **Derived-neighbor `audit_domain_publication` (`rust/earthmesh_quality/src/{lib.rs, topology.rs}`, `rust/earthmesh_delivery/src/gridfile_quality_input.rs`, `rust/earthmesh_cli/src/refine_pipeline/certified_pipeline.rs`)**:
  - Added `DomainPublicationAudit` / `audit_domain_publication`, `audit_topology_summary_derived_neighbors` / `validate_transition_continuity_from_edges`, and `quality_input_from_gridfile*_without_neighbors`, cutting `publish_certified_domain_gridfile` overhead while keeping full 25-gate `final_admission` independent (`domain_export_and_audit`: **`464.20 -> 232.42 s` (`2.00x`)**, HWM **`103.3 -> 78.6 GiB`** on 73M ocean; **`183.67 -> 93.43 s` (`1.97x`)** on 30M ocean).
- **O(1) contiguous lineage match & verified closed-parent bypass (`rust/earthmesh_delivery/src/{gridfile_lineage.rs, mpas_gridfile_writers.rs}`, `rust/earthmesh_cli/src/refine_pipeline/{final_delivery.rs, model_delivery.rs}`)**:
  - Added O(1) offset lookup in `match_parent_rows` when parent lineages are strictly contiguous and positive (with exact `lineage_site` + level verification and non-contiguous fallback) plus `write_mpas_from_admitted_gridfile_with_verified_parent` skipping redundant `audit_topology_summary` on certified closed parents (`mpas_read_and_validate`: **`116.40 -> 18.37 s` (`6.34x`)** on 73M ocean, **`48.16 -> 7.72 s` (`6.24x`)** on 30M ocean).
- **Zero-allocation `vertex_origin` & zero-`HashMap` `assemble_region_sphere_parallel_base` (`rust/earthmesh_refine_certified/src/{mother_grid/mod.rs, mother_grid/region.rs, coarsen/region_assembly.rs}`)**:
  - Replaced heap `Vec` allocation in `vertex_origin`, hoisted `icosahedron_vertices`, and replaced 103M-entry vertex `HashMap`s with per-face triangular bitmaps + `(face, i)` row-bucketed `partition_point` lookup (`assemble_region_sphere`: **`174.67 -> 70.94 s` (`2.46x`)** on 103M and **`189.96 -> 70.36 s` (`2.70x`)** on 73M ocean; `certified_construction` HWM **`44.6 -> 38.6 GiB`**).

Verified locally and on `7920ts` (`check_architecture.py` ✓, `cargo fmt --all --check` ✓, `clippy -- -D warnings` ✓, `earthmesh_quality` 95 passed, `earthmesh_delivery` 64 passed, `data_preprocess_landtype` 16, `mask_postproc_finalize_pipeline` 5, `mpas_final_delivery` 16, `project_final_admission` 8, `standalone_refine_delivery` 9) and across all 10 cases on `7920ts` (`v34_ocean_and_assembly_accel`, `RAYON_NUM_THREADS=32`, all `10/10` `rc=0`, all `verdict=pass`):
- **Bit-exact 10-case parity vs `v33`**: **`0` diffs (`0.000e+00`)** across every `mpas_metrics.json`, `certified_certificate.json`, `quality_main/quality_summary.json`, `quality_parent/quality_summary.json` (ignoring `.mesh_name`), and `angle_metrics.json` across all 10 cases (`TOTAL_DIFFS=0`).
- **10-case wall time / peak RSS (`v33 -> v34`)**:
  - **`southchina_1km_n1024_l3`**: `86.00 -> 86.25 s` (`+0.3%`), peak RSS `3.85 -> 3.89 GiB` (`4,073,908 KiB`).
  - **`global_prd_1km_n512_l4`**: `89.28 ->` **`87.56 s` (`-1.9%`)**, peak RSS `3.72 ->` **`3.55 GiB`** (`3,722,520 KiB`).
  - **`global_ocean_sc_n512_l2`**: `59.28 ->` **`52.00 s` (`-12.3%`)**, peak RSS `3.31 -> 3.31 GiB` (`3,470,140 KiB`).
  - **`global_ocean_sc_n1024_l3`**: `219.08 ->` **`175.57 s` (`2.93 min`, `-19.9%`)**, peak RSS `12.20 ->` **`12.09 GiB`** (`landtype_components=10.97 -> 0.26 s`, `domain_export=46.95 -> 25.04 s`, `mpas_read_and_validate=12.07 -> 2.10 s`, `model_delivery=39.47 -> 29.58 s`).
  - **`global_sc_1km_n1024_l3`**: `166.87 ->` **`161.11 s` (`-3.5%`)**, peak RSS `11.21 -> 11.33 GiB` (`assemble_region_sphere=16.14 -> 7.56 s`).
  - **`chinasea_1km_n2048_l2`**: `525.65 ->` **`523.12 s` (`-0.5%`)**, peak RSS `20.31 ->` **`20.22 GiB`**.
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells): `404.86 ->` **`367.12 s` (`6.12 min`, `-9.3%`)**, peak RSS `44.43 -> 44.43 GiB` (`assemble_region_sphere=67.59 -> 28.61 s`, `certified_construction=182.59 -> 145.04 s`).
  - **`global_ocean_sc_n2048_l2`** (`29.83M` ocean cells): `609.18 ->` **`423.72 s` (`7.06 min`, `-30.4%`)**, peak RSS `47.63 ->` **`47.52 GiB`** (`assemble_region_sphere=68.84 -> 27.96 s`, `landtype_components=45.70 -> 1.04 s`, `landtype_finalize=33.15 -> 10.70 s`, `domain_export=183.67 ->` **`93.43 s`**, `mpas_read_and_validate=48.16 ->` **`7.72 s`**, `model_delivery=155.50 -> 109.66 s`).
  - **`global_sc_550m_n3200_l2`** (`103.22M` cells / `309.66M` edges / `135 GiB` `mesh.nc4`): **`1,010.49 -> 891.58 s` (`16.84 -> 14.86 min`, `-11.8%`; `2.56x` faster vs `v31` `2,285.94 s`)**, peak RSS `108.45 -> 108.45 GiB` (`113,714,364 KiB`), `assemble_region_sphere=174.67 ->` **`70.94 s` (`2.46x`)**, `certified_construction=422.02 ->` **`314.48 s` (`-25.5%`)** (`HWM 44.6 -> 38.6 GiB`).
  - **`global_ocean_sc_n3200_l2`** (`72.83M` ocean cells / `218.88M` edges / `99 GiB` `mesh.nc4`): **`1,466.82 -> 1,013.20 s` (`24.45 -> 16.89 min`, `-30.9%`, `-7.56 min` saved; `2.10x` faster vs `v32` `2,126.00 s`)**, peak RSS `113.48 -> 121.24 GiB` (`127,127,576 KiB`), `assemble_region_sphere=189.96 ->` **`70.36 s` (`2.70x`)**, `landtype_components=115.87 ->` **`2.79 s` (`41.5x`)**, `landtype_finalize=83.98 ->` **`29.64 s` (`2.83x`, HWM `94.8 -> 71.3 GiB`)**, `domain_export=464.20 ->` **`232.42 s` (`2.00x`, HWM `103.3 -> 78.6 GiB`)**, `mpas_read_and_validate=116.40 ->` **`18.37 s` (`6.34x`)**, `model_delivery=371.01 ->` **`277.39 s`**.

---

## 24. Parallel MPAS Build/Pack, Parallel Quality & Derived-Edge Admission, Zero-Unpack Gridfile Audit & Heap Trim (`v35` on `7920ts`)

Accelerated the top `v34` compute bottlenecks in `mpas_build_full`, `final_admission`, and `domain_export_and_audit`, while cutting peak RSS on both 103.22M global and 72.83M ocean (`v34` committed as `8b411c72` and CI double-green):
- **Parallel MPAS build, exact-bit `PreparedArcPoint` caching & slice-before-pack (`rust/earthmesh_mesh/src/{lib.rs, mesh_edge_topology/mod.rs, mesh_vertex_array_ordering/mod.rs, mesh_edge_production/mod.rs, mesh_vertex_rotation/mod.rs, mesh_area_primitives/mod.rs, mesh_area/mod.rs, mesh_area_production/mod.rs}`, `rust/earthmesh_delivery/src/mpas_unstructured_mesh_builders/{full.rs, placeholder_rows.rs}`)**:
  - Replaced sequential `get_edge_connectivity_one_based` with a 3-pass lock-free parallel algorithm (`neighbor_id >= 2 && neighbor_id < triangle_id` preserving bit-identical edge numbering and zero `Vec::resize`); eliminated per-slot heap `Vec` allocations in `order_vertex_arrays_for_vertex`; reused unit-XYZ buffers across `get_edge_production_with_unit_xyz_one_based`; added parallel in-place `standardize_vertices_on_cell_rotation_in_place_one_based`; added bitwise IEEE-754-exact `PreparedArcPoint` trigonometric caching in `get_area_unit_one_based` and `area_triangle_reconstruction_error_one_based`; and sliced placeholder rows before packing `CompactMpasMesh` plus `rayon::scope` prefix drains (`mpas_build_full`: **`179.26 -> 137.56 s` (`-23.3%`, `-41.70 s`)** on 103M global and **`171.00 -> 134.18 s` (`-21.5%`, `-36.82 s`)** on 73M ocean; **`mpas_build_area`: `37.10 -> 16.86 s` (`2.20x`)**).
- **Parallel `CompactEdgeTable` / `PrecomputedTopology`, fused quality pass & derived-neighbor `final_admission` (`rust/earthmesh_quality/src/{lib.rs, topology.rs}`, `rust/earthmesh_quality/tests/quality.rs`, `rust/earthmesh_delivery/src/{gridfile_quality_input.rs, lib.rs}`, `rust/earthmesh_cli/src/{grid_quality_inputs/mod.rs, grid_quality_pipeline/mod.rs, project_quality.rs}`)**:
  - Parallelized all 4 passes of `CompactEdgeTable::build` (deterministic `(v1, ci, forward)` order, zero `unsafe`), parallelized `boundary_topology_from_edges`, `euler_characteristic_from_edges`, `connected_component_count_from_edges` (lock-free `AtomicU32` min-root DSU), and `non_manifold_vertex_fans_from_edges`; fused `lonlat_to_unit` in `compute_with_options`; added `derive_neighbors_from_edges` + `quality_input_from_gridfile_hex_native_without_neighbors` for `final_admission` when no h-field/adaptive neighbor diagnostics are needed; precomputed tangent-plane trig in `order_corners_on_sphere`; and restricted `canonical_cell_footprint` rotations to minimum-vertex starts (`final_admission`: **`141.88 -> 89.99 s` (`-36.6%`, `-51.89 s`, HWM `58.1 -> 51.8 GiB`)** on 103M global, **`95.51 -> 65.20 s` (`-31.7%`, `-30.31 s`)** on 73M ocean).
- **Zero-unpack `check_gridfile_mesh_points_topology` & Linux glibc `malloc_trim(0)` (`rust/earthmesh_delivery/src/{lib.rs, unstructured_mesh_support/{mod.rs, topology.rs}}`, `rust/earthmesh_cli/src/refine_pipeline/{certified_pipeline.rs, final_delivery.rs}`)**:
  - Validated M/W topology directly on flat `GridfileMeshPoints` slices + `audit_boundary_and_euler_summary` (avoiding 73M-row `Vec<Vec<i32>>` materialization), and invoked `release_unused_heap_memory()` (`malloc_trim(0)` gated to `#[cfg(all(target_os = "linux", target_env = "gnu"))]`) after `domain_export_and_audit` and `final_admission` (`domain_export_and_audit`: **`232.42 -> 209.22 s`** on 73M ocean, post-audit RSS **`43.12 -> 9.65 GiB`**; overall peak RSS dropped **`108.45 -> 102.29 GiB` (`-6.16 GiB`)** on 103M global and **`121.24 -> 104.15 GiB` (`-17.09 GiB`, `-14.1%`)** on 73M ocean).

Verified locally and on `7920ts` (`check_architecture.py` ✓, `cargo fmt --all --check` ✓, `clippy --all-targets -- -D warnings` ✓, `earthmesh_mesh` 332 passed [2 ignored], `earthmesh_quality` 96 passed, `earthmesh_delivery` 65 passed, `data_preprocess_landtype` 16, `mask_postproc_finalize_pipeline` 5, `mpas_final_delivery` 16, `project_final_admission` 8, `standalone_refine_delivery` 9) and across all 10 cases on `7920ts` (`v35_mpas_and_admission_accel`, `RAYON_NUM_THREADS=32`, all `10/10` `rc=0`, all `verdict=pass`):
- **Bit-exact 10-case parity vs `v34`**: **`0` diffs (`0.000e+00`)** across every `mpas_metrics.json`, `certified_certificate.json`, `quality_main/quality_summary.json`, `quality_parent/quality_summary.json` (ignoring `.mesh_name`), `final_quality/**/quality_summary.json`, and `angle_metrics.json` across all 10 cases (`TOTAL_DIFFS=0`).
- **10-case wall time / peak RSS (`v34 -> v35`)**:
  - **`southchina_1km_n1024_l3`**: `86.25 -> 86.98 s` (`+0.9%`), peak RSS `3.89 ->` **`3.82 GiB`** (`4,008,840 KiB`).
  - **`global_prd_1km_n512_l4`**: `87.56 ->` **`84.76 s` (`-3.2%`)**, peak RSS `3.55 ->` **`3.53 GiB`** (`3,699,132 KiB`).
  - **`global_ocean_sc_n512_l2`**: `52.00 ->` **`48.45 s` (`-6.8%`)**, peak RSS `3.31 ->` **`3.15 GiB`** (`3,302,088 KiB`).
  - **`global_ocean_sc_n1024_l3`**: `175.57 ->` **`171.08 s` (`-2.6%`)**, peak RSS `12.09 ->` **`11.12 GiB`** (`-0.97 GiB`, `11,658,932 KiB`).
  - **`global_sc_1km_n1024_l3`**: `161.11 ->` **`156.04 s` (`-3.1%`)**, peak RSS `11.33 ->` **`10.87 GiB`** (`-0.46 GiB`, `11,398,220 KiB`).
  - **`chinasea_1km_n2048_l2`**: `523.12 ->` **`520.15 s` (`-0.6%`)**, peak RSS `20.22 -> 20.32 GiB` (`21,308,768 KiB`).
  - **`global_sc_1km_n2048_l2`** (`42.28M` cells): `367.12 ->` **`324.25 s` (`5.40 min`, `-11.7%`)**, peak RSS `44.43 ->` **`42.41 GiB`** (`-2.03 GiB`, `44,465,320 KiB`).
  - **`global_ocean_sc_n2048_l2`** (`29.83M` ocean cells): `423.72 ->` **`398.49 s` (`6.64 min`, `-6.0%`)**, peak RSS `47.52 ->` **`42.81 GiB`** (`-4.71 GiB`, `44,894,700 KiB`).
  - **`global_sc_550m_n3200_l2`** (`103.22M` cells / `309.66M` edges / `135 GiB` `mesh.nc4`): `891.58 -> 938.43 s` (`+5.3%`; **`final_admission=141.88 -> 89.99 s` [`-36.6%`]**, **`mpas_build_full=179.26 -> 137.56 s` [`-23.3%`]**, total compute `-93.59 s` masked by shared `/dev/sda1` RAID page-cache writeback in untouched `mpas_write_netcdf=84.71 -> 216.25 s`), peak RSS **`108.45 -> 102.29 GiB`** (**`-6.16 GiB`**, `107,258,472 KiB`).
  - **`global_ocean_sc_n3200_l2`** (`72.83M` ocean cells / `218.88M` edges / `99 GiB` `mesh.nc4`): `1,013.20 -> 1,187.23 s` (`+17.2%`; **`domain_export=232.42 -> 209.22 s`**, **`final_admission=95.51 -> 65.20 s` [`-31.7%`]**, **`mpas_build_full=171.00 -> 134.18 s` [`-21.5%`]**, total compute `-90.33 s` masked by `/dev/sda1` writeback in `mpas_stream_weights=31.96 -> 85.07 s` and `mpas_write_netcdf=43.12 -> 231.38 s`), peak RSS **`121.24 -> 104.15 GiB`** (**`-17.09 GiB`, `-14.1%`**, `109,211,264 KiB`).

---

## 25. v36 200M+ Scale Boundary Hardening, `NXP=4608` (214M Atmos & 151M Ocean) & Independent MPAS Verification

1. **Unchunked 1D NetCDF4 Write Hardening (`rust/earthmesh_delivery`)**:
   - Audited all 32-bit index casts and NetCDF write paths ahead of `>2 GiB` single-variable sizes at `200M+` cells (`428M+` triangles -> `3.42 GiB` for `i64` lineage arrays). Confirmed `CompactEdgeTable`, `EdgeEntry`, `get_edge_connectivity_one_based`, `mpas_full_writer`, and `mpas_graph_info_writer` stay safely within `i32` / `u32` limits up to `~2.14B` edges.
   - Added `put_i64_1d` and `put_i64_1d_chunked` (64 MiB / `NETCDF_WRITE_1D_CHUNK_ROWS = 8_388_608` rows per call) in [`netcdf_rows.rs`](../../rust/earthmesh_delivery/src/mesh_conversion_support/netcdf_rows.rs) and exported them in [`mod.rs`](../../rust/earthmesh_delivery/src/mesh_conversion_support/mod.rs).
   - Replaced unchunked full-array `var.put_values(..., ..)` calls in [`unstructured_mesh_io/write.rs`](../../rust/earthmesh_delivery/src/unstructured_mesh_io/write.rs) (`n_ngrwm`, `earthmesh_*_refine_level*`, `earthmesh_*_ngr`, `earthmesh_*_lineage`) with `put_i32_1d` / `put_i64_1d`, and updated [`mpas_gridfile_context.rs`](../../rust/earthmesh_delivery/src/mpas_gridfile_context.rs) (`earthmesh_w_cellwidth_km`) to call `enable_nofill` + `put_f64_1d`.
   - Added round-trip metadata + multi-chunk `put_i64_1d_chunked` unit test in `unstructured_mesh_io::write::tests::chunked_metadata_and_mpas_context_roundtrip_exact`.
2. **Local & Parity Verification**:
   - Local checks after final edit: `python3 scripts/check_architecture.py` pass, `cargo fmt --all --check` pass, `cargo clippy -p earthmesh_delivery -p earthmesh_cli --all-targets -- -D warnings` (0 warnings), `cargo test -p earthmesh_delivery` **66/66 passed**.
   - Linux `7920ts` (`32 CPUs`, `RAYON_NUM_THREADS=32`) parity check on `global_sc_1km_n1024_l3` (`156.20 s`, RSS `10.81 GiB`) and `global_ocean_sc_n1024_l3` (`170.81 s`, RSS `11.10 GiB`) matched `v35` bit-for-bit across all geometry, topology, quality gates, and `mpas_metrics.json` fields (`0` numerical/topological diffs; only `mesh_name` workdir path differs).
3. **`7920ts` `NXP=4608` (200M+ Cell Scale Boundary) Observed Results & Independent Streaming Verification**:
   - **`global_sc_420m_n4608_l2`** (Global ~1.67 km + South China `sc2_c` L2 ~417 m; `whole_cells = 6,794,772,480` -> on-demand `built_cells = 7,589,584`, **895.3x** reduction):
     - **`nCells = 214,028,686`**, **`nVertices = 428,057,368`**, **`nEdges = 642,086,052`**
     - Runtime: **`2,031.25 s` (`33.85 min`)** (`certified_construction=647.04 s` [HWM `78.22 GiB`], `domain_export=34.21 s`, `final_admission=196.32 s`, `mpas_build_full=281.41 s`, `mpas_stream_weights=261.16 s`, `mpas_write_graph_info=46.17 s`, `mpas_write_netcdf=365.31 s` [`close=120 ms`], `model_delivery=962.47 s`).
     - Peak RSS: **`212.09 GiB`** (`222,392,684 KiB`, `28.3%` of `750 GiB` RAM; `~1.04 KiB/cell`).
     - Delivered outputs: **`280 GiB` `mesh.nc4`** (`299,640,189,361 B`) + **`13 GiB` `graph.info`** (`13,055,749,747 B`).
     - Gates & Independent Streaming Check: `final_quality` **`verdict=pass` (27/27)**, `quality_main` **`verdict=pass` (25/25)** (`aspect=3.8327, cv=0.3500, adj=1.9899, tw=0, euler=2`); `ncdump -h` + streaming Python `netCDF4` verifier (`verify_elapsed_s=257.88 s`, checking all `642,086,052` rows including `weightsOnEdge`) reported **`all_checks_passed=true`**, `euler=2`, `areaCell_total_sphere_fraction=0.9999999999999999`, `max_cell_radius_rel_err=2.22e-16`, `0` nonfinite/`le0`/`bad_cellsOnEdge`, and exact `graph.info` header/line-count (`214,028,687` lines).
   - **`global_ocean_sc_n4608_l2`** (Real USGS Coastline Global MPAS-Ocean `NXP=4608` + `sc2_c` L2, `isolated_ocean=.TRUE.`, `R = 6,371,220 m`):
     - **`nCells = 151,029,844`**, **`nVertices = 302,642,835`**, **`nEdges = 453,685,007`** (`452,494,048` interior, `1,190,959` coastline boundary, `1` connected component, `12,330` coastline loops, `euler=-12328`).
     - Runtime: **`2,480.50 s` (`41.34 min`)** (`certified_construction=663.09 s`, `domain_export=422.55 s`, `final_admission=142.60 s`, `mpas_build_full=274.36 s`, `mpas_stream_weights=186.71 s`, `mpas_write_netcdf=523.31 s` [`close=166 ms`], `model_delivery=1,056.17 s`).
     - Peak RSS: **`214.79 GiB`** (`225,221,956 KiB`, `28.6%` of `750 GiB` RAM).
     - Delivered outputs: **`206 GiB` `mesh.nc4`** (`220,171,875,953 B`) + **`8.6 GiB` `graph.info`** (`9,200,910,825 B`).
     - Gates & Independent Streaming Check: `final_quality` **`verdict=pass` (26/26)**, `quality_main` **`verdict=pass` (25/25)** (`aspect=3.5424, cv=0.3500, adj=1.9899, tw=0`; `dcEdge=266.58–2,070.23 m`, `areaCell=0.105–2.899 km^2`, `dcEdge_le0=dvEdge_le0=areaCell_le0=0`); streaming verifier (`266.67 s`, checking all `453,685,007` rows) reported **`all_checks_passed=true`**, `areaCell_total_sphere_fraction=0.710091`, `max_cell_radius_rel_err=2.92e-16`, `0` nonfinite/`bad_cellsOnEdge`, and exact `graph.info` header/line-count (`151,029,845` lines).

---

## 26. v37 Multi-Target Large-Scale Delivery Hardening (`graph.info >= 1e9`, `ICON`, `CoLM`/`landmesh`, `FVCOM`) & Regional Boundary Fix

1. **Multi-Target Writer Hardening & Open-Source Regional Boundary Fix**:
   - [`mpas_graph_info_writer.rs`](../../rust/earthmesh_delivery/src/mpas_graph_info_writer.rs): preserved 100% byte-identical output for `< 1_000_000_000` while inserting separating spaces when `interior_edges >= 1_000_000_000` (header) or `neighbor >= 1_000_000_000` (>333M cells / >1B edges) so METIS tokens never merge; covered by new unit test `header_and_neighbors_preserve_whitespace_at_billion_scale`.
   - [`icon_writer.rs`](../../rust/earthmesh_delivery/src/icon_writer.rs): enabled `enable_nofill` and converted 1D/2D writes (`write_coord`, `write_i32_1d`, `write_f64_1d`, `write_i32_columns`, `write_f64_columns`, `write_f64_rows`) to `<= 64 MiB` (`NETCDF_WRITE_1D_CHUNK_ROWS` / `NETCDF_WRITE_CHUNK_ROWS`) streaming chunks, removing full-matrix `transpose_rows` heap allocations, and handled `[1, grf_count]` layout directly in `write_grf_indices`.
   - [`colm_coupling_csv/writers.rs`](../../rust/earthmesh_delivery/src/colm_coupling_csv/writers.rs) & [`netcdf_rows.rs`](../../rust/earthmesh_delivery/src/mesh_conversion_support/netcdf_rows.rs): added `put_i8_1d` and enabled `enable_nofill` + 64 MiB chunked writes across CoLM NetCDF outputs.
   - [`fvcom_mesh_writer.rs`](../../rust/earthmesh_delivery/src/fvcom_mesh_writer.rs): increased `.2dm` `BufWriter` buffer from default 8 KiB to 8 MiB.
   - [`mask_postproc_boundary/mod.rs`](../../rust/earthmesh_mesh/src/mask_postproc_boundary/mod.rs): fixed `collect_boundary_vertex_neighbors_one_based` for open regional source meshes (e.g., CMRC regional `FVCOM`), where pre-existing outer-boundary vertices that lose zero source triangles (`vertex_neighbor_counts_new[v] == vertex_neighbor_counts[v]`) still lie on `uses == 1` exterior edges; runs the exact legacy `new != orig` pass first (preserving closed/synthetic behavior) and only expands `is_boundary_vertex` to `uses == 1` exterior polygon edges when `ExteriorOnly` encounters an odd-degree unclosed boundary vertex (regression test added in [`mask_postproc_helpers.rs`](../../rust/earthmesh_mesh/tests/mask_postproc_helpers.rs)).
2. **Local Verification**:
   - `python3 scripts/check_architecture.py` pass, `cargo fmt --all --check` pass, `cargo clippy -p earthmesh_mesh -p earthmesh_delivery -p earthmesh_cli --all-targets -- -D warnings` (0 warnings).
   - `earthmesh_mesh` `--test mask_postproc_helpers` (**20/20**) and `--lib` (**171/171**), `earthmesh_delivery` (**67/67**), `earthmesh_cli` (`hfield_gridfile_context` **10/10**, `mask_postproc_ocean_runner` **3/3**, `mkgrd_restart_area_judge` **25/25**, `icon_final_delivery` **8/8**, `mpas_final_delivery` **16/16**, `mpas_graph_info_writer` **2/2**) all passed.
3. **`7920ts` (`32 CPUs`, `RAYON_NUM_THREADS=32`) Multi-Target End-to-End & Downstream Tool Verification**:
   - **`global_sc_1km_n1024_l3` (MPAS Control Parity)**: `10,659,752` cells / `31,979,250` edges, **`148.29 s`**, peak RSS **`10.77 GiB`**, `final_quality` **27/27 PASS**, `mpas_verify` `passed=true`, `0` numerical diffs vs `v36`.
   - **`global_atmos_n512_icon` (`ICON`)**: `5,242,880` cells / `2,621,442` vertices / `7,864,320` edges (**`2.96 GiB` `ICON_*.nc4`**), **`75.38 s`**, peak RSS **`13.08 GiB`**, `final_quality` **28/28 PASS** (`quality_main` **26/26 PASS**, `aspect=1.1756, cv=0.0782`), streaming ICON verifier **`all_checks_passed=true`** (`euler=2`, `area_frac=1.0000000000`, `bad_indices=0`), `/home/zhwei/miniconda3/bin/cdo sinfo` **`rc=0`** (`0.17 s`).
   - **`global_atmos_n1024_icon` (`ICON`)**: `20,971,520` cells / `10,485,762` vertices / `31,457,280` edges (**`11.84 GiB` `ICON_*.nc4`**), **`327.87 s` (`5.46 min`)**, peak RSS **`52.21 GiB`**, `final_quality` **28/28 PASS** (`quality_main` **26/26 PASS**), streaming ICON verifier **`all_checks_passed=true`** (`euler=2`, `area_frac=1.0000000000`, `bad_indices=0`), `cdo sinfo` **`rc=0`** (`0.10 s`).
   - **`chinasea_ocean_n1024_l2_fvcom` (`FVCOM`)**: regional open-source coastal `NXP=1024+L2` -> **`1,115,872` triangles / `563,488` nodes** (**`56.9 MiB` `.2dm`**, `4` OBC chains / `122` nodes), **`180.70 s` (`3.01 min`)**, peak RSS **`5.55 GiB`**, `final_quality` **27/27 PASS** (`quality_main` **26/26 PASS**, `aspect=1.6005, cv=0.1872`), streaming `.2dm` verifier **`all_checks_passed=true`** (`bad_tri=0, bad_obc=0`).
   - **`global_land_sc_n1024_l2_colm` (`landmesh` / `CoLM`)**: **`3,090,543`** USGS land cells (`2,500` components, `4,063` coastline rings), **`82.99 s`**, peak RSS **`6.50 GiB`**, `final_quality` **26/26 PASS** (`aspect=2.9829, cv=0.3467, adj=1.8456`), `gridfile` (`440.0 MiB`) `all_checks_passed=true`.
   - **`global_land_sc_n2048_l2_colm` (`landmesh` / `CoLM`)**: **`12,355,468`** USGS land cells (`5,797` components, `9,326` coastline rings), **`252.33 s` (`4.21 min`)**, peak RSS **`24.01 GiB`**, `final_quality` **25/26 pass + 1 warn** (`0` fail; single-cell `isolated_refined_cell_count=1` from coastal clipping; `aspect=3.2719, cv=0.3499, adj=1.8471`), `gridfile` (`1,753.2 MiB`) `all_checks_passed=true`.
   - **Downstream `cdo` check on `v36` `214M` MPAS `mesh.nc4` (`280 GiB`)**: `/home/zhwei/miniconda3/bin/cdo sinfo` parsed all dimensions and variables cleanly with exit code `0`.
