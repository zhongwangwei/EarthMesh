# EarthMesh v3.0.0-alpha13

EarthMesh generates unstructured meshes for land, ocean, atmosphere, and coupled
Earth-system workflows. The v3 alpha line is the current Rust engine: namelists
remain a supported input format alongside the project schema, quality reports,
hydro/coast tools, and Tauri desktop GUI.

## What is in this alpha

- Rust `mkgrd.x` build path for the active mesh engine.
- Namelist execution for atmosphere, land, ocean, and coupled meshes.
- **CVSM (Certified Variational Spherical Meshing)** peer backend
  (`refinement.backend: Cvsm` / `&cvsm`): unified entry covering four physical
  and topological quadrants (`uniform_only` optimized sphere, certified
  conformal `Stretch` with `allow_far_side_coarsening`, zero-defect
  `allow_heptagons: false` full-coverage certification, and variable-density
  SCVT allowing 5–7 defect pairs), multi-threshold cascading, arbitrary
  `1..=20` refinement levels, regional LAM cutout, and direct MPAS `CDF-5`
  (`NC_64BIT_DATA`) output with full geometry/requirement/remap certificates.
- Declarative `ModelSpec` uniform-sphere optimization (`Balanced` for
  MPAS/CoLM/FVCOM; 3-term variational `HarmonicDualOrthogonal` with
  `w_hr=4, w_cvt=0, w_sp=1, beta=0.94` for ICON) and universal
  `IcosahedronOrientation::PoleAligned` (`±90°, ±26.565°`), unified across CVSM,
  CMRC, Stretch, and `gridinit`.
- Native CCW `cells_of_vertex` ICON export (`icon_writer.rs`), native
  `.2dm` + `_grd.dat` + `_obc.dat` FVCOM export, and contract-guarded regional
  boundary node snapping (`EARTHMESH_BOUNDARY_SNAP=0` opt-out).
- Project YAML/JSON intent layer through `earthmesh_project`, used by the GUI and
  executable through `./mkgrd.x --project project.yaml`.
- Mesh quality reports through `--mesh-quality`.
- MERIT-Hydro/CaMa export helpers and hydro/coast coupling workflow tools.
- EarthMesh Studio desktop GUI in `gui-tauri/`.

## Requirements

- Rust toolchain with Cargo.
- `make`.
- NetCDF/HDF5 development libraries if building the CLI against system NetCDF.
  The default `make build` path uses the `static-netcdf` feature and can take a
  while on the first build.
- Tauri platform prerequisites only if running the desktop GUI.

## Quick Start

After this alpha is published to PyPI, install the Rust CLI as a Python wheel
(the installed command remains `earthmesh_cli`):

```bash
python -m pip install earthmesh==3.0.0a13
earthmesh_cli --version
earthmesh_cli --help
```

Before the alpha wheel is uploaded to PyPI, build and install the same package
directly from a source checkout:

```bash
python -m pip install .
earthmesh_cli --version
```

Build the compatible executable:

```bash
make build
```

Run the tiny checked-in smoke case:

```bash
./mkgrd.x examples/00_quickstart_n16.nml
```

The run writes outputs under `cases/quickstart_n16/` and records
`run_manifest.json` in the current directory.

For a debug build:

```bash
make build BUILD_PROFILE=debug
```

Clean generated build products:

```bash
make clean
```

## Main CLI Entrypoints

Run a namelist:

```bash
./mkgrd.x examples/default/atmosphere_hex_global.nml
```

Run a v3 project file created by the GUI or another tool:

```bash
./mkgrd.x --project project.yaml
```

Inspect mesh quality from a generated gridfile:

```bash
./mkgrd.x --mesh-quality path/to/gridfile.nc4 quality_out --kind hex
```

Export MERIT-Hydro masks for a regional box:

```bash
./mkgrd.x --merit-hydro-geojson /path/to/MERIT_Hydro out_dir \
    --bbox W S E N --stride 1
```

Physical coast adjacency and production coupling require native `stride 1`;
sparse MERIT samples are rejected rather than treated as neighboring cells.

Convert an MPAS/EarthMesh mesh to cell polygons, then run the hydro/coast
workflow:

```bash
./mkgrd.x --mpas-cell-polygons mesh.nc cells.geojson --bbox W S E N
./mkgrd.x --hydro-workflow cells.geojson corridors.geojson out_dir \
    --classes R2,R3 --max-level 3
```

Use `./mkgrd.x --help` for the top-level usage summary.

### Guided Interactive CLI

Running `earthmesh_cli` (or `./mkgrd.x`) with no arguments in an interactive
terminal launches a guided menu inspired by OpenBench. Non-interactive/piped
invocations with no arguments preserve the legacy exit code `2`.

```bash
earthmesh_cli          # Interactive main menu in a TTY
earthmesh_cli wizard   # Open the guided main menu explicitly
earthmesh_cli init [--from project.yaml] # Guided v3 Project YAML wizard (clone preset/YAML, multi-circle, multi-threshold & MERIT-Hydro)
earthmesh_cli check    # Read-only project validate/lower and file check
earthmesh_cli run      # Guided dry-run (default) or project execution
earthmesh_cli quality  # Guided --mesh-quality / --project-quality launcher
earthmesh_cli models   # List all declarative ModelSpec entries (read-only)
earthmesh_cli hydro    # Nested MERIT-Hydro / CaMa / workflow submenu
```

Read-only queries (`models`, `check`), cancelled prompts, and `dry-run`
previews never write `run_manifest.json` or mutate the working directory.

## Examples

Runnable examples that do not require external data:

- `examples/00_quickstart_n16.nml` - tiny global smoke case.
- `examples/projects/quickstart.yaml` - minimal Project YAML smoke case.
- `examples/projects/auto_refine.yaml` - regional quality-to-HField AutoRefine loop.
- `examples/default/atmosphere_hex_global.nml` - global hex atmosphere to MPAS.
- `examples/default/land_hex_global.nml` - global hex land to CoLM.
- `examples/default/ocean_hex_global.nml` - global tri ocean to FVCOM.

External-data templates:

- `examples/merit_hydro/gba/` - Greater Bay Area MERIT-Hydro case.
- `examples/merit_hydro/yangtze_delta/` - Yangtze Delta MERIT-Hydro case.

See `examples/README.md` and the case-local READMEs for data requirements.

## EarthMesh Studio

The desktop GUI lives in `gui-tauri/`. It uses a static frontend and a thin Rust
Tauri backend over `earthmesh_project`; the GUI lowers project YAML to a namelist
and runs the discovered `mkgrd.x` executable.

```bash
make build
cd gui-tauri/src-tauri
cargo run
```

See `gui-tauri/README.md` for GUI commands, platform prerequisites, and current
known gaps.

## Repository Layout

```text
EarthMesh/
|-- Cargo.toml                 # Rust workspace
|-- LICENSE                    # GNU General Public License v2.0
|-- Makefile                   # build/test entrypoint
|-- README.md                  # this page
|-- cases/                     # generated and fixture run outputs
|-- docs/                      # architecture and technical references
|-- examples/                  # runnable namelists and external-data templates
|-- gui-tauri/                 # EarthMesh Studio desktop GUI
|-- input/                     # small/default input references
|-- rust/
|   |-- earthmesh_boundary/    # boundary curves, coastal/domain clipping helpers
|   |-- earthmesh_core/        # config, namelist parsing, run manifest support
|   |-- earthmesh_delivery/    # CoLM/FVCOM/ICON/MPAS writers (incl. MPAS CDF-5)
|   |-- earthmesh_geometry/    # geometry helpers
|   |-- earthmesh_hfield/      # continuous target cell-width field
|   |-- earthmesh_inputs/      # threshold, hydro, and HField demand ingestion
|   |-- earthmesh_mesh/        # mesh kernels, incl. Method-C nested refinement
|   |-- earthmesh_quality/     # mesh quality metrics and reports
|   |-- earthmesh_refine/      # shared refinement backend traits & contracts
|   |-- earthmesh_refine_certified/ # CVSM (density-SCVT/multigrid) & CMRC kernels
|   |-- earthmesh_refine_icon_nest/ # ICON nested grid generator
|   |-- earthmesh_refine_method_c/  # Method-C & LEPP-Delaunay backends
|   |-- earthmesh_refine_planner/   # experimental score-based planning crate
|   |-- earthmesh_refine_redgreen/  # red-green refinement: any marked triangles
|   |-- earthmesh_refine_stretch/   # conformal Schmidt stretch backend
|   |-- earthmesh_project/     # v3 project schema and lowering
|   `-- earthmesh_cli/         # mkgrd-compatible CLI and workflows
`-- scripts/                   # local validation helpers
```

The crate boundaries and the canonical Project/CLI/GUI execution paths are
documented in [`docs/architecture.md`](docs/architecture.md).

## Verification

Fast local gate, no NetCDF-linked CLI:

```bash
make release-check
```

Full CLI tests with the default bundled NetCDF build:

```bash
make test
```

GUI checks:

```bash
make test-gui
```

Slow external-data and end-to-end gates are intentionally separated:

```bash
make test-slow
make test-full
```

## Outputs

Typical mesh runs write under the configured case directory:

- `gridfile/` - gridfile NetCDF outputs.
- `result/` - final model-facing mesh outputs.
- `contain/` - containment relationship files.
- `threshold/` - staged threshold/refinement inputs.
- `tmpfile/` - intermediate files.
- `run_manifest.json` - command, status, timestamps, cwd, warnings, and optional
  git SHA for the latest CLI run in the current directory.

Quality runs write `quality_summary.json`, `quality_summary.csv`,
`worst_cells.geojson`, and `quality_report.md` to the requested output directory.
Polygon side-count rows in those reports are observational; quality decisions come
from the reported gates and topology issues.
Use `--mesh-quality ... --kind tri|hex` to select the cell view; the report records
the selected view in `cell_view`. If omitted, the CLI uses the default `tri` view.
The CLI also prints `mesh_quality_cell_sides=...` as the same observational
summary.
Run `make check-mesh-quality-views` to smoke-test both `tri` and `hex` report
views against a generated temporary gridfile.

## Authors

- Zhongwang Wei (V3)
- Rui Zhang (V2)
- Hanwen Fan (V1)

## Citation

If you use this tool in your research, please cite:

Zhang, R., Z. Wei, Y. Luo, H. Fan, Q. Xu, S. Zhang, N. Wei, X. Lu, L. Li,
H. Yuan, X.-X. Li, S. Liu, W. Shangguan, and Y. Dai (submitted), EarthMesh: A
multi-scale unstructured mesh generation tool for Earth system models,
*Journal of Advances in Modeling Earth Systems*.

Fan, H., Xu, Q., Bai, F., Wei, Z., Zhang, Y., Lu, X., Wei, N., Zhang, S., Yuan,
H., Liu, S. and Li, X., 2024. An unstructured mesh generation tool for efficient
high-resolution representation of spatial heterogeneity in land surface models.
*Geophysical Research Letters*, 51(6), p.e2023GL107059.

## License

This project is licensed under the GNU General Public License v2.0 only. See
[`LICENSE`](LICENSE) for the complete terms.

## Contact

For questions or support, please contact:

- Zhongwang Wei (zhongwang007@gmail.com)

## Revision History

- Unreleased (post-alpha13 working tree) - Adds **CVSM (Certified Variational
  Spherical Meshing)** as a peer refinement backend (`refinement.backend: Cvsm`
  / `&cvsm`) alongside CMRC (`ReverseCoarsening`), Method-C, Red-Green, Stretch,
  and IconNest, unifying uniform optimization, certified conformal stretch
  (`allow_far_side_coarsening`), zero-defect full-coverage certification
  (`allow_heptagons: false`), and variable-density SCVT (5–7 defect pairs) with
  global/regional LAM cutout, multi-threshold cascading, arbitrary `1..=20`
  CVSM refinement levels (with auto-upgraded `HField` resolution and
  progressive octave-relaxed `dyadic_crystal` fallback), active-tile windowed
  `SmoothSizeField` diffusion + bound-check/proxy calibration, and direct MPAS
  `CDF-5` (`NC_64BIT_DATA`) output. Studio exposes the CVSM quadrant controls
  and MPAS format selector; residual `"CMRC"` owner messages in CVSM demand
  diagnostics are replaced with `"CVSM"`.
  Also adds declarative `ModelSpec` uniform optimization (`UniformMeshObjective`
  + universal `IcosahedronOrientation::PoleAligned`) unified across `CVSM`,
  `CMRC`, `Stretch`, and `gridinit` (`gridinit_voronoi_state_uniform`), with a
  3-term variational `HR95 + SCVT + harmonic edge spring` solver
  (`HarmonicDualOrthogonal` as ICON default; `Balanced` retained for
  MPAS/CoLM/FVCOM), full CCW `cells_of_vertex` winding in `icon_writer.rs`,
  contract-guarded regional boundary node snapping (`boundary_snap.rs`), and
  real-executable cross-model verification against UCAR MPAS `x1/x4/x6`, MPI-M
  ICON `R02B04` (ICON 2025.10-2), Gmsh 5.0.0, and NOAA NGOFS2 (FVCOM 5.0.1).
- 2026.12.19 - v3.0.0-alpha13 is the scale-and-hardening release (62 commits
  since v3.0.0-alpha12). Highlights: coupled CMRC `dual_repair` is enabled by
  default in the CLI and project schema and exposed in Studio, with patch-local
  3-hop partitioning, Phase 4 cluster escalation and L-BFGS fallback,
  adjacent-ratio guards, and certificate provenance. Large-scale engineering
  (v20-v45) adds global on-demand mixed coarsening, compact CSR / 20-byte edge
  topology, zero-copy packed `CompactMpasMesh`, parallel Voronoi/MPAS/ocean
  carving, and 64 MiB chunked `NC_NOFILL` streaming (verified up to 362.86M-cell
  / 1.089B-edge global MPAS and 29.83M-cell MPAS-Ocean). Broad real-world
  correctness and verification fixes cover regional FVCOM three-state OBC
  classification, CMRC regional `oceanmesh/tri` admission (`bbox`, `circle`,
  `shapefile`, and `close` including `spherical_chaikin` and `enclosing_cap`),
  Method-C CCW dual ring winding and `--land-surface` quality mode, active
  `hydro_coast` refinement validation without a duplicate `MeritHydro` layer,
  clearer boundary/CoLM resolution diagnostics, CoLM202X Fortran serial and MPI
  round-trip smoke (`run_colm_mesh_smoke.py` modulo-360° wrap and ordered
  `OBJS_SHARED`), real MERIT-Hydro antimeridian coast distance, native macOS
  Tauri `.app` bundling, and real IGBP `NXP=80` ocean CMRC acceptance
  (`isolated_ocean=.true.`).
- 2026.10.26 - v3.0.0-alpha12 is the deep-audit release. Twenty-four findings
  were reviewed end to end: twenty-three are fixed and the last is optimized
  where it is provably safe (a successful candidate always carries its own
  fresh certification, while the control's final gates run only when it is
  actually retained; a no-op candidate reuses the control construction, and a
  moved candidate reuses the untouched cells' remap rows and the delivery gate
  no longer clones the primal it discards), plus a parallel-session fix that keeps
  completed elastic work when a later certification rejects a candidate.
  Highlights: the
  Studio dashboard receives quality-gate details; CMRC local-update manifests
  carry SHA-256 provenance for the request and both source files; quitting the
  Studio stops the engine child; certified late-failure paths report the
  elastic iterations they spent; the GUI kills through the owned process handle
  instead of a cached PID and its async commands no longer block the runtime;
  IconNest parent chains, Stretch base lengths, RedGreen level tables, quality
  repair plans and the refine dispatch refuse silently-defaulted values; the
  ICON nest planner refuses plans that miss demand. CI gains a real Tauri
  bundle job (Linux .deb plus staged sidecar) on release branches. Known limits
  are unchanged: the production optimizer stays off, regional window
  equivalence is not claimed, three continuity warnings remain, and the
  documented residual blocking commands are left as-is.
- 2026.10.20 - v3.0.0-alpha11 fixes regional CMRC candidates whose guards
  touch a physical open boundary. Local certification and elastic repair use
  the known boundary scope, preserve internal geometry checks, and keep
  physical boundary sites fixed during domain expansion. Regressions exercise
  actual Window certification against Whole certification. Four T7920 A/B
  cases pass with unchanged grids and zero certification errors; the 100 km / 30 m
  case uses synthetic roughness inputs, while Heihe and both vertex cases use
  MERIT-Hydro.
- 2026.10.18 - v3.0.0-alpha10 brings regional certified reverse coarsening,
  multi-source merge criteria and Studio previews, shared backend delivery,
  and the icosahedron-vertex transition fix accumulated since alpha9. Local
  focused retries retain their budgets across failure locations; a regional
  settled-frame failure now stops immediately with its original diagnostic,
  including at the final level. Timing logs identify changed-face, window and
  whole-mesh certification. Global meshes with local 30 m refinement remain
  deferred; the implemented 30 m path is regional.
- 2026.07.16 - The v3 alpha Rust API removed unused `core::paths`, Project
  reproducibility-manifest/prelude, `quality::hydro_coast`, and planner `io`
  modules. These experimental facades had no production callers; alpha API
  consumers must use the active owner APIs instead of relying on compatibility
  shims. There is no general replacement for Project's removed fingerprint
  manifest: integrations should use the command-specific manifests or own their
  input hashing. Planner integrations should consume `RefinementReport` directly
  and serialize it at their CLI/application boundary instead of calling the
  removed generic `io` writers. The diagnostic `run_manifest.json` contract is
  now explicitly versioned as schema 1; its current minimal fields replace the
  earlier experimental manifest shape.
- 2026.09.29 - v3.0.0-alpha9 adds ICON nesting. A new `IconNest` backend
  (`refinement.backend: IconNest`, Studio "ICON nest") keeps a global ICON
  triangle grid as it is and serves the demand with ICON's own nested grids:
  each level splits its parent's triangles 1->4 into a separate file, linked
  to its parent by `parent_cell_index`/`parent_edge_index` and UUID, with a
  ready `grid_nml`. Unlike Stretch it serves several scattered demands, and
  the rest of the globe keeps its resolution. The files follow the current
  ICON grid generator: boundary rows, parent indices and index ranges match
  DWD's reference nests entity for entity, and a validator applying ICON's
  load checks passes every official nest set on disk. Global ICON grid files
  now chain their index ranges as the generator does (empty rows `1..0`).
  Not yet run in ICON itself.
- 2026.09.28 - v3.0.0-alpha8 fixes Studio (the desktop GUI) after an audit
  and a walk-through of the real interface. Leaving an invalid target (a
  closed global ICON grid with cell-inserting refinement) is no longer blocked
  by it; CMRC "safe mother only" can refine that ICON grid from Studio; hidden
  or half-typed numbers no longer block every save and are reported by field;
  the project summary shows why an invalid draft is invalid instead of a
  stale "valid"; switching algorithms no longer carries CMRC's route to
  another backend; an opened `threshold_region` and `quality_policy:
  domain_export` are shown or kept instead of silently hidden or dropped.
  Every sample project opens and saves in Studio with an unchanged engine plan.
  The engine is unchanged from alpha7.
- 2026.09.28 - v3.0.0-alpha7 splits the input and output layers into their own
  crates (`earthmesh_inputs`, `earthmesh_delivery`) and runs every backend,
  CMRC included, through one dispatch and one shared tail. Every final triangle
  mesh must have all interior angles in 35-85 degrees and is optimized toward
  60; every backend records per-cell refinement levels, so quality reports
  reconcile target against actual for all of them. Red-Green nests criteria
  circles and deeper named regions across levels with the halo between them,
  cutting under-refinement on the global coast case from 33,249 to 6,591 cells.
  A new `Stretch` backend refines a global ICON grid by a conformal Schmidt
  transformation that keeps every vertex at degree 5 or 6; refinement that
  inserts cells into a closed global ICON mesh is now refused at validation,
  since ICON cannot hold the degree-7 vertices it needs. A regional spring that
  would fold a hex cell is rejected. Global red-green runs are about four times
  faster (parallel landtype binning and angle repair, chunk-aligned raster
  reads, cached coastline demand). Triangle meshes differ from alpha5: the
  angle repair now moves vertices in parallel.
- 2026.08.20 - v3.0.0-alpha5 restores CI to a working state by removing a mesh-wide
  scan that a six-step loop was using as its runaway bound, sizes the namelist
  triangle budget from the resolution asked for instead of a literal that capped
  global runs at NXP 70, gives Method-C's valence repair the M point that actually
  overflowed rather than one from the emitted mesh's id space, and names the spring
  settings a backend drops instead of one it does not.
- 2026.08.08 - v3.0.0-alpha4 makes all three backends serve a closed curve, wires the
  boundary subsystem into the carve, and fixes a spring the default refinement route
  had been dropping in silence.
- 2026.08.05 - v3.0.0-alpha3 makes point+radius the default refinement route,
  decouples the demand criteria from how they are covered, carries cell lineage
  through refinement, adds the ICON and MPAS-Ocean writers, and closes five
  silent-failure defects found by a systematic audit (see the technical guide,
  section 11.1).
- 2026.07.14 - v3.0.0-alpha2 closes the AutoRefine/Hydro quality loops, adds
  auditable GUI decisions, and introduces the maturin/PyPI binary package.
- 2026.06.29 - v3.0.0-alpha1 README refresh for Rust CLI, project schema,
  quality, hydro/coast workflows, and Tauri GUI.
- 2025.10.28 - Reorganized code structure with src/ and examples/ directories.
- 2025.01.09 - V2 initial version developed by Rui Zhang.
- 2024.07.19 - Updates by Zhongwang Wei.
- 2023.10.28 - Development by Hanwen Fan and Zhongwang Wei @ SYSU.
- 2023.02.21 - Updates by Zhongwang Wei @ SYSU.
- 2021.12.02 - Initial development by Zhongwang Wei @ SYSU.
