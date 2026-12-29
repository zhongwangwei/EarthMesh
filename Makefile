# Rust build entrypoint for EarthMesh.
# The executable is built from rust/earthmesh_cli.

CARGO ?= cargo
CLI_MANIFEST = rust/earthmesh_cli/Cargo.toml
CARGO_TARGET_DIR ?= rust/earthmesh_cli/target
GUI_TARGET_DIR ?= gui-tauri/src-tauri/target
BUILD_PROFILE ?= release
EXECUTABLE = mkgrd.x
CLI_FEATURES ?= --features static-netcdf

export CARGO_TARGET_DIR

ifeq ($(BUILD_PROFILE),release)
CARGO_PROFILE_FLAG = --release
CLI_BINARY = $(CARGO_TARGET_DIR)/release/earthmesh_cli
else
CARGO_PROFILE_FLAG =
CLI_BINARY = $(CARGO_TARGET_DIR)/debug/earthmesh_cli
endif

.PHONY: all build build-python build-gui-bundle clean test test-fast nextest-fast test-gui check-active-taskbook check-gui-js check-architecture check-architecture-selftest check-mesh-quality-views test-slow test-full test-real-hydro release-full-real fmt fmt-gui clippy clippy-gui clippy-full release-check check-method-c-neighbors

all: build

build:
	$(CARGO) build --manifest-path $(CLI_MANIFEST) $(CARGO_PROFILE_FLAG) $(CLI_FEATURES)
	cp $(CLI_BINARY) $(EXECUTABLE)
	@echo 'EarthMesh Rust executable has been built successfully.'
	@echo 'Executable: $(EXECUTABLE)'

# Build the PyPI-compatible wheel. The pyproject enables static-netcdf so the
# installed earthmesh_cli command does not depend on a system NetCDF runtime.
build-python:
	maturin build --release --out dist

# `cargo tauri build` runs the configured sidecar staging hook before bundling.
# Drop the Makefile-wide target override so both workspaces use their own target.
build-gui-bundle:
	env -u CARGO_TARGET_DIR sh -c 'cd gui-tauri && cargo tauri build --config src-tauri/tauri.bundle.conf.json'

# CI's `gui-bundle` job: a debug bundle through the same config, so a broken
# beforeBuildCommand/externalBin layout fails locally before it reaches a
# release branch. Use the native bundle set here; CI pins Linux's deb.
check-gui-bundle:
	env -u CARGO_TARGET_DIR sh -c 'cd gui-tauri && cargo tauri build --debug --config src-tauri/tauri.bundle.conf.json'

fmt:
	$(CARGO) fmt --manifest-path rust/earthmesh_core/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_geometry/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_hfield/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_mesh/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_quality/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_planner/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_project/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_boundary/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_method_c/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_redgreen/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_certified/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_icon_nest/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_refine_stretch/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_delivery/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_inputs/Cargo.toml --check
	$(CARGO) fmt --manifest-path rust/earthmesh_cli/Cargo.toml --check

fmt-gui:
	$(CARGO) fmt --manifest-path gui-tauri/src-tauri/Cargo.toml --check

# Lint gate: deny every clippy + rustc warning. Per-crate `[lints.clippy]` in each
# Cargo.toml already allows the intentionally-kept algorithm-shaped
# signatures/loops in mesh+cli; anything else fails CI.
# `clippy` = no-netcdf crates (CI fast job); `clippy-full` adds delivery, inputs
# and cli (all need NetCDF).
clippy:
	$(CARGO) clippy --manifest-path rust/earthmesh_core/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_geometry/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_hfield/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_mesh/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_quality/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_planner/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_project/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_boundary/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_method_c/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_redgreen/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_certified/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_icon_nest/Cargo.toml --all-targets -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_refine_stretch/Cargo.toml --all-targets -- -D warnings

clippy-gui:
	CARGO_TARGET_DIR=$(GUI_TARGET_DIR) $(CARGO) clippy --manifest-path gui-tauri/src-tauri/Cargo.toml --all-targets -- -D warnings

clippy-full: clippy
	$(CARGO) clippy --manifest-path rust/earthmesh_delivery/Cargo.toml --all-targets $(CLI_FEATURES) -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_inputs/Cargo.toml --all-targets $(CLI_FEATURES) -- -D warnings
	$(CARGO) clippy --manifest-path rust/earthmesh_cli/Cargo.toml --all-targets $(CLI_FEATURES) -- -D warnings

# Fast regression gate: no NetCDF, no GUI — pure Rust crates only. Used by CI's
# `fast` job and as the quick local loop. Builds in seconds (no netcdf-c/HDF5).
test-fast:
	$(CARGO) test --workspace --exclude earthmesh_cli --exclude earthmesh_delivery --exclude earthmesh_inputs --all-targets

# The same tests as test-fast through cargo-nextest, as CI's fast job runs
# them: each test in its own process, every binary in one parallel pool, and
# every failure reported. Needs cargo-nextest (https://nexte.st).
nextest-fast:
	$(CARGO) nextest run --workspace --exclude earthmesh_cli --exclude earthmesh_delivery --exclude earthmesh_inputs --all-targets --no-fail-fast

check-active-taskbook:
	python3 scripts/check_active_taskbook.py .

check-gui-js:
	node scripts/check_gui_js.js

# `grep -r --include`, not `rg`: with ripgrep absent every `if rg ...` took its
# false branch, so this target printed three "command not found" lines and
# exited 0. A gate that reports success while checking nothing is worse than no
# gate, and this one guards `release-check`.
#
# `--exclude-dir=target` because grep, unlike ripgrep, does not read
# .gitignore: without it the build directories supply six matches of their own
# and the real three are lost among them.
EM_ARCH_GREP = grep -rn --include='*.rs' --exclude-dir=target
EM_ARCH_OUT = /tmp/earthmesh_architecture_hits

# grep says 0 for "found", 1 for "not found", and 2 or more for "I could not
# look". The first version of this target treated every non-zero the same, so a
# missing tool read as a clean result -- which is how it passed for months while
# checking nothing. Anything above 1 is now a failure of the gate itself.
# Unlike the special builtin :, printf lets dash handle redirection failures.
define em_arch_verdict
if [ "$$status" -eq 0 ]; then \
	cat "$$tmp" > "$(EM_ARCH_OUT)" || { echo "check-architecture: cannot write $(EM_ARCH_OUT)"; rm -f "$$tmp"; exit 1; }; \
	cat "$(EM_ARCH_OUT)"; echo '$(1)'; rm -f "$$tmp"; exit 1; \
elif [ "$$status" -eq 1 ]; then \
	printf '%s' '' > "$(EM_ARCH_OUT)" || { echo "check-architecture: cannot write $(EM_ARCH_OUT)"; rm -f "$$tmp"; exit 1; }; rm -f "$$tmp"; \
else \
	echo "check-architecture: grep exited $$status, so it checked nothing"; rm -f "$$tmp"; exit 1; \
fi
endef

check-architecture:
	@command -v grep >/dev/null || { echo 'check-architecture needs grep and cannot find it'; exit 1; }
	@tmp=$$(mktemp /tmp/earthmesh_architecture_hits.XXXXXX) || exit 1; \
		$(EM_ARCH_GREP) -E '^[[:space:]]*pub use .*\*' rust > "$$tmp" 2>/dev/null; status=$$?; \
		$(call em_arch_verdict,wildcard public re-exports are forbidden)
	@tmp=$$(mktemp /tmp/earthmesh_architecture_hits.XXXXXX) || exit 1; \
		$(EM_ARCH_GREP) -F '#[deprecated' rust > "$$tmp" 2>/dev/null; status=$$?; \
		$(call em_arch_verdict,deprecated compatibility facades are forbidden)
	@# Reject source-origin labels/modules, not numerical reference values or file-format keys.
	@tmp=$$(mktemp /tmp/earthmesh_architecture_hits.XXXXXX) || exit 1; \
		$(EM_ARCH_GREP) -iE '(^|[^[:alnum:]])((fortran|v2|source[-_ ]origin)[-_ ]+reference|reference[-_ ]+(fortran|v2|source[-_ ]origin))([^[:alnum:]]|$$)|(^|[^[:alnum:]_])mod[[:space:]]+(r#)?reference([_[:space:];{]|$$)' rust > "$$tmp" 2>/dev/null; status=$$?; \
		$(call em_arch_verdict,source-origin reference naming is forbidden)
	@python3 scripts/check_architecture.py .

check-architecture-selftest:
	python3 -B scripts/test_check_architecture.py

check-mesh-quality-views:
	CARGO="$(CARGO)" scripts/check_mesh_quality_views.sh

test-gui: check-gui-js
	CARGO_TARGET_DIR=$(GUI_TARGET_DIR) $(CARGO) test --manifest-path gui-tauri/src-tauri/Cargo.toml --all-targets

.PHONY: test-gui-sidecar
test-gui-sidecar:
	$(CARGO) build --manifest-path $(CLI_MANIFEST) --bin earthmesh_cli $(CLI_FEATURES)
	EARTHMESH_TEST_CLI_BIN="$(abspath $(CARGO_TARGET_DIR))/debug/earthmesh_cli" \
		CARGO_TARGET_DIR=$(GUI_TARGET_DIR) $(CARGO) test --manifest-path gui-tauri/src-tauri/Cargo.toml --lib \
		-- --ignored --exact tests::cvsm_mpas_cdf5_real_sidecar_run_emits_cdf5_mesh_and_certificate

# Full crate tests (includes cli with static-netcdf — slow first build).
test: test-fast
	$(CARGO) test --manifest-path rust/earthmesh_delivery/Cargo.toml --all-targets $(CLI_FEATURES)
	$(CARGO) test --manifest-path rust/earthmesh_inputs/Cargo.toml --all-targets $(CLI_FEATURES)
	$(CARGO) test --manifest-path rust/earthmesh_cli/Cargo.toml --all-targets $(CLI_FEATURES)

# Fixture-backed slow tests require EARTHMESH_LANDTYPE, defaulting to the
# repository input/landtype_igbp_update.nc. Missing data is a hard failure.
test-slow:
	$(CARGO) test --manifest-path rust/earthmesh_mesh/Cargo.toml -- --ignored
	$(CARGO) test --manifest-path rust/earthmesh_refine_method_c/Cargo.toml -- --ignored --skip replay_dumped_passes
	$(CARGO) test --manifest-path rust/earthmesh_cli/Cargo.toml --test mkgrd_mask_restart $(CLI_FEATURES) -- --ignored
	CARGO="$(CARGO)" CLI_FEATURES="$(CLI_FEATURES)" scripts/run_slow_fixture_e2e.sh
	$(CARGO) test --manifest-path rust/earthmesh_cli/Cargo.toml --test mkgrd_gridinit $(CLI_FEATURES) run_mkgrd_gridinit_global_matches_canonical_nxp64_gridfile_fixture -- --ignored

test-full: check-method-c-neighbors test test-gui test-slow

# External production-data gate. Kept separate from ordinary CI because it
# requires the mounted MERIT-Hydro/CaMa datasets and a production gridfile.
test-real-hydro:
	CARGO="$(CARGO)" scripts/run_real_hydro_e2e.sh

release-full-real: test-full test-real-hydro

# Release fast gate: format + no-netcdf crates. Run before tagging a release; the
# full gate adds `make test-full` (GUI + CLI/static-netcdf + ignored slow tests) on top.
release-check: check-architecture fmt test-fast
	@echo 'Release fast gate PASSED: fmt clean + all non-CLI Rust crates green.'
	@echo 'Full gate (needs NetCDF): make test-full'

# End-to-end acceptance on real meshes: run the case, measure quality, assert
# every field, and re-run to prove the bytes repeat. Slower than the unit gates
# and not part of them; run before releasing a refinement change.
regression-boundary:
	bash scripts/run_refinement_boundary_regression.sh

regression-basin-hole:
	bash scripts/run_basin_hole_regression.sh

regression: regression-boundary regression-basin-hole
	@echo 'End-to-end regressions PASSED: polar/dateline boundaries + basin hole.'

check-method-c-neighbors:
	bash rust/earthmesh_mesh/scripts/check-method-c-neighbors.sh

clean:
	$(CARGO) clean --manifest-path $(CLI_MANIFEST)
	rm -f $(EXECUTABLE) logmake logmake_gnu logmake_rust *.o *.mod
	@echo 'Clean complete.'
