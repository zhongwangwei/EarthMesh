use std::io;

use earthmesh_core::EarthmeshConfig;

use crate::{
    native_grid_refinement_requested, native_grid_surface_global_expansion_requested,
    read_native_grid_mdomain,
};

pub(crate) fn refine_pipeline_refine_dispatch_requested(
    contents: &str,
    config: &EarthmeshConfig,
) -> io::Result<bool> {
    if !matches!(
        config.mesh_type.trim(),
        "atmos" | "atmosmesh" | "landmesh" | "oceanmesh" | "LOCmesh" | "earthmesh"
    ) {
        return Ok(false);
    }
    let native_surface_global_expansion =
        native_grid_surface_global_expansion_requested(contents, config.mesh_type.trim())?;
    let native_refine_regions_requested =
        native_grid_refinement_requested(contents, config.mesh_type.trim())?;
    let native_mdomain = read_native_grid_mdomain(contents)?;
    let compatibility_specified_refine = config.refine;
    // An explicitly selected certified backend also owns the uniform mother
    // grid. Disabled refinement must not silently select Method-C instead.
    //
    // Resolve the name through the same parser the config validator uses: an
    // unknown backend is an error here, not "not certified" (audit A21). The
    // shipped pipeline validates first, but a caller that skips validation must
    // not silently take the non-certified route (the guide §11.37 shape).
    let backend = earthmesh_refine::RefinementBackend::from_engine_str(
        &config.refine_backend.trim().to_ascii_lowercase(),
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "unsupported refine_backend {}; expected method_c, red_green, certified, cvsm, stretch, or icon_nest",
                config.refine_backend
            ),
        )
    })?;
    let certified_mother = matches!(
        backend,
        earthmesh_refine::RefinementBackend::Certified | earthmesh_refine::RefinementBackend::Cvsm
    );
    Ok(native_mdomain.is_some()
        || native_surface_global_expansion
        || native_refine_regions_requested
        || compatibility_specified_refine
        || certified_mother)
}
