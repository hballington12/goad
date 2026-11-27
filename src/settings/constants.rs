use nalgebra::{Complex, Vector3};

use super::{MuellerComponentConfig, OutputConfig};
use crate::{diff::Mapping, orientation::EulerConvention};
use std::path::PathBuf;

// ================================
// Computational/Physical Constants
// ================================

/// Minimum distance for vertices to be considered the same.
pub const VERTEX_MERGE_DISTANCE: f32 = 0.001;
/// Scaling factor for integer coordinates during clipping.
pub const CLIP_TOLERANCE: f32 = 1e16;
/// Minimum absolute value of the dot product of two vectors to be considered colinear.
pub const COLINEAR_THRESHOLD: f32 = 0.0001;

/// A bounce counts as total internal reflection when the transmitted
/// normal flux fraction `Re(kappa_t) / |kappa_t|` is below this value,
/// and no transmitted beam is spawned. For lossless media the fraction
/// is exactly zero above the critical angle (up to the ~3e-8 rounding
/// of the complex square root), so this reproduces the classical
/// angle-test TIR; for weakly absorbing media it keeps the behaviour
/// continuous as `n' -> 0` while admitting the genuine transmission
/// that exists for any `n' > 0` (no TIR in lossy media; see
/// docs/theory/lossy_media_beam_tracing.typ).
pub const TIR_FLUX_EPS: f32 = 1e-6;
/// Minimum vector length (in geometry units) to be considered non-degenerate.
pub const VEC_LENGTH_THRESHOLD: f32 = 0.001;
/// Minimum distance traversed by ray to intersection. Intersections closer than this are ignored.
pub const RAYCAST_MINIMUM_DISTANCE: f32 = 0.01;
/// Minimum depth (in working units, particle size about 2) by which a face must lie ahead of a beam face to be met by it.
pub const AHEAD_TOLERANCE: f32 = 1e-5;
/// Tolerance for diffraction computations, used to avoid divide by zero errors.
pub const DIFF_EPSILON: f32 = 1e-2;
/// Minimum dx or dy in diffraction computation.
pub const DIFF_DMIN: f32 = 1e-5;
/// Tolerance for kxx or kyy in diffraction computation.
pub const KXY_EPSILON: f32 = 1e-3;
/// Small perturbation for propagation distance to reduce errors in diffraction
pub const PROP_PERTURBATION: f32 = 1e-5;
/// Minimum Distortion factor for the geometry.
pub const MIN_DISTORTION: f32 = 1e-5;
/// Threshold for classification of direct forwards or backwards rays
pub const DIRECT_THRESHOLD: f32 = 1e-4;
/// Tolerance for planarity check in diffraction
pub const PLANARITY_TOLERANCE: f32 = 1e-2;
/// Tolerance for value matching in interval binning
pub const INTERVAL_IGNORE_TOLERANCE: f32 = 0.0001;
/// Tolerance for centered geometry
pub const CENTERED_GEOMETRY_TOLERANCE: f32 = 0.001;
/// Offset from 0 and 180 degrees for forward/backward zone bins.
/// Historically nonzero to sidestep numerical instability in the clamped
/// aperture-diffraction edge sum near the poles. The stable edge sum
/// (docs/theory/stable_fraunhofer_edge_sum.typ) is exact at the poles, so
/// the bins now sit at exactly 0 and 180 degrees.
pub const ZONE_THETA_OFFSET: f32 = 0.0;
/// Threshold on max(|kxx|, |kyy|) * r_max below which the aperture polygon
/// Fourier transform uses its analytic small-argument limit (signed area plus
/// first moments). See docs/theory/stable_fraunhofer_edge_sum.typ.
pub const POLYGON_FT_SMALL_ARG: f32 = 3e-3;
/// Tolerance for bounding box overlap check in clipping to handle floating-point precision
pub const BBOX_TOLERANCE: f32 = 0.01;
/// Multiplier for rayon thread count to determine near-field parallel batch size.
/// Larger values give rayon more work to steal but make cutoff checks less granular.
pub const BATCH_SIZE_MULTIPLIER: usize = 4;

// =============================
// Default Values for Python API
// =============================

/// Default wavelength in geometry units (532nm green laser)
pub const DEFAULT_WAVELENGTH: f32 = 0.532;
/// Default beam power threshold for ray termination
pub const DEFAULT_BEAM_POWER_THRESHOLD: f32 = 0.005;
/// Default beam area threshold factor. Beams with cross-sectional area below
/// `beam_area_threshold_fac * D^2` are truncated, where D is the maximum
/// dimension of the particle. This makes the truncation criterion scale with
/// particle size rather than wavelength: small beams are discarded when they
/// are insignificant relative to the particle as a whole. The default of 1e-5
/// is conservative, keeping energy conservation above ~90% even for open
/// aggregate geometries where D^2 greatly exceeds the mean projected area.
pub const DEFAULT_BEAM_AREA_THRESHOLD_FAC: f32 = 1e-5;
/// Default power cutoff fraction (0-1)
pub const DEFAULT_CUTOFF: f32 = 0.99;
/// Default medium refractive index (vacuum/air)
pub const DEFAULT_MEDIUM_REFR_INDEX_RE: f32 = 1.0;
pub const DEFAULT_MEDIUM_REFR_INDEX_IM: f32 = 0.0;
pub const DEFAULT_MEDIUM_REFR_INDEX: Complex<f32> =
    Complex::new(DEFAULT_MEDIUM_REFR_INDEX_RE, DEFAULT_MEDIUM_REFR_INDEX_IM);
/// Default particle refractive index (typical glass)
pub const DEFAULT_PARTICLE_REFR_INDEX_RE: f32 = 1.31;
pub const DEFAULT_PARTICLE_REFR_INDEX_IM: f32 = 0.0;
pub const DEFAULT_PARTICLE_REFR_INDEX: Complex<f32> = Complex::new(
    DEFAULT_PARTICLE_REFR_INDEX_RE,
    DEFAULT_PARTICLE_REFR_INDEX_IM,
);

/// Default maximum recursion depth
pub const DEFAULT_MAX_REC: i32 = 10;
/// Default maximum total internal reflections
pub const DEFAULT_MAX_TIR: i32 = 10;
/// Default number of theta bins
pub const DEFAULT_THETA_BINS: usize = 181;
/// Default number of phi bins
pub const DEFAULT_PHI_BINS: usize = 181;
/// Default Euler angle order for the discrete orientation scheme.
pub const DEFAULT_EULER_ORDER: EulerConvention = EulerConvention::ZYZ;
/// Default mapping from near to far-field
pub const DEFAULT_MAPPING: Mapping = Mapping::ApertureDiffraction;
/// Default coherence settings
pub const DEFAULT_COHERENCE: bool = true;
/// Default quiet mode (false = show progress bars)
pub const DEFAULT_QUIET: bool = true;
/// Minimum orientations before checking convergence (for stable SEM estimates)
pub const MIN_ORIENTATIONS: usize = 10;

// =================
// Default Functions
// =================

pub fn default_scale_factor() -> Option<f32> {
    None
}

pub fn default_e_perp() -> Vector3<f32> {
    Vector3::x()
}

pub fn default_prop() -> Vector3<f32> {
    -Vector3::z()
}

pub fn default_geom_scale() -> Option<Vec<f32>> {
    None
}

pub fn default_fov_factor() -> Option<f32> {
    None
}

pub fn default_directory() -> PathBuf {
    // Get current directory or default to a new PathBuf if it fails
    let current_dir = std::env::current_dir().unwrap_or_else(|_| PathBuf::new());

    // Find the next available run number by checking existing directories
    let mut run_number = 1;
    let mut run_dir;

    loop {
        let run_name = format!("run{:05}", run_number);
        run_dir = current_dir.join(&run_name);

        if !run_dir.exists() {
            break;
        }

        run_number += 1;

        // Safety check to prevent infinite loops in extreme cases
        if run_number > 99999 {
            log::warn!("Exceeded maximum run number. Using timestamp instead.");
            let timestamp = chrono::Local::now().format("%Y%m%d_%H%M%S");
            run_dir = current_dir.join(format!("run_{}", timestamp));
            break;
        }
    }

    run_dir
}

pub fn default_output_config() -> OutputConfig {
    OutputConfig {
        settings_json: true,
        mueller_2d: true,
        mueller_1d: true,
        mueller_components: MuellerComponentConfig {
            total: true,
            beam: true,
            external: true,
        },
    }
}

pub fn default_quiet() -> bool {
    DEFAULT_QUIET
}
