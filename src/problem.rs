use std::f32::consts::PI;
use std::time::Instant;

use crate::cancel::CancelToken;
use crate::diff::n2f_go;
use crate::diff2::{DiffractionContext, IncidentBeam};
use crate::field::{Ampl, AmplMatrix};
// use crate::geom::load_geom;
use crate::multiproblem::{init_result, load_settings_or_default};
use crate::powers::Powers;
use crate::settings::{default_e_perp, default_prop, BATCH_SIZE_MULTIPLIER};
use crate::{
    beam::{Beam, BeamVariant, DefaultBeamVariant},
    diff::Mapping,
    field::Field,
    geom::{Face, Geom},
    orientation, output,
    recording::{BeamEvent, RecordedOutput, Recording},
    result::{GOComponent, Mueller, Results},
    settings::Settings,
    timing::StageTimings,
    zones::ZoneType,
};

use anyhow::Result;
use log::debug;
use nalgebra::{Complex, Point3};
use pyo3::prelude::*;
#[cfg(feature = "stub-gen")]
use pyo3_stub_gen::derive::*;
use rayon::prelude::*;
use std::collections::BinaryHeap;

/// A beam in the near-field queue, ordered by power (BinaryHeap pops the strongest).
#[derive(Debug, Clone)]
pub struct QueuedBeam(pub Beam);

impl PartialEq for QueuedBeam {
    fn eq(&self, other: &Self) -> bool {
        self.0.power().total_cmp(&other.0.power()).is_eq()
    }
}
impl Eq for QueuedBeam {}
impl PartialOrd for QueuedBeam {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for QueuedBeam {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.power().total_cmp(&other.0.power())
    }
}

#[cfg(test)]
mod tests {

    use super::*;

    #[test]
    fn backscatter_params_computed() {
        // Use default config
        let settings =
            crate::settings::load_default_config().expect("Failed to load default config");
        let geoms = Geom::load(
            "./examples/data/hex.obj",
            vec![crate::settings::DEFAULT_PARTICLE_REFR_INDEX],
        )
        .expect("load geom");
        let mut geom = geoms[0].clone();
        init_geom(&mut geom);

        let mut problem = Problem::new(geom, Some(settings)).unwrap();
        let euler = crate::orientation::Euler::new(30.0, 30.0, 0.0);
        problem
            .run(Some(&euler), &CancelToken::noop())
            .expect("run");

        let result = &problem.result;

        // Check that backward zone is populated
        let backward_zone = result.zones.backward_zone();
        assert!(
            backward_zone.is_some(),
            "backward zone should exist after solve"
        );

        let bs = backward_zone.unwrap().field_2d.first().unwrap();
        // S11 should be positive for any scattering
        assert!(
            bs.mueller_total[(0, 0)] > 0.0,
            "Total S11 should be positive"
        );

        // Check that backscatter params are computed
        assert!(
            result
                .params
                .backscatter_cross(&GOComponent::Total)
                .is_some(),
            "BackscatterCross should be computed"
        );
        assert!(
            result.params.lidar_ratio(&GOComponent::Total).is_some(),
            "LidarRatio should be computed"
        );
        assert!(
            result
                .params
                .depolarization_ratio(&GOComponent::Total)
                .is_some(),
            "DepolarizationRatio should be computed"
        );

        // Sanity checks on values
        let bs_cross = result
            .params
            .backscatter_cross(&GOComponent::Total)
            .unwrap();
        let lidar = result.params.lidar_ratio(&GOComponent::Total).unwrap();
        let depol = result
            .params
            .depolarization_ratio(&GOComponent::Total)
            .unwrap();

        assert!(bs_cross > 0.0, "BackscatterCross should be positive");
        assert!(lidar > 0.0, "LidarRatio should be positive");
        assert!(
            depol >= 0.0 && depol <= 1.0,
            "DepolarizationRatio should be in [0, 1], got: {}",
            depol
        );
    }
}

/// Chunk size for parallel iteration over far-field bins. Sized so small
/// binning schemes run as a single (effectively sequential) chunk while
/// large schemes still split into enough chunks to parallelise well.
const FAR_FIELD_CHUNK: usize = 1024;

/// Output from propagating a single beam, used to collect results from parallel propagation.
struct PropagationOutput {
    powers: Powers,
    new_beams: Vec<Beam>,
    out_beams: Vec<Beam>,
    ext_diff_beams: Vec<Beam>,
}

/// A solvable physics problem.
#[cfg_attr(feature = "stub-gen", gen_stub_pyclass)]
#[pyclass(module = "goad._goad")]
#[derive(Debug, Clone)] // Added Default derive
pub struct Problem {
    pub base_geom: Geom,                // original geometry
    pub geom: Geom,                     // geometry to trace beams in
    pub beam_queue: BinaryHeap<QueuedBeam>, // beams awaiting near-field propagation, strongest first
    pub out_beam_queue: Vec<Beam>,      // beams awaiting diffraction
    pub ext_diff_beam_queue: Vec<Beam>, // beams awaiting external diffraction
    pub settings: Settings,             // runtime settings
    pub result: Results,                // results of the problem
    pub timings: StageTimings,          // stage wall times for the last run
    max_dimension: Option<f32>,         // max dimension in working units, cached on first init()
    beam_area_threshold: f32,           // area truncation threshold, set in init()
}

#[cfg_attr(feature = "stub-gen", gen_stub_pymethods)]
#[pymethods]
impl Problem {
    #[new]
    #[pyo3(signature = (geom, settings = None))]
    fn py_new(geom: Geom, settings: Option<Settings>) -> PyResult<Self> {
        Problem::new(geom, settings).map_err(|e| {
            pyo3::exceptions::PyValueError::new_err(format!("Failed to create Problem: {}", e))
        })
    }

    /// Setter function for the problem settings
    #[setter]
    pub fn set_settings(&mut self, settings: Settings) {
        self.settings = settings;
    }

    /// Getter function for the problem settings
    #[getter]
    pub fn get_settings(&self) -> Settings {
        self.settings.clone()
    }

    /// Getter function for the geometry
    #[getter]
    pub fn get_geom(&self) -> Geom {
        self.geom.clone()
    }

    pub fn py_solve(&mut self) -> PyResult<()> {
        self.reset();

        // println!("{:#?}", self.settings);

        let euler = match self.settings.orientation.scheme {
            orientation::Scheme::Discrete { ref eulers } => &eulers[0].clone(),
            _ => {
                panic!("Python solve is only supperted for discrete orientation scheme")
            }
        };

        if let Err(err) = self.run(Some(&euler), &CancelToken::noop()) {
            log::error!("Error running problem (will skip this solve): {}", err);
        }

        Ok(())
    }

    pub fn py_print_stats(&self) -> PyResult<()> {
        log::info!("{}", self.result.powers);
        Ok(())
    }

    /// Get the results object
    #[getter]
    pub fn get_results(&self) -> Results {
        self.result.clone()
    }
}

impl Problem {
    /// Creates a new `Problem` from optional `Geom` and `Settings`.
    /// If settings not provided, loads from config file.
    /// If geom not provided, loads from file using settings.geom_name.
    pub fn new(mut geom: Geom, settings: Option<Settings>) -> Result<Self> {
        let settings = load_settings_or_default(settings);
        // let mut geom = match geom {
        //     Some(g) => g,
        //     None => load_geom(&settings.geom_name).map_err(|e| {
        //         anyhow::anyhow!(
        //             "Failed to load geometry file '{}': {}",
        //             settings.geom_name,
        //             e
        //         )
        //     })?,
        // };
        init_geom(&mut geom);
        let result = init_result(&settings);

        Ok(Self {
            base_geom: geom.clone(),
            geom,
            beam_queue: BinaryHeap::new(),
            out_beam_queue: vec![],
            ext_diff_beam_queue: vec![],
            settings,
            result,
            timings: StageTimings::default(),
            max_dimension: None,
            beam_area_threshold: 0.0,
        })
    }

    /// Resets the problem.
    pub fn reset(&mut self) {
        self.beam_queue.clear();
        self.out_beam_queue.clear();
        self.ext_diff_beam_queue.clear();
        self.result = init_result(&self.settings);
        self.geom.clone_from(&self.base_geom);
        self.timings.reset();
    }

    /// Initialises the geometry and scales it.
    pub fn init(&mut self) {
        // Apply geometry scaling if set
        if let Some(scale) = &self.settings.geom_scale {
            self.geom.vector_scale(scale);
        }
        // Apply distortion if set
        if let Some(distortion) = self.settings.distortion {
            let _ = self.geom.distort(distortion, self.settings.seed);
        }
        self.geom.recentre();
        self.geom.rescale(&mut self.settings.scale);

        // Beam area truncation threshold: a fraction of D^2, where D is the
        // particle maximum dimension in the rescaled working units. Beams
        // with face area below this are truncated as insignificant relative
        // to the particle as a whole. D is identical every run (reset()
        // restores base_geom and the transforms above are deterministic),
        // so it is measured once and cached.
        if self.max_dimension.is_none() {
            self.max_dimension = Some(self.geom.max_dimension());
        }
        let max_dimension = self.max_dimension.unwrap();
        self.beam_area_threshold = self.settings.beam_area_threshold_fac * max_dimension.powi(2);
    }

    /// Illuminates the problem with a basic initial beam.
    pub fn illuminate(&mut self) -> Result<()> {
        let scale = self.settings.get_scale()?;
        let scaled_wavelength = self.settings.wavelength * scale;

        let beam = basic_initial_beam(
            &self.geom,
            scaled_wavelength,
            self.settings.medium_refr_index,
        )?;

        self.beam_queue.push(QueuedBeam(beam));
        Ok(())
    }

    /// Creates a new `Problem` from a `Geom` and an initial `Beam`.
    pub fn new_with_field(geom: Geom, beam: Beam) -> Self {
        let settings = load_settings_or_default(None);
        let result = init_result(&settings);
        // This constructor bypasses init(), so measure the geometry as given.
        let max_dimension = geom.max_dimension();
        let beam_area_threshold = settings.beam_area_threshold_fac * max_dimension.powi(2);

        Self {
            base_geom: geom.clone(),
            geom,
            beam_queue: BinaryHeap::from(vec![QueuedBeam(beam)]),
            out_beam_queue: vec![],
            ext_diff_beam_queue: vec![],
            settings,
            result,
            timings: StageTimings::default(),
            max_dimension: Some(max_dimension),
            beam_area_threshold,
        }
    }

    /// Solve far field for a single zone.
    ///
    /// Determines coherence based on zone type:
    /// - Forward zones: always coherent (optical theorem)
    /// - Other zones: respect global coherence setting
    fn solve_far_zone(&mut self, component: GOComponent, zone_idx: usize) {
        let (mapping, fov_factor) = match component {
            GOComponent::Beam => (self.settings.mapping, self.settings.fov_factor),
            GOComponent::ExtDiff => (Mapping::ApertureDiffraction, None),
            GOComponent::Total => {
                panic!("No such beam queue exists for GOComponent: {:?}", component)
            }
        };

        // Forward zones are always coherent (optical theorem)
        let use_coherence = match self.result.zones.all()[zone_idx].zone_type {
            ZoneType::Forward => true,
            _ => self.settings.coherence,
        };

        match mapping {
            Mapping::ApertureDiffraction => {
                self.solve_far_zone_diffraction(component, zone_idx, fov_factor, use_coherence)
            }
            Mapping::GeometricOptics => {
                self.solve_far_zone_go(component, zone_idx, use_coherence)
            }
        }
    }

    /// Far-field aperture diffraction for one zone, iterated bin-major.
    ///
    /// Per-beam setup is hoisted into `DiffractionContext`s, then each output
    /// bin accumulates the contributions of all beams and is written exactly
    /// once. This keeps memory traffic at O(bins) regardless of beam count
    /// and avoids allocating per-beam dense buffers.
    fn solve_far_zone_diffraction(
        &mut self,
        component: GOComponent,
        zone_idx: usize,
        fov_factor: Option<f32>,
        use_coherence: bool,
    ) {
        let incident = IncidentBeam {
            e_perp: default_e_perp(), // to match basic_initial_beam
            prop: default_prop(),
        };
        let queue = match component {
            GOComponent::Beam => &self.out_beam_queue,
            GOComponent::ExtDiff => &self.ext_diff_beam_queue,
            GOComponent::Total => {
                panic!("No such beam queue exists for GOComponent: {:?}", component)
            }
        };
        let contexts: Vec<DiffractionContext> = queue
            .iter()
            .filter_map(|beam| match &beam.face {
                Face::Simple(..) => DiffractionContext::new(beam, &incident, fov_factor).ok(),
                Face::Complex { interiors, .. } => {
                    log::warn!("face with {} holes not supported yet", interiors.len());
                    None
                }
            })
            .collect();

        if contexts.is_empty() {
            return;
        }

        let zone = &mut self.result.zones.all_mut()[zone_idx];
        zone.field_2d
            .par_chunks_mut(FAR_FIELD_CHUNK)
            .for_each(|chunk| {
                for field in chunk {
                    if use_coherence {
                        // Coherent: accumulate amplitudes, then convert to Mueller
                        let mut acc = Ampl::zeros();
                        for context in &contexts {
                            acc += context.contribution(&field.bin);
                        }
                        match component {
                            GOComponent::Beam => {
                                field.ampl_beam += acc;
                                field.mueller_beam = field.ampl_beam.to_mueller();
                            }
                            GOComponent::ExtDiff => {
                                field.ampl_ext += acc;
                                field.mueller_ext = field.ampl_ext.to_mueller();
                            }
                            GOComponent::Total => unreachable!(),
                        }
                    } else {
                        // Incoherent: convert each beam to Mueller, then sum
                        let mut acc = Mueller::zeros();
                        for context in &contexts {
                            acc += context.contribution(&field.bin).to_mueller();
                        }
                        match component {
                            GOComponent::Beam => field.mueller_beam += acc,
                            GOComponent::ExtDiff => field.mueller_ext += acc,
                            GOComponent::Total => unreachable!(),
                        }
                    }
                }
            });
    }

    /// Geometric-optics far-field mapping for one zone.
    ///
    /// Each beam maps to a single bin, so this is a sparse sequential
    /// scatter rather than a per-bin gather.
    fn solve_far_zone_go(&mut self, component: GOComponent, zone_idx: usize, use_coherence: bool) {
        let queue = match component {
            GOComponent::Beam => &self.out_beam_queue,
            GOComponent::ExtDiff => &self.ext_diff_beam_queue,
            GOComponent::Total => {
                panic!("No such beam queue exists for GOComponent: {:?}", component)
            }
        };

        let zone = &mut self.result.zones.all_mut()[zone_idx];
        for beam in queue {
            for (n, ampl) in n2f_go(&zone.scheme, &zone.bins, beam) {
                let field = &mut zone.field_2d[n];
                if use_coherence {
                    match component {
                        GOComponent::Beam => {
                            field.ampl_beam += ampl;
                            field.mueller_beam = field.ampl_beam.to_mueller();
                        }
                        GOComponent::ExtDiff => {
                            field.ampl_ext += ampl;
                            field.mueller_ext = field.ampl_ext.to_mueller();
                        }
                        GOComponent::Total => unreachable!(),
                    }
                } else {
                    match component {
                        GOComponent::Beam => field.mueller_beam += ampl.to_mueller(),
                        GOComponent::ExtDiff => field.mueller_ext += ampl.to_mueller(),
                        GOComponent::Total => unreachable!(),
                    }
                }
            }
        }
    }

    /// Combine beam and ext_diff components for a zone.
    fn combine_far_zone(&mut self, zone_idx: usize) {
        let zone = &mut self.result.zones.all_mut()[zone_idx];
        let use_coherence = match zone.zone_type {
            ZoneType::Forward => true,
            _ => self.settings.coherence,
        };

        zone.field_2d
            .par_chunks_mut(FAR_FIELD_CHUNK)
            .for_each(|chunk| {
                for field in chunk {
                    if use_coherence {
                        field.ampl_total = field.ampl_beam + field.ampl_ext;
                        field.mueller_total = field.ampl_total.to_mueller();
                    } else {
                        field.mueller_total = field.mueller_beam + field.mueller_ext;
                    }
                }
            });
    }

    /// Solves the far field problem by mapping the near field either by geometric optics or aperture diffraction. Optionally, choose to consider coherence between beams.
    pub fn solve_far(&mut self, cancel: &CancelToken) -> Result<()> {
        // Process each zone
        let num_zones = self.result.zones.len();
        for zone_idx in 0..num_zones {
            cancel.check()?;
            self.solve_far_zone(GOComponent::ExtDiff, zone_idx);
            self.solve_far_zone(GOComponent::Beam, zone_idx);
            self.combine_far_zone(zone_idx);
        }
        Ok(())
    }
    /// Solve an entire problem by tracing beams in the near field, then mapping to the far field, and finally converting to 1D mueller matrices
    pub fn solve(&mut self, cancel: &CancelToken) -> Result<()> {
        debug!("solving near-field problem");
        let start = Instant::now();
        self.solve_near(cancel)?;
        self.timings.near_field += start.elapsed();

        debug!("solving far-field problem");
        let start = Instant::now();
        self.solve_far(cancel)?;
        self.timings.far_field += start.elapsed();

        debug!("computing 1d-mueller matrices");
        let start = Instant::now();
        self.mueller_to_1d();
        self.timings.mueller_1d += start.elapsed();

        debug!("computing parameters");
        let start = Instant::now();
        self.compute_params();
        self.timings.params += start.elapsed();
        Ok(())
    }

    pub fn compute_params(&mut self) {
        let _ = self.result.compute_params(self.settings.wavelength);
    }

    pub fn mueller_to_1d(&mut self) {
        self.result.mueller_to_1d();
    }

    pub fn run(&mut self, euler: Option<&orientation::Euler>, cancel: &CancelToken) -> Result<()> {
        self.timings.reset();
        self.init();
        match euler {
            Some(euler) => {
                self.orient(euler)?;
            }
            None => {
                // No rotation
            }
        }
        self.illuminate()?;
        self.solve(cancel)?;
        Ok(())
    }

    /// Trace beams to solve the near-field problem using parallel batch propagation.
    pub fn solve_near(&mut self, cancel: &CancelToken) -> Result<()> {
        let batch_size = rayon::current_num_threads() * BATCH_SIZE_MULTIPLIER;

        loop {
            cancel.check()?;
            if self.beam_queue.is_empty() || self.cutoff_reached() {
                self.tally_remaining()?;
                break;
            }

            let batch = self.drain_batch(batch_size);
            let results = self.propagate_batch(batch)?;
            self.merge_batch(results);
        }
        Ok(())
    }

    /// Check if the output/input power ratio exceeds the cutoff.
    fn cutoff_reached(&self) -> bool {
        let input = self.result.powers.input;
        let output = self.result.powers.output;
        input > 0.0 && output / input > self.settings.cutoff
    }

    /// Add remaining beam queue power to truncation tally.
    fn tally_remaining(&mut self) -> Result<()> {
        let scale = self.settings.get_scale()?;
        self.result.powers.trnc_cop += self
            .beam_queue
            .iter()
            .map(|b| b.0.power() / scale.powi(2))
            .sum::<f32>();
        Ok(())
    }

    /// Pop up to `n` highest-power beams from the queue.
    fn drain_batch(&mut self, n: usize) -> Vec<Beam> {
        let mut batch: Vec<Beam> = (0..n.min(self.beam_queue.len()))
            .map(|_| self.beam_queue.pop().unwrap().0)
            .collect();
        batch.reverse(); // ascending power, as before
        batch
    }

    /// Propagate a batch of beams in parallel using per-thread geom clones.
    /// Returns `Err` if the Initial illumination beam fails to propagate, so the
    /// caller can abandon the orientation rather than silently producing zero-power results.
    fn propagate_batch(&self, batch: Vec<Beam>) -> Result<Vec<PropagationOutput>> {
        let geom = &self.geom;
        let settings = &self.settings;
        let area_threshold = self.beam_area_threshold;

        batch
            .into_par_iter()
            .map_init(
                || geom.clone(),
                |thread_geom, mut beam| {
                    Self::propagate_single(&mut beam, thread_geom, settings, area_threshold)
                },
            )
            .collect::<Result<Vec<_>>>()
    }

    /// Panic if a beam's clip-area mismatch accounts for more energy than the beam itself
    /// carried going into clipping - this should never happen since trnc_clip is meant to
    /// track a small area-accounting discrepancy for that one beam, not manufacture power.
    fn check_trnc_clip_bound(beam: &Beam, trnc_clip_contribution: f32, scale2: f32) {
        let beam_power_in = beam.power() / scale2;
        debug_assert!(
            trnc_clip_contribution.abs() <= 2.0 * beam_power_in.abs(),
            "trnc_clip contribution ({}) exceeds 2x beam power in ({}) for beam id={} rec_count={} tir_count={} clipping_area={:?} csa={}",
            trnc_clip_contribution,
            beam_power_in,
            beam.id,
            beam.rec_count,
            beam.tir_count,
            beam.clipping_area,
            beam.csa(),
        );
    }

    /// Power lost to clip-area mismatch: the fraction of the beam's cross
    /// section that the clip failed to account for, times the beam's power.
    /// Positive when area went missing, negative when overlapping geometry
    /// produced surplus area. Returns zero when the clip never completed
    /// (that beam's power is already fully tallied in `clip_err`).
    fn trnc_clip_power(beam: &Beam, scale2: f32) -> f32 {
        let Some(clipping_area) = beam.clipping_area else {
            return 0.0;
        };
        let csa = beam.csa();
        if csa <= 0.0 {
            return 0.0;
        }
        (csa - clipping_area) / csa * beam.power() / scale2
    }

    /// Propagate a single beam and return categorised outputs.
    fn propagate_single(
        beam: &mut Beam,
        geom: &mut Geom,
        settings: &Settings,
        area_threshold: f32,
    ) -> Result<PropagationOutput> {
        let scale = settings.get_scale()?;
        let scale2 = scale.powi(2);
        let mut powers = Powers::new();

        let outputs =
            Self::propagate_with_checks(beam, geom, settings, area_threshold, &mut powers)?;

        powers.absorbed += beam.absorbed_power / scale2;
        powers.interface_mixed += beam.interface_mixed / scale2;
        let trnc_clip_contribution = Self::trnc_clip_power(beam, scale2);
        Self::check_trnc_clip_bound(beam, trnc_clip_contribution, scale2);
        powers.trnc_clip += trnc_clip_contribution;

        Ok(Self::categorise_outputs(beam, outputs, powers, scale2))
    }

    /// Apply threshold checks, then propagate if the beam passes.
    /// Errors from the Initial beam's propagation are propagated as `Err` so the
    /// orientation can be marked as failed; errors from default/TIR beams are
    /// absorbed into the `clip_err` truncation counter, since per-beam clip
    /// failures shouldn't kill an otherwise-successful orientation.
    fn propagate_with_checks(
        beam: &mut Beam,
        geom: &mut Geom,
        settings: &Settings,
        area_threshold: f32,
        powers: &mut Powers,
    ) -> Result<Vec<Beam>> {
        let Some(scale) = settings.scale else {
            return Err(anyhow::anyhow!("scale is not set"));
        };

        let scale2 = scale.powi(2);

        if let BeamVariant::Initial = beam.variant {
            let (outputs, ..) =
                beam.propagate(geom, settings.medium_refr_index, area_threshold)?;
            return Ok(outputs);
        }

        if beam.power() < settings.beam_power_threshold * scale2 {
            powers.trnc_energy += beam.power() / scale2;
            return Ok(Vec::new());
        }

        if beam.face.data().area.unwrap() < area_threshold {
            powers.trnc_area += beam.power() / scale2;
            return Ok(Vec::new());
        }

        if let BeamVariant::Default(DefaultBeamVariant::Tir) = beam.variant {
            if beam.tir_count >= settings.max_tir {
                powers.trnc_ref += beam.power() / scale2;
                return Ok(Vec::new());
            }
            // TIR beams below max propagate immediately, skipping rec_count check
            return Ok(
                match beam.propagate(geom, settings.medium_refr_index, area_threshold) {
                    Ok((outputs, area_loss)) => {
                        powers.trnc_area += area_loss / scale2;
                        outputs
                    }
                    Err(_) => {
                        powers.clip_err += beam.power() / scale2;
                        Vec::new()
                    }
                },
            );
        }

        if beam.rec_count > settings.max_rec {
            powers.trnc_rec += beam.power() / scale2;
            return Ok(Vec::new());
        }

        Ok(
            match beam.propagate(geom, settings.medium_refr_index, area_threshold) {
                Ok((outputs, area_loss)) => {
                    powers.trnc_area += area_loss / scale2;
                    outputs
                }
                Err(e) => {
                    log::debug!(
                        "beam id={} rec_count={} tir_count={} failed to propagate, tallying power to clip_err: {:?}",
                        beam.id,
                        beam.rec_count,
                        beam.tir_count,
                        e
                    );
                    powers.clip_err += beam.power() / scale2;
                    Vec::new()
                }
            },
        )
    }

    /// Sort output beams into internal, outgoing, and ext-diff categories.
    fn categorise_outputs(
        input_beam: &Beam,
        outputs: Vec<Beam>,
        mut powers: Powers,
        scale2: f32,
    ) -> PropagationOutput {
        let mut new_beams = Vec::new();
        let mut out_beams = Vec::new();
        let mut ext_diff_beams = Vec::new();

        for output in outputs {
            let p = output.power() / scale2;
            match crate::beam::classify_output(&input_beam.variant, &output.variant) {
                Some(crate::beam::OutputKind::NearField) => {
                    if matches!(input_beam.variant, BeamVariant::Initial) {
                        powers.input += p;
                    }
                    new_beams.push(output);
                }
                Some(crate::beam::OutputKind::OutGoing) => {
                    powers.output += p;
                    out_beams.push(output);
                }
                Some(crate::beam::OutputKind::ExternalDiff) => {
                    powers.ext_diff += p;
                    ext_diff_beams.push(output);
                }
                None => {}
            }
        }

        PropagationOutput {
            powers,
            new_beams,
            out_beams,
            ext_diff_beams,
        }
    }

    /// Merge parallel propagation results back into the problem state.
    fn merge_batch(&mut self, results: Vec<PropagationOutput>) {
        for result in results {
            self.result.powers += result.powers;
            for beam in result.new_beams {
                self.insert_beam(beam);
            }
            for beam in result.out_beams {
                self.insert_outbeam(beam);
            }
            self.ext_diff_beam_queue.extend(result.ext_diff_beams);
        }
    }

    pub fn writeup(&self) {
        let output_manager = output::OutputManager::new(&self.settings, &self.result);
        let _ = output_manager.write_all();
    }

    /// Single-threaded near-field solve that captures every propagation
    /// event into a `Recording`. Populates `self.result.powers`,
    /// `self.out_beam_queue` and `self.ext_diff_beam_queue` exactly like
    /// `solve_near` — so a subsequent `solve_far` + `mueller_to_1d` +
    /// `compute_params` produces a full `Results` on top.
    ///
    /// Truncated beams (below thresholds, over caps, or producing no
    /// outputs) are accounted for in `Powers` but not recorded as events;
    /// their fate is implicit in the producing parent's `RecordedOutput`
    /// having no follow-up event.
    pub fn solve_near_with_recording(&mut self, cancel: &CancelToken) -> Result<Recording> {
        let mut recording = Recording::new();
        let scale = self.settings.get_scale()?;
        let scale2 = scale.powi(2);

        loop {
            cancel.check()?;
            if self.beam_queue.is_empty() || self.cutoff_reached() {
                self.tally_remaining()?;
                break;
            }

            let mut beam = self.beam_queue.pop().unwrap().0; // strongest first
            let input_snapshot = beam.clone(); // before propagate mutates it

            // Reuse production thresholding + propagation.
            let mut powers = Powers::new();
            let area_threshold = self.beam_area_threshold;
            let outputs = Self::propagate_with_checks(
                &mut beam,
                &mut self.geom,
                &self.settings,
                area_threshold,
                &mut powers,
            )?;
            powers.absorbed += beam.absorbed_power / scale2;
            powers.interface_mixed += beam.interface_mixed / scale2;
            let trnc_clip_contribution = Self::trnc_clip_power(&beam, scale2);
            Self::check_trnc_clip_bound(&beam, trnc_clip_contribution, scale2);
            powers.trnc_clip += trnc_clip_contribution;

            // Truncated / clip-err / produced-nothing beams: charge powers
            // but record no event.
            if outputs.is_empty() {
                self.result.powers += powers;
                continue;
            }

            // Tag each output in emission order for the recording, before
            // categorise_outputs consumes the vec into the production queues.
            let recorded_outputs: Vec<RecordedOutput> = outputs
                .iter()
                .filter_map(|o| {
                    crate::beam::classify_output(&input_snapshot.variant, &o.variant).map(|kind| {
                        RecordedOutput {
                            beam: o.clone(),
                            kind,
                        }
                    })
                })
                .collect();

            let categorised = Self::categorise_outputs(&beam, outputs, powers, scale2);

            recording.events.push(BeamEvent {
                id: recording.events.len(),
                input: input_snapshot,
                outputs: recorded_outputs,
            });

            // Merge — same dispatch as merge_batch, just for one result.
            self.result.powers += categorised.powers;
            for b in categorised.new_beams {
                self.insert_beam(b);
            }
            for b in categorised.out_beams {
                self.insert_outbeam(b);
            }
            self.ext_diff_beam_queue.extend(categorised.ext_diff_beams);
        }
        Ok(recording)
    }

    /// Full recorded equivalent of `run`. Mirrors the production pipeline
    /// (init → orient → illuminate → solve_near → solve_far → mueller_to_1d
    /// → compute_params), substituting the recording-aware near-field
    /// solve. On success `self.result` is a complete `Results` and the
    /// returned `Recording` holds the captured beam tree.
    pub fn run_with_recording(
        &mut self,
        euler: Option<&orientation::Euler>,
        cancel: &CancelToken,
    ) -> Result<Recording> {
        self.init();
        if let Some(e) = euler {
            self.orient(e)?;
        }
        self.illuminate()?;
        let recording = self.solve_near_with_recording(cancel)?;
        self.solve_far(cancel)?;
        self.mueller_to_1d();
        self.compute_params();
        Ok(recording)
    }

    /// Inserts a beam into the beam queue such that beams with greatest power
    /// are prioritised for dequeueing. Order is ascending because beams are
    /// process by popping.
    pub fn insert_beam(&mut self, beam: Beam) {
        self.beam_queue.push(QueuedBeam(beam));
    }

    /// Inserts a beam into the outbeam queue such that beams with greatest power
    /// are prioritised for dequeueing. Order is descending because outbeams are
    /// process sequentially.
    pub fn insert_outbeam(&mut self, beam: Beam) {
        let pos = get_position_by_power(beam.power(), &self.out_beam_queue, false);
        self.out_beam_queue.insert(pos, beam);
    }

    pub fn orient(&mut self, euler: &orientation::Euler) -> Result<()> {
        self.geom
            .euler_rotate(euler, self.settings.orientation.euler_convention)
    }
}

// /// Collects a 2d array as a list of lists.
// /// There is probably already a function for this in ndarray.
// pub fn collect_mueller(muellers: &[Mueller]) -> Vec<Vec<f32>> {
//     let mut mueller_list = Vec::new();
//     for mueller in muellers.iter() {
//         mueller_list.push(mueller.to_vec());
//     }
//     mueller_list
// }

/// Find the position to insert the beam using binary search.
fn get_position_by_power(value: f32, queue: &Vec<Beam>, ascending: bool) -> usize {
    queue
        .binary_search_by(|x| {
            let cmp = x
                .power()
                .partial_cmp(&value)
                .unwrap_or(std::cmp::Ordering::Equal);

            if ascending {
                cmp
            } else {
                cmp.reverse()
            }
        })
        .unwrap_or_else(|e| e)
}

/// Creates a basic initial beam for full illumination of the geometry along the z-axis.
fn basic_initial_beam(
    geom: &Geom,
    wavelength: f32,
    medium_refractive_index: Complex<f32>,
) -> Result<Beam> {
    const FAC: f32 = 1.1; // scale factor to stretch beam to cover geometry
    let bounds = geom.bounds();
    let (min, max) = (bounds.0.map(|v| v * FAC), bounds.1.map(|v| v * FAC));

    let clip_vertices = vec![
        Point3::new(max[0], max[1], max[2]),
        Point3::new(max[0], min[1], max[2]),
        Point3::new(min[0], min[1], max[2]),
        Point3::new(min[0], max[1], max[2]),
    ];

    let mut clip = Face::new_simple(clip_vertices, None, None)?;
    clip.data_mut().area = Some((max[0] - min[0]) * (max[1] - min[1]));
    let mut field = Field::new_identity(default_e_perp(), default_prop())?;

    // propagate field backwards so its as if the beam comes from z=0
    let dist = bounds.1[2] * FAC;
    let wavenumber = 2.0 * PI / wavelength;
    let arg = -dist * wavenumber * medium_refractive_index.re;
    field.wind(arg);

    let beam = Beam::new_from_field(clip, medium_refractive_index, field, wavelength);
    Ok(beam)
}

/// Initialises the geometry with the refractive indices from the settings.
/// In the future, this function will be extended to provide additional checks
/// to ensure the geometry is well-defined.
/// TO be moved to class method
pub fn init_geom(geom: &mut Geom) {
    // for shape in geom.shapes.iter_mut() {
    //     shape.refr_index = settings.particle_refr_index[0]; // default refr index is first value
    // }
    // for (i, refr_index) in settings.particle_refr_index.iter().enumerate() {
    //     if i >= geom.shapes.len() {
    //         break;
    //     }
    //     geom.shapes[i].refr_index = *refr_index;
    // }
    geom.recentre();
}
