# TIAGO roadmap

Status: staged architecture plan, 2026-10-05; profile-inference section 2026-10-26; T6 and T7 2026-11-30. The October 2 VMEC++/magnetic
delivery remains the implemented baseline. This roadmap does not imply that
later items already exist.

## Rules

- Preserve the working VMEC++/DIAGNO-compatible path as a permanent reference.
- Extract abstractions only when a concrete second provider/diagnostic requires
  them.
- Keep exact/adjoint derivatives and finite-difference/pull-study oracles.
- Prefer matrix-free JVP/VJP composition over explicit full sensitivity
  matrices for large KIN6D states.
- Keep inference UQ distinct from forward numerical/model error.
- Do not introduce Python as a production dependency merely for inference.
- Reuse libneo for generic interchange/coil/field functionality. When TIAGO or
  KIN6D exposes a generic defect or missing reusable capability there, repair
  and test libneo upstream so all existing consumers can benefit; do not keep a
  private corrected implementation in TIAGO.

## T0 — retain the delivered magnetic reconstruction

Keep current vacuum/plasma diagnostics, response matrices, VMEC++ implicit
adjoint, LM solver, local covariance, xdiagno comparison and LI383/NCSX
benchmarks green. Resolve scientific defects in that path on their own merits;
do not block maintenance on future KIN6D work.

For shared libneo dependencies such as coil/field/interchange utilities, a
generic bug discovered here is a libneo task: reproduce it upstream, fix it
there, and re-run the TIAGO regression. This is part of ordinary maintenance,
not deferred KIN6D integration work.

## T1 — first provider seam, only with a real KIN6D consumer

Use the first native KIN6D Grad--Shafranov reconstruction as the trigger.
Factor the smallest interface that both VMEC++ and KIN6D need: solve/update,
provider state/observable view, parameter metadata, JVP/VJP/adjoint actions,
failure status and provenance.

Do not first design a universal plugin hierarchy for every future plasma model.
The existing VMEC++ implementation may remain internally specialized behind the
new seam.

Acceptance: the current VMEC benchmark is behaviorally unchanged and one
KIN6D Grad--Shafranov case reconstructs through the same TIAGO objective.

## T2 — proper local UQ

Retain Laplace/Gauss--Newton as the default, but generalize the residual model
from independent scalar sigmas to:

- correlated measurement covariance/factorization;
- shared diagnostic gains/offsets;
- sensor geometry/alignment nuisance parameters where differentiable;
- coil-current/calibration nuisance parameters;
- correlated or structured priors.

Add synthetic pull/coverage tests for each new uncertainty mechanism.

## T3 — integrated KIN6D equilibrium reconstruction

After native Grad--Shafranov, extend the provider contract only as needed for:

1. free-boundary axisymmetric MHD with explicit coil/vacuum data, from
   existing Grad--Shafranov codes
   ([design](docs/axisymmetric-free-boundary.md));
2. imported EQDSK checked/re-solved by KIN6D;
3. general 3-D MHD stationary states;
4. nested-surface VMEC/DESC/GVEC states as retained comparators;
5. later kinetic-MHD/DK/GK/FK stationary states once relevant diagnostics and
   derivatives exist.

TIAGO never assumes nested flux surfaces merely because one provider uses them.

## T4 — several equilibria, finite local mixtures

When a scientific case supplies several distinct equilibria, run independent
local reconstructions for each. Report each MAP/covariance and fit diagnostics
separately.

Optionally compute consistent local evidence/Laplace weights and expose a
finite Gaussian mixture over the local parameter posteriors. Do not average the
physical equilibria. Do not add a general branch-discovery engine to TIAGO.

The [local-mixture implementation](docs/inference.md#several-local-modes)
provides prior and candidate starts, covariance-based deduplication, local
Laplace evidence weights and per-mode PSIS reports for joint and magnetic
reconstruction. Synthetic separated-mode and unimodal controls are included;
this does not certify branch completeness in a physical case.

## T5 — diagnostic breadth

TIAGO provides the forward model of every diagnostic its consumers need, with
instrument, atomic and radiative-transfer uncertainties owned explicitly.
Magnetic diagnostics remain the baseline. Present: magnetics, MSE, Thomson,
interferometer, ECE, XICS, CXRS, soft X-ray cameras and wall-loss infrared
signals.

Planned, in this order (plan of 2026-11-16, not started unless noted):

1. Check that the XICS and CXRS instruments sample the field-line labels of
   island-resolving providers, not only nested flux labels.
2. Soft X-ray pinhole cameras with a flux-label or field-line-label
   emissivity, benchmarked against STELLOPT's soft X-ray target (done:
   [soft X-ray](docs/soft-xray.md)).
3. Plasma rotation in XICS and CXRS (Doppler shift).
4. Doppler reflectometry (done: [Doppler reflectometry](docs/doppler-reflectometry.md)).
5. Fast-ion diagnostics: D-D neutrons and FIDA from a fast-ion distribution
   (done: [fast-ion diagnostics](docs/fast-ion-diagnostics.md)), then
   loss-detector (FILD) response from orbit-code loss events and collective
   Thomson scattering.
6. Later, on demand: bolometry, correlation ECE, polarimetry and Faraday
   rotation, visible bremsstrahlung, edge beams and probes (lithium beam
   done: [lithium-beam emission](docs/lithium-beam.md)).

Device geometry and calibrations of these instruments belong in the device
companion packages (T7.6), not here.

Reuse KIN6D physical forward primitives when appropriate while keeping
instrument/calibration semantics in TIAGO.

### Profile inference from recorded signals

Inference of the electron density and temperature profiles for W7-X, and later ASDEX Upgrade, is a full
forward model down to the signals the instruments record. It does not compare
or reconcile processed profile products from different analysis chains. Every
calibration constant is an explicit parameter whose prior comes from its own
calibration record, so calibration drift becomes a posterior rather than a
hidden rescaling.

Synthetic diagnostics at the recorded level:

- Thomson scattering: photon signal per polychromator channel and laser pulse,
  from the scattered spectrum times laser energy, collection efficiency,
  absolute (Raman/Rayleigh) calibration and the spectral channel calibration.
- Dispersion interferometer: measured phase, or the detector signals it is
  evaluated from, along the real line of sight, including the corrections
  applied to the phase.
- Electron cyclotron emission (ECE): radiometer signals including optical depth and calibration.
- Magnetics: diamagnetic-loop and flux-loop signals from the equilibrium,
  through the existing DIAGNO-compatible path.

Gaussian-process (GP) and multi-fidelity methods sit inside this model: GP
profile priors, multi-fidelity surrogates for expensive parts (equilibrium and
flux-surface mapping), and explicit, constrained per-instrument discrepancy terms
(Kennedy and O'Hagan, J. R. Stat. Soc. B 63, 425 (2001)). They never replace a recorded signal by a
processed product.

Order, by access to raw data and diagnostic geometry:

1. dispersion interferometer and magnetics;
2. Thomson scattering down to channel signals;
3. ECE.

Built-in consistency checks: diamagnetic energy against the kinetic energy
from the electron and ion density and temperature profiles; interferometer against the Thomson density scale; an
independently calibrated Thomson density held out from the fit; calibration
posteriors compared across campaigns to detect drift. Cross-check against
published integrated-data-analysis results.

## T6 — advanced posterior methods only on evidence

Do not schedule HMC/SMC/MCMC simply for completeness. First demonstrate a case
where the within-equilibrium posterior is materially non-Gaussian or the finite
mixture of local Laplace approximations fails a coverage/predictive check.
Then choose the cheapest gradient-aware method that addresses that failure.

NUTS is available ([inference](docs/inference.md)). The evidence case for the
next method is model comparison between magnetic topologies: the odds between
a nested model, a nested model with a profile plateau and an island model of
width and helical phase. These families differ in dimension, and the island
width posterior is truncated at zero, so Laplace evidence is not reliable
there. Add nested sampling or sequential Monte Carlo with thermodynamic
integration for evidence, checked against analytic evidence on Gaussian
families and against each other on the
[island-signatures](https://github.com/itpplasma/island-signatures) cases.

## T7 — complete reconstruction tool for the community

Goal: any group can reconstruct equilibrium, kinetic profiles and diagnostic
calibrations of a tokamak or stellarator with TIAGO, from recorded signals,
with derivatives, uncertainty and provenance, without help from the authors.
The yardstick is the published integrated-data-analysis frameworks Minerva
(W7-X, JET) and IDA (ASDEX Upgrade). Each item below is verified on public or
synthetic data.

1. **Magnetic topology as a model choice.** An island family in the joint
   fit: field-line-label profiles on fields whose island width and phase are
   parameters with derivatives, starting from vacuum and frozen-current
   fields and moving to non-nested equilibria. Odds against the nested and
   plateau families through T6.
2. **Provider seam.** VMEC++, G-EQDSK with FreeGSNKE, and SPECTRE already
   enter TIAGO through separate paths; this is the trigger of T1. Extend it to
   GVEC and DESC for nested 3-D states and to MILCA and SPECTRE for
   non-nested states, each with its derivative route stated (exact adjoint,
   automatic differentiation or re-solved finite differences).
3. **Native free-boundary axisymmetric provider** with exact derivatives, so
   tokamak reconstruction does not depend on a Python solver in the loop and
   converges on the cases where the FreeGSNKE fit did not.
4. **Time-dependent inference.** Temporal priors that couple time slices, and
   current diffusion with neoclassical resistivity and bootstrap current as a
   physics prior on the current profile between slices. Sawteeth and ELMs as
   explicit events, not noise.
5. **Missing quantities in the joint fit.** Ion temperature, rotation and
   radial electric field, effective charge and impurity densities, fast-ion
   pressure and its anisotropy in the equilibrium. Missing forward models:
   bolometer tomography, visible bremsstrahlung, polarimetry and Faraday
   rotation, edge probes, helium beam.
6. **Device companion packages.** A versioned, validated machine description
   (coils, wall, sensors, sightlines, channel maps, calibration records with
   their priors, signal-source adapter) loaded at run time instead of a build
   against the TIAGO source tree. A template package and public example
   companions: the generic tokamak of the synthetic testbed and LHD from NIFS
   open data.
7. **Standards.** IMAS IDS input and output for machine description,
   equilibrium, profiles and diagnostics; COCOS conventions checked on input;
   G-EQDSK output; MDSplus and UDA signal sources besides the existing HTTP
   and netCDF sources.
8. **Distribution.** Continuous integration on hosted runners for every pull
   request, tagged releases with a Zenodo DOI, conda-forge and Spack recipes
   and a container image. A build without Enzyme for forward models and fixed
   equilibria, and prebuilt binaries with Enzyme for reconstruction.
9. **User interface.** A Python layer for setup, data access and plots on top
   of the Fortran core, which keeps the inference. A user guide that runs
   from installation to a posterior on public data, an API reference and
   example notebooks.
10. **Validation on public data.** The synthetic tokamak testbed with known
    answers, the island-signatures stellarator cases, LHD open data, and
    published results of Minerva and IDA where their inputs are public. An
    open synthetic benchmark with withheld truths that other reconstruction
    codes can enter.
11. **Speed.** Between-shot automation, amortized inference trained on TIAGO
    forward models with the exact model as final check, and GPU kernels for
    the costly forward models after profiling.
12. **Robust data handling.** Per-channel fault and saturation detection,
    automatic masking with recorded reasons, and prediction of missing
    channels through the existing signal-correlation model.

## Permanent outputs

Every reconstruction records:
- measurement data and covariance model;
- nuisance/calibration parameterization;
- priors;
- provider identity/revision/configuration;
- fitted state/equilibrium identifier;
- optimizer history/status;
- Jacobian/adjoint verification status;
- local covariance/UQ method;
- any mixture weights and their approximation;
- forward numerical/model error components without silently combining them
  with posterior uncertainty.

Chris&AI
