# Field lines and islands

`tiago_island` and the `tiago_islands` library trace magnetic field lines and
measure an island chain on any total field: filament coils by Biot–Savart, a
SPECTRE state (built with `TIAGO_ENABLE_SPECTRE=ON`), the interior field of a
nested VMEC state (stellarator-symmetric, inside ρ ≤ 1), or a sum of these,
such as a nested equilibrium plus a changed coil field. Every field
enters through `line_field_t`, which returns (B_R, B_φ, B_Z) at (R, φ, Z), so
vacuum, nested and island states are measured by the same code.

## Measurement

A field line obeys dR/dφ = R B_R/B_φ and dZ/dφ = R B_Z/B_φ. P is the return
map over `map_turns` toroidal turns on the plane φ = `phi0`.

- **Axis, O and X points** solve P(x) = x by a Powell hybrid Newton method
  with a central-difference Jacobian of P. Each is solved twice, the second
  time with tolerances divided by 8, half the maximum step and half the
  difference step; the differences are reported as position, residue and
  phase errors.
- **Residue** (2 − tr DP)/4 (Greene): between 0 and 1 at an O point,
  negative at an X point. The CLI requires these signs to exceed
  twice the change under refinement and a coordinate-roundoff floor for the
  numerical map derivative; a different or unresolved type has status 4.
  det DP = 1 at a periodic point checks area preservation.
- **Phase** m θ − n φ of a point about the axis, θ = atan2(Z − Z_axis,
  R − R_axis), in (−π, π].
- **Width** along the straight chord from the axis through the O point. A
  line is classified as circulating once its accumulated geometric
  poloidal angle on the return section spans a complete 2π winding around
  the axis; a line whose angle stays within that range during the trace is
  classified as librating. Multiplying the angle by m does not reduce the
  winding threshold: individual islands need not span equal geometric angles.
  Angles are measured about the axis
  at that section. The return must bring the selected island back to itself;
  angles between sections about one fixed point need not describe a
  helical axis. This classifier assumes an angularly bounded island lobe
  and less than π of poloidal advance between successive returns, so that
  the sampled angles can be unwrapped. Both
  edges are bisected (`scans` halvings of `half_span`) at three levels: the
  given tolerances, tolerances divided by 8, and the latter with twice the
  duration. The width is the middle level; `trace_error` and
  `duration_error` are its changes against the other two and `scan_error`
  the bisection interval. The result is a finite-time estimate, not an
  enclosure; near a stochastic layer it depends on the duration. The
  reported changes are sensitivity estimates, not statistical uncertainties.

The measurement is `neo_island_measure` of
[libneo](https://github.com/itpplasma/libneo), which
[MILCA](https://github.com/itpplasma/milca) uses as well.

## Input

This illustrative namelist uses seed positions and search settings from the
synthetic 2/1 control described below. Set the file paths, current scales,
periodicity and seeds for the selected field.

```fortran
&island
  coil_files  = 'coils.main', 'coils.perturbation'   ! STELLOPT/MAKEGRID format
  coil_scales = 1.0, 1.0            ! multiplies each file's currents
  coil_extcur = '', ''              ! optional EXTCUR file per coil file
  spectre_file = ''                ! SPECTRE HDF5 output, total interior field
  vmec_wout = ''                   ! VMEC wout: nested field inside rho <= 1
  phi0 = 0.0, map_turns = 2, m = 2, n = 1
  axis_seed = 3.01, 0.005
  o_seed = 3.0, 0.36
  x_seed = 3.352, 0.001
  half_span = 0.08, width_turns = 256, scans = 16
  width_fixed_steps = 0            ! 0: adaptive DOP; >0: Cash-Karp steps/turn
  poincare_lines = 0, poincare_crossings = 0
  output = 'island'
/
```

With `axis_given = .true.` the axis is `axis_seed` instead of a periodic
point; a nested VMEC state needs this, because its chart is singular on the
axis.

The run writes `island.json` (axis, O, X, width, timings) and, with
`poincare_lines > 0`, `island-poincare.csv` for lines started on the chord.
Unknown errors, such as the phase error of a supplied axis, are JSON `null`.
Requested unresolved points, widths or traces give a nonzero exit status.

With both `measure_x = .false.` and `measure_width = .false.`, the CLI writes
an unclassified `periodic_point` and the Poincaré section without claiming an
island. The chord still runs from the axis through that periodic point.
The library advances the toroidal start angle between successive segments,
including fractional-turn sampling; libration measurements require a return
to the same island and axis section.

## Verification

`test_island_measure` of libneo traces an exactly integrable 2/1 island in toroidal
geometry, B = B₀ e_φ + ∇ψ × ∇φ with
ψ/B₀ = ι₀r²/2 + ι₂r⁴/(4a²) + ε r² cos(2θ − φ), for which
K = ψ/B₀ − r²/4 is conserved along every line. Here r is distance from a
circular axis of major radius R₀, θ is its geometric poloidal angle, a sets the
minor-radius scale, ι₀ and ι₂ set the transform and shear, and ε sets the
perturbation amplitude. The axis, the O and X points
(ι = ½ ± 2ε), their residue signs and phases, and the width from the
closed-form separatrix K = K_X are recovered; the width agrees to 2×10⁻⁵
relative (7.0710 against 7.0711 cm). A straight wire checks the sign and
rotation of the Biot–Savart adapter. `test_island_vmec` traces the field of
a VMEC equilibrium (LI383) and checks that a line stays on its flux surface,
which holds exactly for B = B^θ e_θ + B^ζ e_ζ on the interpolated surfaces.

The same invariant is checked at half-turn samples of the explicitly
φ-dependent field. Translating the whole analytic field by the periodic
axis displacement (A cos φ, A sin φ), where A is its amplitude, preserves
its exact separatrix width
and checks the classification around a helical axis. A monotone angular
deformation θ = α − 0.5 cos α, smooth in the annulus containing the island,
where α is the original poloidal angle, preserves the separatrix crossings
on the chosen axis–O chord and checks that unequal
geometric island angles do not change its measured width. A purely toroidal
field from a straight wire checks the
Poincaré-only CLI, valid given-axis JSON and rejection of a neutral periodic
point as an island O point. SPECTRE's interior sampler returns domain status
to the tracer so that a failed line is recorded rather than aborting in the
field adapter.
