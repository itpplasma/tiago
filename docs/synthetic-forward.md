# Synthetic forward driver

`tiago_synth <input.nml>` evaluates every configured diagnostic once, from a
VMEC wout, tabulated kinetic profiles and real diagnostic geometry, and writes
one netCDF-4 file with one group per diagnostic. It adds no physics: profile
instruments are the existing `interferometer_t`, `thomson_t`, `xics_t` and
`soft_xray_t` on
the VMEC state (`vmec_state_t`), and magnetics are the sensor-set evaluators
with the virtual-casing plasma model.

```text
&synth
  wout     = 'wout.nc'          ! required unless point_table is set
  point_table = ''              ! equilibrium on a grid, see below
  profiles = 'profiles.nc'      ! ne, te, ti (and zeff) on s; omitted: profiles stay at their defaults
  geometry = 'geometry.nc'      ! one group per profile instrument
  sensors  = 'machine.sensors'  ! magnetic sensor set (docs/sensor-sets.md)
  coils    = ''                 ! coil file; empty: plasma contribution only
  extcur   = ''                 ! coil currents for the coil file
  output   = 'synthetic.nc'
  plasma_sheet = 'contravariant' ! or covariant, conservative (docs/magnetics.md)
  npanel = 200, thomson_points = 4, ece_points = 4000, profile_knots = 12
/
```

## Inputs

All lengths are in metres, Cartesian (x, y, z). Dimension order is the one
written by netCDF4-python, `ncgen` or fortio's `fortio_ncgen`; `label(n, strlen)` is an optional
character variable in every group.

| group | variables |
|---|---|
| `interferometer` | `start(chord, xyz)`, `end(chord, xyz)` |
| `xics` | `start(chord, xyz)`, `end(chord, xyz)` |
| `thomson` | `center(volume, xyz)`, `direction(volume, xyz)` (laser), `length(volume)` |
| `ece` | `frequency(channel)` [Hz], `harmonic(channel)`, `origin(channel, xyz)`, `direction(channel, xyz)`, `length(channel)` |
| `mse` | sight line `origin(channel, xyz)` (observer) and `direction(channel, xyz)` (into the plasma), heating beam `beam_origin(channel, xyz)` and `beam_direction(channel, xyz)`, `max_gap(channel)` [m] |
| `sxr` | `detector(channel, xyz)`, `aperture(channel, xyz)`, `length(channel)` [m] from the aperture; optional `etendue(channel)` [m^2 sr], `camera(channel)` (1, 2, ...), `filter_energy(filter, node)` [eV] and `filter_transmission(filter, node)` with one row per camera ([soft X-ray](soft-xray.md)) |

The profile table has one dimension `s` (normalized toroidal flux in [0, 1])
and the variables `ne` [m^-3], `te` [eV], `ti` [eV] and optionally `zeff`,
all positive (1 < zeff < 6), and optionally `sxr_emissivity` [W m^-3], which
selects the soft X-ray emissivity-profile model instead of bremsstrahlung. Each profile is fixed to the least-squares fit of
the cubic B-spline of `tiago_kinetic_profiles` (`profile_knots` intervals) to
the logarithm of the table (logit for Zeff), so a table needs at least
`profile_knots + 3` points. A profile whose logarithm is a cubic in s is
reproduced exactly. Beyond s = 1 the profiles decay as described in
`docs/profile-diagnostics.md`; profiles given in r_eff are converted by the
caller with s = (r_eff / a)^2, a = `Aminor_p` of the wout.

Missing groups are skipped; malformed groups, NaN values, non-positive
profiles and missing variables stop the run with a message naming the file,
group and variable. Nothing is filled in.

For ideal local profile values at already computed field-line labels, use
[`tiago_profile_points`](profile-points.md). It uses the same profile evaluator
and reports derivatives with respect to the supplied label.

## Equilibria on a grid and islands

`point_table = 'table.nc'` replaces the wout for the profile instruments by an
equilibrium sampled on a cylindrical grid by any code (SPECTRE, HINT, KIN6D or
VMEC itself), so TIAGO needs no code-specific reader (`tiago_point_table`):

| variable | content |
|---|---|
| `R(r)`, `Z(z)` [m], `phi(phi)` [rad] | uniform grids; `phi` covers one field period without its end point; global attribute `nfp` |
| `rho(phi, z, r)` | flux label, 1 on the boundary, > 1 outside |
| `br`, `bphi`, `bz(phi, z, r)` [T] | cylindrical field components |
| `status(phi, z, r)` | 0 inside the plasma, 1 outside (values defined), 2 no data |
| `island(phi, z, r)`, `island_rho(island_count)` | optional: index of the island whose interior holds the point, and its plateau label |

The island regions come from the equilibrium code's field-line connectivity;
TIAGO does not recompute them. Inside island k the profile label is
`island_rho(k)`, so the kinetic profiles are flat across the island. Values
between nodes are trilinear in (R, phi, Z): a point on a node reproduces the
tabulated values exactly, elsewhere the error is that of the grid. Points with
a no-data corner get zero density and temperature. Magnetics and MSE still
need the wout.

`tiago_point_table` checks an island fixture (circles with an island of radius
0.1 m and plateau rho = 0.5): a Thomson point inside the island gives the
plateau density to round-off, and the chord through the island agrees with the
hand integral with the plateau to 2.2e-6 on a 5 mm grid. The LI383 state
sampled on a 1 cm grid gives s, ne and Te at grid nodes equal to the native VMEC
path to round-off, and a chord inside the boundary within 8.3e-5.

## Output

Global attributes: `tiago_revision` (`git describe` of the build),
`aminor_p`, `plasma_sheet`, and for every input `<name>_path` and
`<name>_sha256`. Every group has a `label` variable and these signals:

| group | variables |
|---|---|
| `interferometer` | `line_density` [m^-2] = int ne dl along the chord |
| `thomson` | `ne` [m^-3] (volume average), `te` [eV] (density weighted), `s`, `r_eff` [m], `inside` at the volume centre |
| `xics` | `brightness` (relative, unit scale), `ti` [eV] (emissivity-weighted along the chord) |
| `ece` | `te` [eV] at the first cold resonance n f_ce(abs(B)) = f inside the plasma along the line of sight, with its `s`, `r_eff`, `R`, `phi`, `Z`; NaN if there is none |
| `sxr` | `line_integral` [W m^-2] = int eps dl along the chord, `power` [W] = etendue / (4 pi) int eps dl (with an etendue), `camera` |
| `mse` | `gamma` [rad], pi-polarization angle at the sight-beam midpoint from the interior VMEC field (`docs/mse.md`, reference +Z), with `s` and Cartesian `b_x`, `b_y`, `b_z` [T] there |
| `magnetics` | `signal` (flux loops [Wb], Rogowski coils and B-probes [T m^2]), `kind` (sensor kind code) |

The ECE value is the electron temperature at the cold resonance; it neglects
relativistic downshift and optical depth. The radiation temperature of the
recorded-ECE model (`docs/ece-recorded.md`) needs a near-perpendicular line of
sight within its opacity angle bound and calibrated receiver priors, and is not
part of this driver.

## Example

`examples/synthetic/` holds a public example on the low-resolution LI383
equilibrium of the Simsopt test files (the wout of the
`tiago_download_wout_li383` test fixture):

```sh
cd examples/synthetic
<build>/_deps/fortio-build/fortio_ncgen -4 -o geometry.nc geometry.cdl
<build>/_deps/fortio-build/fortio_ncgen -4 -o profiles.nc profiles.cdl
cp <build>/tests/cases/wout_li383_low_res_reference.nc .
<build>/tiago_synth li383.nml
```

## Verification

`tiago_synthetic_forward` checks the driver end to end, through the geometry
and profile files and the output groups: on concentric circles
(s = r^2, abs(B) = B0 R0 / R) the chord integrals of ne and of the XICS
emissivity and its Ti moment and the filtered and unfiltered soft X-ray
bremsstrahlung agree with independent Simpson quadratures to 1e-10, Thomson points and a finite volume reproduce the tabulated profiles to
1e-11, and the ECE cold resonance lies at R = B0 R0 / B_res; on the LI383 wout,
Thomson points placed at X(u) for known labels u give s = u_1^2 and the
tabulated ne and Te to 1e-9, and an MSE channel there gives s and the angle of
`mse_state_angles`. It also checks the SHA-256 implementation
against the FIPS 180-4 examples. `tiago_synth_example` runs the example above.
