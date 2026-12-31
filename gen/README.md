# Regenerate the generated kernels

Ordinary TIAGO builds use the checked-in Fortran kernels without a CAS.
The generators use FortSym's arena-free constructors and need FortSym
[`b9ea95c5a0475b016b1e149875a9bec9d8562533`](https://github.com/lazy-fortran/fortsym/commit/b9ea95c5a0475b016b1e149875a9bec9d8562533)
or later. That revision reproduces every checked-in kernel byte for byte except
`mse_local`, `kinetic_pressure`, `circular_state` and `xics_emissivity`, which
were generated with the older revisions named below and differ only in which
common subexpressions become temporaries.
The revisions below record where each kernel was first generated.

For `gen_magnetics`, `gen_digitizer` and `gen_interferometer`, use
FortSym's [reciprocal simplifier fix](https://github.com/lazy-fortran/fortsym/commit/063008070086aaf2d78f6e9d9a8fddff44c74a46)
with its pinned FortGen dependency. This fixes a SymEngine cancellation crash
on reciprocal expressions and reproduces these generators' checked-in kernels.
The earlier revision identifiers below record the original generation environment.

To regenerate from the symbolic cross products and the differentiated
`atan2` expression, use a built FortSym tree at commit
`7e8ef7abdd90c49bb5f75e2c119e7d181656bcc6`:

```sh
cmake -S gen -B build-codegen -G Ninja -DFORTSYM_BUILD=/path/to/fortsym/build
cmake --build build-codegen -j4
build-codegen/gen_mse
build-codegen/gen_profile_kernels
git diff --exit-code -- src/generated
```

`gen_profile_kernels` (FortSym `48dda45a34c0da0db1c78cd4130b3a97375e3c8e`)
emits the cubic Hermite basis jets, the shifted-circle test state with its
label and parameter derivatives, the electron-cyclotron resonance field and
the coronal XICS line emissivity with its partial derivatives, and the
negative log density of the unit Student-t calibration prior with its first
two derivatives.
At that FortSym revision `gen_mse` reproduces the checked-in MSE kernels.

Run the executable from the TIAGO repository root. FortSym must have its
SymEngine backend and runtime dependencies available. No generated file should
be edited by hand. Validate with TIAGO's `tiago_mse` and
`tiago_profile_instruments` CTest tests after generation; symbolic generation
does not replace their independent physical and FD oracles.

# Regenerate the CXRS emission kernel

`gen_cxrs` emits `src/generated/cxrs_emission.f90`, the charge-exchange
emission of an attenuated beam and its partial derivatives in ne, Zeff and the
attenuation. It was generated with FortSym
`bca0bc4e9ebe3eeadf3a8d1c2afc821f95f6b09c`:

```sh
cmake -S gen -B build-codegen -G Ninja -DFORTSYM_BUILD=/path/to/fortsym/build
cmake --build build-codegen --target gen_cxrs
build-codegen/gen_cxrs
git diff --exit-code -- src/generated/cxrs_emission.f90
```

`tiago_profile_instruments` checks the operator against an independent
quadrature of the closed-form emission.

# Regenerate the kinetic pressure kernel

`gen_kinetic` emits `src/generated/kinetic_pressure.f90` (pressure from ne,
Te, Ti, Zeff and p_fast with its partial derivatives). It was generated with
FortSym `48dda45a34c0da0db1c78cd4130b3a97375e3c8e`:

```sh
cmake -S gen -B build-codegen -G Ninja -DFORTSYM_BUILD=/path/to/fortsym/build
cmake --build build-codegen --target gen_kinetic
build-codegen/gen_kinetic
git diff --exit-code -- src/generated/kinetic_pressure.f90
```

`tiago_kinetic_profiles` checks the kernel against quasi-neutrality solved
independently.

# Regenerate the recorded-signal reference kernel

`gen_recorded` emits shared gain/offset signals and their partial derivatives.
It was run with FortSym commit
`21d157b394e775a999a8d9ed0be409eac1eb9574`:

```sh
cmake --build build-codegen --target gen_recorded
build-codegen/gen_recorded
git diff --exit-code -- src/generated/recorded_affine.f90
```

`tiago_recorded_diagnostic` independently checks analytic values, the zero-input
limit and derivatives through the existing profile-diagnostic contract.

# Regenerate the recorded Thomson kernels

`gen_thomson` uses FortSym `21d157b394e775a999a8d9ed0be409eac1eb9574` and emits
`ts_*.f90`: the relativistic photon spectrum, Naito depolarization integrand,
scaled Bessel derivative chain, photoelectron and voltage maps, Rayleigh
calibration and count-noise variance, with their required derivative rows.

```sh
cmake --build build-codegen --target gen_thomson
build-codegen/gen_thomson
git diff --exit-code -- src/generated/ts_*.f90
```

To run the exact regeneration comparison in CTest, configure the ordinary TIAGO
build with `-DTIAGO_FORTSYM_BUILD=/path/to/fortsym/build`, then build and run
`ctest --test-dir build -R thomson`. Without this optional path, the physical
and derivative tests still run against the committed kernels. The generator
uses FortSym's native expression differentiation and emitter; it needs no
symbolic simplification backend.

# Regenerate recorded magnetics and energy kernels

`gen_magnetics`, using FortSym `21d157b394e775a999a8d9ed0be409eac1eb9574`,
emits `integrator_signal.f90`, `diamagnetic_energy.f90` and
`thermal_energy_density.f90` under `src/generated/`. It derives every partial
row from the forward expression; the energy diagnostic reuses the existing
kinetic-pressure kernel rather than duplicating its ion closure.

```sh
cmake --build build-codegen --target gen_magnetics
build-codegen/gen_magnetics
git diff --exit-code -- src/generated
```

With `-DTIAGO_FORTSYM_BUILD=/path/to/fortsym/build` in the native TIAGO build,
`ctest -R tiago_magnetic_codegen` regenerates these files in the build tree and
checks exact equality. Ordinary builds consume the committed kernels.

# Regenerate the cold ECE ray kernels

`gen_ece` uses FortSym `21d157b394e775a999a8d9ed0be409eac1eb9574` to emit
Appleton-Hartree O/X Hamiltonians, their gradients and Hessians, the regular
unmagnetized limit and a synthetic divergence-free polynomial test medium.
The value, gradient and Hessian share generated subexpressions.

```sh
cmake --build build-codegen --target gen_ece
build-codegen/gen_ece
cmake -S . -B build -DTIAGO_FORTSYM_BUILD=/path/to/fortsym/build
ctest --test-dir build -R '^tiago_ece' --output-on-failure
```

The regeneration test runs in a temporary directory and compares all four
outputs without changing the checkout. Ordinary library builds need no
computer algebra system.
The physical scope and derivative domain are in [docs/ece-rays.md](../docs/ece-rays.md).

# Regenerate the dispersion-interferometer kernels

`gen_interferometer` emits phase, calibrated I/Q, calibrated atan2 and
phase-to-column maps with complete partial-derivative rows, using FortSym
`21d157b394e775a999a8d9ed0be409eac1eb9574`. It uses the same build as above:

```sh
cmake --build build-codegen --target gen_interferometer
build-codegen/gen_interferometer
git diff --exit-code -- src/generated/dispersion_*.f90
```

The optional native regeneration test runs the generator in an isolated build
directory and byte-compares all four files. Configure the normal TIAGO build
with `-DFORTSYM_BUILD=/path/to/fortsym/build`, build, then run
`ctest --test-dir build -R tiago_interferometer_generated --output-on-failure`.
FortSym and TIAGO must use compatible Fortran compilers for this option.
Ordinary builds retain no CAS dependency. Independent physical and derivative
oracles are described in [the instrument documentation](../docs/dispersion-interferometer.md).

# Regenerate thermal ECE transfer and receiver kernels

`gen_ece_transfer` uses FortSym
`21d157b394e775a999a8d9ed0be409eac1eb9574` and emits six kernels:
`ece_loss`, `ece_loss_small`, `ece_thermal_cell`, `ece_reflection_loss`,
`ece_two_stream_wall`, and `ece_radiometer_noise`, including every partial row.
The small-depth alternating polynomial and its derivatives share one source.

```sh
cmake --build build-codegen --target gen_ece_transfer
build-codegen/gen_ece_transfer
ctest --test-dir build -R tiago_ece_transfer --output-on-failure
```

Configure the ordinary build with `TIAGO_FORTSYM_BUILD` to include the exact
regeneration comparison. These are thermal transfer and receiver kernels;
they do not generate an ECE absorption coefficient. See
[the component contract and limits](../docs/ece-transfer.md).

# Regenerate the equilibrium ray-medium kernels

`gen_ece_geometry` uses FortSym
`21d157b394e775a999a8d9ed0be409eac1eb9574` for Fourier geometry through third
label derivatives, higher Hermite basis derivatives, the contravariant vector
field contraction, density jets and inverse-map spatial/parameter rows.
The sine terms of R for non-symmetric equilibria (`vmec_rs_x`, `vmec_rs_y`)
were added with FortSym `dbaa8e319ac5343e8c12a7938ca6a233d672a682`, which
reproduces the other kernels of this generator byte for byte.

```sh
cmake --build build-codegen --target gen_ece_geometry
build-codegen/gen_ece_geometry
ctest --test-dir build -R tiago_ece_geometry --output-on-failure
```

With `TIAGO_FORTSYM_BUILD` set, `tiago_ece_geometry_codegen` regenerates all
eleven outputs in an isolated build directory and compares the committed files.
The [medium contract](../docs/ece-geometry.md) records the knot, axis and
provider-adjoint limitations.

# Regenerate perpendicular ECE opacity kernels

`gen_ece_opacity` uses the same FortSym revision and emits ten kernels for
resonance coordinates, O1/O2/X1/X2 absorption, the X1 finite-Larmor-radius
correction, and single-polarization emissivity, with complete derivative rows.

```sh
cmake --build build-codegen --target gen_ece_opacity
build-codegen/gen_ece_opacity
ctest --test-dir build -R tiago_ece_opacity --output-on-failure
```

Configure `TIAGO_FORTSYM_BUILD` to enable the exact regeneration comparison.
`reference_ece_opacity.py` independently reproduces the committed X1 reference
values with 90-digit principal-value quadrature; it requires mpmath only when
reproducing those fixtures. See [the model and verification limits](../docs/ece-opacity.md).

# Regenerate recorded ECE composition kernels

`gen_ece_recorded` uses the same pinned FortSym revision and emits launch
scaling, vector magnitude, cell length and angle kernels, plus two independent
Maxwellian resonant-shell reference integrands. All six include partial rows.
Build/run `gen_ece_recorded` and run `ctest -R tiago_ece_recorded_codegen` with
`TIAGO_FORTSYM_BUILD` configured. The [recorded model](../docs/ece-recorded.md)
describes their composition and the finite-angle reference limit.

`gen_robust_signals` emits the Student residual transform and its derivative,
including the cancellation-free small-residual series. The native
`tiago_robust_codegen` test regenerates both leaves and compares their bytes.

The recorded-diagnostic and robust kernels reproduce with the declared FortSym revision
21d157b394e775a999a8d9ed0be409eac1eb9574 and its pinned FortGen dependency.
Use matching FortSym module files and shared library from one build. Changing
`TIAGO_FORTSYM_BUILD` in an existing TIAGO build requires clearing the cached
`FORTSYM_LIBRARY` (configure with `-UFORTSYM_LIBRARY`).

## Wall-loss infrared kernels

`gen_wall` emits energy conversion, legacy normalized-speed energy, cell heat
flux, semi-infinite constant-property thermal response and spectral Planck
radiance with their active partial derivatives. See
[the wall synthetic API](../docs/wall-synthetic.md#conditional-derivatives-and-regeneration)
for regeneration and the independent native CTest oracles.
# Regenerate the coherent harmonic mixer

`gen_harmonic_lockin` emits detector affine calibration, the second-harmonic
cosine and first-harmonic sine weights, including their partial derivatives.
Its expressions are emitted directly without an optional simplification pass.
The committed kernel was generated with FortSym
`ae635c80b42c922f5f2028c5cec67859bb8d3929`. With that build configured:

```sh
cmake --build build-codegen --target gen_harmonic_lockin
build-codegen/gen_harmonic_lockin
ctest --test-dir build -R tiago_harmonic --output-on-failure
```

The [waveform model](../docs/harmonic-lockin.md) specifies reference calibration,
normalization, validity and window latency.

# Regenerate the bounded additional pressure

`gen_nonthermal` emits `src/generated/nonthermal_pressure.f90`, including
partials with respect to the thermal central pressure, the two bounded
standard-normal latents and the flux label. It uses the equivalent hyperbolic
tangent form of the logistic map to avoid exponential overflow in prior tails.

```sh
cmake --build build-codegen --target gen_nonthermal
build-codegen/gen_nonthermal
git diff --exit-code -- src/generated/nonthermal_pressure.f90
```

`tiago_kinetic_profiles` checks the independent pressure formula and reverse
chain, including the central thermal-pressure dependence and prior tails.

## Island kernels

`gen_islands` emits the field-line slope R B_R/B_φ, R B_Z/B_φ, the
Cartesian-to-cylindrical field rotation, Greene's residue with the map
determinant and the helical phase m θ − n φ, each with its Jacobian. The
committed kernels were generated with FortSym
`dbaa8e319ac5343e8c12a7938ca6a233d672a682`:

```sh
cmake --build build-codegen --target gen_islands
build-codegen/gen_islands
ctest --test-dir build -R tiago_island --output-on-failure
```

# Regenerate the field-line direction and grid field components

`gen_field_line` (FortSym `dbaa8e319ac5343e8c12a7938ca6a233d672a682`) emits
`src/generated/field_line_rhs.f90`, the derivatives dR/dphi and dZ/dphi of a
field line with the toroidal angle as independent variable.
It also emits `src/generated/grid_field_cartesian.f90`, the Cartesian
components of a cylindrical grid field at its toroidal angle.

```sh
cmake --build build-codegen --target gen_field_line
build-codegen/gen_field_line
git diff --exit-code -- src/generated/field_line_rhs.f90
git diff --exit-code -- src/generated/grid_field_cartesian.f90
```

`tiago_field_line_label` checks the traced labels against an analytic island
field. `tiago_mse_vacuum_cli` checks the field conversion at known grid nodes.

# Regenerate the soft X-ray kernels

`gen_soft_xray` (FortSym `f579ad118f552b09d4dd6385ebd753ec1500922a`) emits the
bremsstrahlung emissivity with its partial derivatives and the filter-response
leaves: one piecewise-linear transmission interval in closed form, the same
as a series for intervals narrower than 0.01 Te, and the constant tail. The
closed-form interval is emitted without SymEngine simplification, which would
combine exp(-h/Te) with exp(h/Te) and overflow for h >> Te.

```sh
cmake --build build-codegen --target gen_soft_xray
build-codegen/gen_soft_xray
git diff --exit-code -- src/generated/sxr_*.f90
```

`tiago_soft_xray` checks the kernels against Simpson sums over photon energy,
a step filter in closed form and central differences.

# Regenerate the beam atomic kernels

`gen_beam_atomic` emits `src/generated/beam_stopping_suzuki.f90` (Suzuki beam
stopping cross-section and its partial derivatives in ne, Te and Zeff) and
`src/generated/hydrogen_1s_cross_sections.f90` (Janev, Reiter and Samm 2003
fits for H(1s)). It was generated with FortSym
`257ea66f6071f516a02f5400eeb32e6abac6e9d4`:

```sh
cmake -S gen -B build-codegen -G Ninja -DFORTSYM_BUILD=/path/to/fortsym/build
cmake --build build-codegen --target gen_beam_atomic
build-codegen/gen_beam_atomic
git diff --exit-code -- src/generated
```

`tiago_beam_neutrals` checks the stopping kernel against ASCOT5's
implementation and central differences.

# Regenerate the fast-ion kernels

`gen_fast_ion` (FortSym `257ea66f6071f516a02f5400eeb32e6abac6e9d4`) emits the
Bosch-Hale D(d,n)3He cross-section and Maxwellian reactivity and the Janev
H+ + H(1s) charge-exchange cross-section, each with its derivative. The
expressions are emitted without simplification.

```sh
cmake --build build-codegen --target gen_fast_ion
build-codegen/gen_fast_ion
git diff --exit-code -- src/generated/dd_*.f90 src/generated/cx_hydrogen.f90
```

`tiago_fast_ion_neutrons` checks them against the Bosch-Hale tables, and
`tiago_fast_ion_codegen` against regeneration.

# Regenerate the reflectometry kernels

`gen_reflectometry` (FortSym `257ea66f6071f516a02f5400eeb32e6abac6e9d4`) emits
the Doppler shift at a ray turning point with its gradient in the index,
field, density gradient, frequency, radial field and phase velocity, and the
ordinary-mode index with its density and frequency derivatives.

```sh
cmake --build build-codegen --target gen_reflectometry
build-codegen/gen_reflectometry
git diff --exit-code -- src/generated/doppler_turning_shift.f90 src/generated/omode_index.f90
```

`tiago_doppler_ray` checks the Doppler kernel against slab solutions and
central differences, `tiago_profile_reflectometry` the ordinary-mode index
against a linear layer.

# Regenerate the axisymmetric Green's function

`gen_axisym_green` (FortSym `257ea66f6071f516a02f5400eeb32e6abac6e9d4`) emits
the elliptic parameter of a toroidal filament and its flux per radian and
poloidal field divided by `mu0`, with `K` and `E` as inputs.

```sh
cmake --build build-codegen --target gen_axisym_green
build-codegen/gen_axisym_green
git diff --exit-code -- src/generated/axisym_green.f90 src/generated/axisym_green_modulus.f90
```

`tiago_axisym_magnetics` checks the kernel against straight-segment Biot–Savart.

`gen_edge_probe` (FortSym `cd4f7bb47e69a794da926ac9f03930efa9e49581`) emits the ion saturation current,
the Mach number and the floating potential of a probe with their partial derivatives.
