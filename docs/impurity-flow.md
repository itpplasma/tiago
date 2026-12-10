# Impurity flow, radial electric field and poloidal-flow coefficient

`tiago_impurity_flow` fits the radial electric field `E_r` and the poloidal-flow
coefficient `k_N` of a trace impurity to measured Doppler velocities, for
example of charge-exchange recombination spectroscopy (CXRS), in a fixed
G-EQDSK equilibrium. The model is linear in its latents, so the posterior is
Gaussian and exact.

## Model

TIAGO's frame is right-handed `(R, phi, Z)` with the plasma current along
`+phi`, `B = F grad phi + grad psi x grad phi`, `psi` per radian and
`psi_N = (psi - psi_axis) / Delta psi`, `Delta psi = psi_b - psi_axis`
([axisymmetric free boundary](axisymmetric-free-boundary.md)). The impurity of
charge `Z`, density `n_I` and temperature `T` [eV] is in radial force balance,

```text
Z e n_I (E + v x B) = grad p_I,   p_I = e n_I T,   E = -(dPhi/dpsi_N) grad psi_N.     (1)
```

With `B_p = grad psi x grad phi`, the identity `e_phi x B_p = grad psi / R` gives `(omega R e_phi) x B = omega grad psi`, so every flow

```text
v = omega R e_phi + (K/n) B,
omega = [dPhi/dpsi_N + (dT/dpsi_N + T dln n_I/dpsi_N) / Z] / Delta psi              (2)
```

solves (1) for any flux function `K/n`. The parallel part is written as

```text
K/n = k_N F (dT/dpsi_N) / (Delta psi B_phi,out^2),                                  (3)
```

with `B_phi,out` the toroidal field at the outboard point of the surface on the
horizontal line through the magnetic axis. There the vertical velocity is

```text
v_Z = k_N (dT/dR) / B_phi,                                                          (4)
```

the normalisation of the vertical velocity used in comparisons with Kim, Diamond
and Groebner (Phys. Fluids B 3, 2050 (1991), Eq. 34), where the poloidal flow
is proportional to `B B_t / <B^2>`. The flux function `k_N <B^2> / B_phi,out^2`
is the coefficient in that form.

Latents:

| latent | meaning | basis |
|---|---|---|
| `ER(k)` | `E_r = -dPhi/dR` at the outboard midplane [V/m] | piecewise linear in `psi_N` between knots, constant beyond |
| `KN(k)` | `k_N` of (3) | same knots |
| `AN` | impurity peaking, `dln n_I/dpsi_N = a_n dln n_e/dpsi_N` | scalar |
| `OFFSET(g)` | velocity offset of group `g` [m/s] | scalar |

`dPhi/dpsi_N = -E_r / (dpsi_N/dR)` at the outboard point, so (2) is linear in
`ER`, (3) in `KN`, and `AN` multiplies a known term. A measurement is
`v . l + OFFSET(g)` with `l` the line-of-sight direction in `(e_R, e_phi, e_Z)`
at the measurement point, positive away from the detector. Components of `l`
along `grad psi` do not matter, since `v . grad psi = 0`.

`T`, `dT/dpsi_N` and `dln n_e/dpsi_N` come from a table on `psi_N` and are
fixed. Their uncertainty is propagated by fitting several posterior draws of
the profiles and mixing the results.

Prior: independent Gaussians per latent. With design `A`, data `y`, noise
`sigma` and prior `N(mu0, diag(sd0^2))`, the posterior precision is
`A^T diag(sigma^-2) A + diag(sd0^-2)`. A latent with prior sd zero is held at
its prior mean.

## Command line

```text
&impurity_flow
  geqdsk = 'eq.geqdsk'
  profiles = 'profiles.csv'     ! psin,ti,dti_dpsin,dlnne_dpsin
  velocities = 'v.csv'          ! group,R,Z,l_R,l_phi,l_Z,value,sigma [m, m/s]
  output = 'flow'
  charge = 7
  knots = 0.01, 0.16, 0.49, 0.81, 0.9025, 0.9604
  er_mean = 0, er_sd = 5e4      ! one value, or one per knot [V/m]
  kn_mean = 0, kn_sd = 3
  an_mean = 1, an_sd = 1
  offset_sd = 3e3, 0            ! per group [m/s], 0: no offset
  grid = 101
/
```

Outputs: `<output>_latents.csv` (prior and posterior mean and sd),
`<output>_covariance.csv`, `<output>_profiles.csv` (`E_r` and `k_N` with sd
at the outboard midplane on `grid` values of `psi_N`) and
`<output>_predictions.csv`.

## Joint free-boundary fit

With `velocities` in its namelist, `tiago_axisym_fit` fits the same latents
jointly with the free-boundary equilibrium and the kinetic profiles
([axisymmetric free boundary](axisymmetric-free-boundary.md#joint-fit-with-the-kinetic-profiles)).
The geometry comes from the solved equilibrium of each evaluation, and `T`,
`dT/dpsi_N` and `dln n_e/dpsi_N` from the profile latents `T_i(s)` and
`n_e(s)` at the toroidal-flux label `s(psi_N)` of the measurement point, so
the velocities also constrain `T_i`. A point outside the plasma takes
`psi_N = 1 - 1e-6`. The keys `flow_charge`, `flow_knots`, `er_mean`, `er_sd`,
`kn_mean`, `kn_sd`, `an_mean`, `an_sd` and `offset_sd` are those of the
command line above. The fitted latents are the ones with prior sd above zero,
whitened by their prior. The velocity rows and the flow prior rows follow the
pressure rows, and their columns for profile and flow latents are central
differences in the fixed equilibrium. Outputs: the latents `ER(k)`, `KN(k)`,
`AN`, `OFFSET(g)` in `<output>_parameters.csv`, `<output>_flow.csv` (`E_r`,
`k_N` and their Laplace sd at the outboard midplane of the MAP equilibrium)
and `<output>_flow_signals.csv`. Predict mode writes the velocities at the
prior mean.

`tests/test_axisym_joint.f90` checks Eq. (4) at the outboard midplane with
`T_i` of the profiles to `1e-6` and the flow columns against central
differences. `tests/axisym_joint_cli.py` recovers planted `E_r` and `k_N` on
three knots from 30 velocities with 1 km/s noise within three posterior sd,
`E_r` to 1 %.

## Test

`tests/test_impurity_flow.f90` (CTest `tiago_impurity_flow`) on the analytic
limited Cerfon-Freidberg equilibrium of `tests/analytic`:

- `E + v x B - grad p_I / (Z e n_I)` vanishes as a vector at four points on and
  off the midplane, to `1.5e-14` relative, with `v x B` from the field of the
  G-EQDSK;
- at the outboard midplane `v_Z` equals (4) to `3e-14`;
- from 20 toroidal and 20 vertical views with 1 km/s noise, the planted
  `E_r`, `k_N` and the offset lie within 2.1 posterior sd of the posterior mean.
