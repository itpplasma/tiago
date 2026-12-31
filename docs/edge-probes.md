# Edge transport from probe measurements

`tiago_edge_fit` finds the parameters of an edge plasma code, such as diffusivities, from the measurements of probes and point diagnostics,
with their uncertainties. It then predicts the signals of another plasma without a further fit.

## Model

The code calculates the plasma \(\mathbf q(\mathbf x;p)=(n_e,T_e,T_i,u,\phi)\) for the parameters \(p_j=p_{0j}e^{\theta_j}\):
density, temperatures in eV, flow along the field and potential. The signals at \(\mathbf x\), with \(c_s^2=e(T_e+T_i)/m_i\), are

| `kind` | Signal | Unit |
|---|---|---|
| `density`, `te`, `ti`, `potential` | the quantity itself | m⁻³, eV, eV, V |
| `current` | \(j_{sat}=\sigma\,e\,n_ec_s\) | A/m² |
| `mach` | \(u/c_s\) | |
| `floating` | \(V_f=\phi-\frac{T_e}2\ln\frac{m_iT_e}{2\pi m_e(T_e+T_i)}\) | V |

\(\sigma=\frac12\) for a probe in the plasma, where the density falls to half on the way to the sheath, and 1 for a probe in a wall, where
\(n_e\) is the density at the sheath. \(V_f\) follows from equal fluxes of ions and Maxwellian electrons without secondary emission,

$$n_ec_s=\frac{n_e}4\sqrt{\frac{8eT_e}{\pi m_e}}\,e^{-(\phi-V_f)/T_e}.$$

A probe may be displaced by \(\delta\) in \((R,Z)\), common to all its signals, and has a gain \(e^g\) for each kind. The slopes of
\(\ln n_e\), \(\ln T\), \(u\) and \(\phi\) are constant over \(\delta\). With \(y\) the calculated signals and \(d\) the measured ones the posterior is

$$-2\ln P=(y-d)^TC^{-1}(y-d)+\sum_j\frac{\theta_j^2}{s_j^2}+\sum\frac{\delta^2}{s_\delta^2}+\sum\frac{g^2}{s_g^2}+\text{const},$$

$$C_{ik}=\epsilon_i^2\delta_{ik}+\mu^2\,d_{max}^2\,e^{-|\mathbf x_i-\mathbf x_k|/\ell}.$$

\(\epsilon\) is the error of the measurement. The second term is the error of the code, a share \(\mu\) of the largest value \(d_{max}\) of a probe
and kind, correlated over the length \(\ell\). Without it, hundreds of points of one profile would fix the parameters far better than the code deserves.
The evidence that the program prints compares values of \(\mu\) and \(\ell\).

Levenberg-Marquardt steps find the maximum, the inverse curvature there is the covariance of \(\theta,\delta,g\).

## Input

`tiago_edge_fit input.nml` reads

```fortran
&edge_fit
  command = 'edge_forward.py edge_transport case.nml'
  run_dir = 'runs', signals = 'signals.csv', output = 'fit'
  parameter = 'd', 'chi_e', 'chi_i'      ! names that the command knows
  start = 0.3, 1.0, 1.0                  ! p_0, the centre of the prior
  sd = 1.0, 1.0, 1.0                     ! s, of ln p
  shift_sd_m = 0.002, gain_sd_current = 0.1
  model_share = 0.1, correlation_m = 0.01
/
```

`signals.csv` has the columns `probe,kind,r_m,phi_rad,z_m,surface,value,error`. `surface` is the name of the wall that holds the probe, or empty.
Further options are `gain_sd_density`, `gain_sd_temperature`, `gain_sd_mach`, `ion_mass_u`, `difference`, `tolerance`, `max_iterations`.

| Output | Content |
|---|---|
| `fit_posterior.csv` | evidence, \(\chi^2\), values, standard deviations and covariance of all unknowns |
| `fit_signals.csv` | measured and calculated signals with the standard deviation of their difference |

With `posterior = 'fit_posterior.csv'` nothing is fitted. The signals are predicted with the parameters and covariance of that fit, and \(\chi^2\) of the
prediction includes the errors of the parameters, of the probes, of the measurement and of the code.

## Edge code

TIAGO writes `run_dir/points.csv` with `r_m,phi_rad,z_m,surface` and for each plasma `run_dir/NNNN/parameters.csv` with `parameter,value`. It calls the command
with the directories of all plasmas it needs. The command writes `sample.csv` into each,

```
point,derivative,ne_m3,te_ev,ti_ev,flow_m_s,potential_v
1,value,...
1,r,...          slopes in R and Z [1/m]
1,z,...
1,ln_d,...       derivative in the logarithm of the parameter d
```

A missing or incomplete `sample.csv` counts as a plasma that does not exist, and the fit takes a shorter step. Plasmas that are there for the same parameters are not
calculated again, so an interrupted fit continues. Without the rows `ln_...`, or where they are not exact, `difference = 0.05` takes central
differences with this step in \(\ln p\) from two plasmas per parameter, asked for in one call.

MILCA writes this file itself (`probe_csv` of its `edge_transport`).

## Checks

`tiago_edge_fit` in CTest uses an analytic scrape-off layer with exponential profiles and compares with separate formulas in Python:

| Check | Agreement |
|---|---|
| mean of the posterior against the integral over a grid of three parameters | 0.1 standard deviations |
| standard deviations against the same integral | 3 % |
| evidence against the same integral | 0.02 |
| parameters put in | within the 0.1 % quantile of \(\chi^2\) |
| derivatives of the code against differences of whole plasmas | 0.05 standard deviations |
| probe displaced by 1 mm | found within 0.1 mm |
| \(\chi^2\) of a prediction against the covariance by hand | 0.01 |

## Limits

The posterior is Gaussian around one maximum. Slopes hold for displacements well below the decay length. The error of the code is given, not learned.
A probe does not disturb the plasma. Fluctuations enter only through the mean values.
