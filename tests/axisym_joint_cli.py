"""Joint mode of tiago_axisym_fit with a provider stand-in that returns the
FreeGS TestTokamakSensor G-EQDSK for every request.

Usage: axisym_joint_cli.py TIAGO_AXISYM_FIT GEQDSK MACHINE STUB WORKDIR

Predict mode writes n_e and T_e at 12 outboard points from known profiles
(the prior table). Fitted with 2 % noise from a prior table 30 % too high,
the MAP profiles must recover the known ones within three Laplace sd or 2 %
at s = 0.05 ... 0.2, where the probes are and the sd is below 5 %, and the
profile tables and the edge table of the MAP and two draws, solved by two
provider processes, must be written. Impurity velocities predicted at planted
E_r and k_N on three knots, with 1 km/s noise, must give them back within three
Laplace sd, with E_r at the middle knot to better than 20 %.
"""
import csv
import subprocess
import sys
from pathlib import Path

import math
import re

exe, geqdsk, machine, stub, work = sys.argv[1:6]
work = Path(work)
work.mkdir(parents=True, exist_ok=True)


def ne(s):
    return 1.0e19 * (1 - 0.6 * s * s)


def te(s):
    return 300.0 * (1 - 0.8 * s * s)


def table(path, factor):
    with open(path, "w") as fh:
        fh.write("s,ne,te,ti,zeff\n")
        for k in range(21):
            s = k / 20
            fh.write(f"{s},{factor * ne(s)},{factor * te(s)},{factor * te(s)},1.5\n")


table(work / "truth.csv", 1.0)
table(work / "prior.csv", 1.3)
labels = [line.split()[1] for line in open(machine)
          if line.split() and line.split()[0] in ("flux", "pickup", "rogowski")]
with open(work / "measurements.csv", "w") as fh:
    fh.write("label,value,sigma\n")
    for label in labels:
        fh.write(f"{label},0,1\n")


def probes(path, values=None):
    with open(path, "w") as fh:
        fh.write("group,quantity,R,phi,Z,value,sigma\n")
        k = 0
        for q in (1, 2):
            for i in range(12):
                v = values[k] if values else 1.0
                fh.write(f"1,{q},{1.15 + 0.30 * i / 11},0,0.05,{v},{0.02 * abs(v)}\n")
                k += 1


def namelist(path, predict, prior):
    path.write_text(f"""&axisym_fit
 machine = '{machine}', provider = 'sh {stub} {geqdsk}', workdir = '{work / "solve"}',
 measurements = '{work / "measurements.csv"}', output = '{work / ("predict" if predict else "fit")}',
 coil_current = 0, 0, 0, 0, plasma_current = 2e5,
 parameters = 'PLASMA_CURRENT', parameter_scale = 2e5, prior_values = 2e5, prior_sigma = 2e3,
 probes_file = '{work / "probes.csv"}', prior_table = '{prior}',
 breakpoints = 0, 0.3, 0.6, 0.85, 0.95, 1.0, z_imp = 6.0, sigma_f = 1.0, 1.0, 1.0,
 model_rel = 0.0, pressure_psin = 0.3, 0.6, pressure_sigma = 1e9, 1e9,
 provider_jobs = 2, draws = 2, edge_psin = 0.5,
 {"predict_geqdsk = '" + geqdsk + "'," if predict else ""}
/
""")


probes(work / "probes.csv")
namelist(work / "predict.nml", True, work / "truth.csv")
subprocess.run([exe, str(work / "predict.nml")], check=True, capture_output=True)
pred = [float(r["predicted"]) for r in csv.DictReader(open(work / "predict_profile_signals.csv"))]
noise = [math.sin(3.1 * k) for k in range(len(pred))]
probes(work / "probes.csv", [p * (1 + 0.02 * n) for p, n in zip(pred, noise)])
namelist(work / "fit.nml", False, work / "prior.csv")
subprocess.run([exe, str(work / "fit.nml")], check=True, capture_output=True)

failures = 0
for r in csv.DictReader(open(work / "fit_profiles.csv")):
    s = float(r["s"])
    if not 0.05 <= s <= 0.2:
        continue
    for key, f in (("ne", ne), ("te", te)):
        err = abs(float(r[key]) - f(s))
        if float(r[key + "_sd"]) > 0.05 * f(s) or err > max(3 * float(r[key + "_sd"]), 0.02 * f(s)):
            print(f"{key} at s = {s}: {float(r[key]):.4g} against {f(s):.4g}, sd {float(r[key + '_sd']):.3g}")
            failures += 1
names = [r["name"] for r in csv.DictReader(open(work / "fit_parameters.csv"))]
if not any(n.startswith("LATENT(") for n in names):
    print("no profile latents in fit_parameters.csv")
    failures += 1
if len(list(csv.DictReader(open(work / "fit_profile_signals.csv")))) != 24:
    print("fit_profile_signals.csv does not hold the 24 probe signals")
    failures += 1
samples = {r["sample"] for r in csv.DictReader(open(work / "fit_edge.csv"))}
if samples != {"0", "1", "2"}:
    print(f"fit_edge.csv holds samples {sorted(samples)}, not the MAP and two draws")
    failures += 1

# Flow latents: velocities predicted at the planted E_r and k_N (prior mean in
# predict mode) with the known T_i, fitted from a zero prior mean.
truth_er, truth_kn = [1.5e4, 2.5e4, 1.0e4], [0.8, -0.5, 1.2]


def velocities(path, values=None):
    rows = [(1, 1.31 + 0.14 * i / 9, 0.04, 0, 1, 0) for i in range(10)]
    rows += [(2, 1.31 + 0.14 * i / 9, 0.04, 0, 0, 1) for i in range(10)]
    rows += [(1, 1.12 + 0.12 * i / 9, 0.04, 0, 1, 0) for i in range(10)]
    with open(path, "w") as fh:
        fh.write("group,R,Z,l_R,l_phi,l_Z,value,sigma\n")
        for k, (g, r, z, lr, lp, lz) in enumerate(rows):
            v = values[k] if values else 0.0
            fh.write(f"{g},{r},{z},{lr},{lp},{lz},{v},1e3\n")


def flow_namelist(path, predict):
    text = (work / "fit.nml").read_text().replace("/\n", "")
    text = text.replace(str(work / "fit"), str(work / ("flow_predict" if predict else "flow_fit")))
    text = text.replace(str(work / "prior.csv"), str(work / "truth.csv"))
    mean = (f"er_mean = {', '.join(map(str, truth_er))}, kn_mean = {', '.join(map(str, truth_kn))},"
            if predict else "er_mean = 0, kn_mean = 0,")
    path.write_text(text + f""" velocities = '{work / "velocities.csv"}', flow_knots = 0.02, 0.1, 0.3,
 {mean} er_sd = 5e4, kn_sd = 3, an_mean = 1, an_sd = 0, offset_sd = 2e3, 0,
 {"predict_geqdsk = '" + geqdsk + "'," if predict else ""}
/
""")


velocities(work / "velocities.csv")
flow_namelist(work / "flow_predict.nml", True)
subprocess.run([exe, str(work / "flow_predict.nml")], check=True, capture_output=True)
pred = [float(r["predicted"]) for r in csv.DictReader(open(work / "flow_predict_flow_signals.csv"))]
velocities(work / "velocities.csv", [v + 1e3 * math.sin(2.3 * k) for k, v in enumerate(pred)])
flow_namelist(work / "flow_fit.nml", False)
subprocess.run([exe, str(work / "flow_fit.nml")], check=True, capture_output=True)
fitted = {r["name"]: (float(r["value"]), float(r["sd"])) for r in csv.DictReader(open(work / "flow_fit_parameters.csv"))}
for k, (er, kn) in enumerate(zip(truth_er, truth_kn), start=1):
    for name, t in ((f"ER({k})", er), (f"KN({k})", kn)):
        v, sd = fitted[name]
        print(f"{name}: {v:.4g} +- {sd:.3g}, planted {t:.4g}")
        if abs(v - t) > 3 * sd:
            failures += 1
if not fitted["ER(2)"][1] < 0.2 * truth_er[1]:
    print("ER(2) not constrained by the velocities")
    failures += 1
# A restart from flow_fit_parameters.csv starts every parameter and latent at its MAP.
text = (work / "flow_fit.nml").read_text().replace(str(work / "flow_fit"), str(work / "flow_restart"))
text = re.sub(r"max_iterations = \d+", "max_iterations = 0", text)
(work / "flow_restart.nml").write_text(text.replace("/\n", f" restart = '{work / 'flow_fit_parameters.csv'}',\n/\n"))
subprocess.run([exe, str(work / "flow_restart.nml")], check=True, capture_output=True)
for old, new in zip(csv.DictReader(open(work / "flow_fit_parameters.csv")),
                    csv.DictReader(open(work / "flow_restart_parameters.csv")), strict=True):
    if old["name"] != new["name"] or not math.isclose(float(new["start"]), float(old["value"]),
                                                      rel_tol=1e-10, abs_tol=1e-12):
        print(f"restart: {new['name']} starts at {new['start']}, MAP {old['name']} {old['value']}")
        failures += 1
if len(list(csv.DictReader(open(work / "flow_fit_flow.csv")))) != 99:
    print("flow_fit_flow.csv does not hold 99 radii")
    failures += 1
print(f"{failures} failures")
sys.exit(1 if failures else 0)
