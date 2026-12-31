"""tiago_edge_fit against the posterior integrated on a grid with separate formulas for the probes."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from edge_model import plasma

E, MI, ME = 1.602176634e-19, 2.01355321 * 1.66053906892e-27, 9.1093837139e-31
MODEL_SHARE, CORRELATION, GAIN, SHIFT = 0.05, 0.004, 0.1, 5e-4
TRUE = {"d": 0.8, "chi_e": 1.6, "density": 1.3e19}


def signal(p, kind, r, z, wall):
    n, te, ti, u, phi = plasma(p, r, z, wall)
    cs = math.sqrt(E * (te + ti) / MI)
    # Electrons reach a floating probe as fast as ions: n cs = n sqrt(8 e Te/pi me)/4 exp(-drop/Te).
    drop = te * math.log(math.sqrt(8 * E * te / (math.pi * ME)) / 4 / cs)
    return {"density": n, "te": te, "ti": ti, "current": (1 if wall else 0.5) * n * E * cs, "mach": u / cs,
            "potential": phi, "floating": phi - drop}[kind]


def places():
    x = np.linspace(0.001, 0.015, 8)
    out = [("mid", k, 1 + a, 0.02, "") for k in ("density", "te", "current", "mach", "potential", "ti") for a in x]
    return out + [("plate", k, 1 + a, -0.5, "target") for k in ("current", "floating") for a in x]


def write_signals(path, y, error):
    with open(path, "w") as f:
        print("probe,kind,r_m,phi_rad,z_m,surface,value,error", file=f)
        for (probe, kind, r, z, wall), a, b in zip(places(), y, error):
            print(probe, kind, f"{r:.16e}", 0.0, z, wall, f"{a:.16e}", f"{b:.16e}", sep=",", file=f)


def run(executable, root, name, **options):
    command = f"{sys.executable} {Path(__file__).parent / 'edge_model.py'}"
    items = dict(command=command, run_dir=str(root / name), output=str(root / name), signals=str(root / "signals.csv"),
                 parameter=["d", "chi_e"], start=[0.5, 1.0], sd=[1.0, 1.0], tolerance=1e-8, model_share=MODEL_SHARE,
                 correlation_m=CORRELATION) | options
    text = lambda v: ", ".join(map(text, v)) if isinstance(v, list) else f"'{v}'" if isinstance(v, str) else repr(v)
    (root / f"{name}.nml").write_text("&edge_fit\n" + "".join(f" {k} = {text(v)}\n" for k, v in items.items()) + "/\n")
    done = subprocess.run([executable, str(root / f"{name}.nml")], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    return done.stdout


def posterior(path):
    lines = path.read_text().splitlines()
    table = [a.split(",") for a in lines[3:]]
    return (float(lines[1][2:].split(",")[0]), [a[0] for a in table],
            np.array([[float(b) for b in a[1:]] for a in table]))


def errors(y, error, extra):
    """Covariance of the errors of measurement and model, and of the gain of the current."""
    c = np.diag(error**2)
    where = places()
    for i, a in enumerate(where):
        for j, b in enumerate(where):
            if a[:2] == b[:2]:
                top = max(abs(v) for v, w in zip(y, where) if w[:2] == a[:2])
                c[i, j] += (MODEL_SHARE * top)**2 * math.exp(-abs(a[2] - b[2]) / CORRELATION)
    return c + extra


def main(executable):
    where = places()
    rng = np.random.default_rng(7)
    exact = np.array([signal(TRUE, k, r, z, w != "") for _, k, r, z, w in where])
    kinds = np.array([a[0] + a[1] for a in where])
    top = np.array([abs(exact[kinds == k]).max() for k in kinds])
    error = 0.03 * top
    y = exact + error * rng.normal(size=len(exact))
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        write_signals(root / "signals.csv", y, error)
        true = dict(parameter=["d", "chi_e", "density"], start=[0.5, 1.0, 1e19], sd=[1.0, 1.0, 0.5])
        run(executable, root, "all", **true)
        evidence, names, table = posterior(root / "all_posterior.csv")
        assert names == ["d", "chi_e", "density"]
        # The parameters put in come back within the errors.
        off = table[:, 0] * np.exp(table[:, 1]) / np.array(list(TRUE.values()))
        miss = np.log(off)
        assert miss @ np.linalg.solve(table[:, 3:], miss) < 16.3, (off, table[:, 2])

        # Integral over a grid of 5 sd to each side with its own signals and covariance.
        side = [np.linspace(-5, 5, 25)] * 3
        chol = np.linalg.cholesky(table[:, 3:])
        inverse = np.linalg.inv(errors(y, error, 0))
        sign, logdet = np.linalg.slogdet(inverse)
        sd = np.array(true["sd"])
        logs, at = [], []
        for u in np.array(np.meshgrid(*side)).reshape(3, -1).T:
            t = table[:, 1] + chol @ u
            p = dict(zip(names, np.array(true["start"]) * np.exp(t)))
            r = np.array([signal(p, k, a, z, w != "") for _, k, a, z, w in where]) - y
            logs.append(-0.5 * (r @ inverse @ r + ((t / sd)**2).sum()))
            at.append(t)
        logs, at = np.array(logs), np.array(at)
        weight = np.exp(logs - logs.max())
        cell = np.linalg.det(chol) * (side[0][1] - side[0][0])**3
        integral = logs.max() + math.log(weight.sum() * cell) + 0.5 * logdet - 0.5 * (len(y) + 3) * math.log(2 * math.pi)
        integral -= np.log(sd).sum()
        weight /= weight.sum()
        mean = weight @ at
        spread = (at - mean).T @ (weight[:, None] * (at - mean))
        # The posterior is Gaussian up to third derivatives: 2 % of its width at these errors.
        assert (abs(mean - table[:, 1]) < 0.1 * table[:, 2]).all(), (mean, table[:, 1:3])
        np.testing.assert_allclose(np.sqrt(np.diag(spread)), table[:, 2], rtol=0.03)
        assert abs(integral - evidence) < 0.02, (integral, evidence)

        # Differences of whole plasmas give the same as the derivatives of the provider, also
        # with probes that may be displaced and have a gain. The latter hold the slopes of ln n
        # and ln T, which change by half the displacement over the decay length: 0.25 mm / 8 mm / 2,
        # so 2 % of a derivative and at most three times that of the width of the posterior.
        both = true | dict(shift_sd_m=SHIFT, gain_sd_current=GAIN)
        run(executable, root, "own", **both)
        run(executable, root, "between", difference=1e-3, **both)
        a, b = (posterior(root / f"{k}_posterior.csv") for k in ("own", "between"))
        assert a[1] == b[1] and len(a[1]) == 3 + 4 + 2
        np.testing.assert_allclose(a[2][:, 1] / a[2][:, 2], b[2][:, 1] / b[2][:, 2], atol=0.05)
        np.testing.assert_allclose(a[2][:, 2], b[2][:, 2], rtol=0.02)
        # A probe displaced by 1 mm is found there, and D is not spoiled by it.
        moved = np.array([signal(TRUE, k, r + 1e-3 * (q == "mid"), z, w != "") for q, k, r, z, w in where])
        write_signals(root / "signals.csv", moved, 0.003 * top)
        run(executable, root, "moved", **both | dict(model_share=0.0, shift_sd_m=2e-3))
        _, names, table = posterior(root / "moved_posterior.csv")
        assert abs(table[names.index("shift_r_m mid"), 1] - 1e-3) < 1e-4, table[:, :3]
        assert abs(math.log(table[0, 0] / TRUE["d"]) + table[0, 1]) < 0.05, table[:, :3]

        # Prediction of the first plasma: no fit, one plasma, the covariance by hand.
        write_signals(root / "signals.csv", y, error)
        out = run(executable, root, "next", posterior=str(root / "all_posterior.csv"), gain_sd_current=GAIN, **true)
        assert len(list((root / "next").glob("0*"))) == 1
        _, _, table = posterior(root / "all_posterior.csv")
        p = dict(zip(true["parameter"], table[:, 0] * np.exp(table[:, 1])))
        value = lambda q: np.array([signal(q, k, r, z, w != "") for _, k, r, z, w in where])
        jac = np.array([(value(p | {k: p[k] * 1.0001}) - value(p | {k: p[k] / 1.0001})) / (2 * math.log(1.0001)) for k in p]).T
        own = np.array([[value(p)[i] * (kinds[i] == k) for k in ("midcurrent", "platecurrent")] for i in range(len(y))])
        total = errors(y, error, jac @ table[:, 3:] @ jac.T + GAIN**2 * own @ own.T)
        r = value(p) - y
        chi2 = float(out.split("chi^2 of the prediction")[1].split()[0])
        assert abs(chi2 - r @ np.linalg.solve(total, r)) < 0.011, (chi2, r @ np.linalg.solve(total, r))
        made = list(csv.DictReader(open(root / "next_signals.csv")))
        np.testing.assert_allclose([float(a["sd"]) for a in made], np.sqrt(np.diag(total)), rtol=1e-5)

        # A plasma that the provider cannot calculate ends the fit with an error.
        bad = subprocess.run([executable, str(root / "all.nml").replace("all", "bad")], capture_output=True)
        assert bad.returncode != 0
        text = (root / "all.nml").read_text().replace(str(root / "all"), str(root / "none")).replace("edge_model.py", "absent.py")
        (root / "none.nml").write_text(text)
        assert subprocess.run([executable, str(root / "none.nml")], capture_output=True).returncode != 0


if __name__ == "__main__":
    main(sys.argv[1])
