"""Check saved phase_scan jobs and compare event-level angles against factor 16."""
import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np


def angles(data):
    """One row per event, with lower and higher lepton angle in degrees."""
    transverse = np.hypot(data[:, [2, 6]], data[:, [3, 7]])
    return np.sort(np.degrees(np.arctan2(transverse, data[:, [4, 8]])), axis=1)


def cdf_gap(x, y):
    values = np.union1d(x, y)
    def cdf(a):
        return np.searchsorted(np.sort(a), values, side="right") / len(a)
    return np.max(np.abs(cdf(x) - cdf(y)))


def check_kinematics(data, target, lepton, radiation=False, *, flagged=None):
    # Match the template's default-real literals before promoting to double.
    target_mass = {1: float(np.float32(.93827208)), 82: 208*float(np.float32(.931494))}[target]
    mass = float(np.float32(.00051099 if lepton == "ee" else .105658))
    particles = data[:, 1:].reshape(-1, 3, 4)
    total = particles.sum(axis=1)
    total[:, 0] -= data[:, 0] + target_mass
    total[:, 3] -= data[:, 0]
    energy = np.hypot(np.linalg.norm(particles[:, :, 1:], axis=2), [mass, mass, target_mass])
    errors = np.abs(energy - particles[:, :, 0])
    residual = np.max(errors)
    if flagged is not None:
        # Report recoil outliers without dropping events from the sampling study.
        flagged.extend((int(i + 1), float(errors[i, 2])) for i in np.flatnonzero(errors[:, 2] > 1e-6))
    if radiation:
        # The vector format omits photons. Momentum removed from a massive
        # lepton can exceed the energy loss by up to its rest mass.
        loss = -total[:, 0]
        if (np.min(loss) < -1e-8 or
                np.any(np.linalg.norm(total[:, 1:], axis=1) > loss + 2*mass + 1e-8)):
            raise ValueError("Unphysical missing energy or momentum")
    strict_error = residual if flagged is None else np.max(errors[:, :2])
    if (not radiation and np.max(np.abs(total)) > 1e-8) or strict_error > 1e-6:
        raise ValueError("Failed four-momentum or mass-shell check")
    return residual


def read_samples(folder, *, report_recoil=False):
    config = json.loads((folder / "scan.json").read_text())
    if not config["vectors"] or config["pilot"] or not config["integral"]:
        raise ValueError("Require full searches with --integral --vectors")
    with (folder / "jobs.csv").open() as stream:
        jobs = list(csv.DictReader(stream))
    if not jobs or any(j["status"] != "ok" for j in jobs):
        raise ValueError(f"Missing or failed jobs in {folder}")
    for job in jobs:
        key = tuple(job[k] for k in ["experiment", "Z", "theta_min", "theta_max", "phase", "seed"])
        path = folder / "_".join(key)
        log = (path / "job.log").read_text()
        for pattern in (r"Starting sampling iteration\s+\d+ with\s+(\d+)", r"test events\s+(\d+) Egamma"):
            if list(map(int, re.findall(pattern, log))) != [10**n for n in range(5, 9)]:
                raise ValueError(f"Incomplete search or integral in {path}")
        if config["coherent"] and "Opening variable-width cobrems file" not in log:
            raise ValueError(f"Missing spectrum in {path}")
        data = np.loadtxt(path / "vectors/vectors_1.txt", delimiter=",", ndmin=2)
        if data.shape != (config["events"], 13) or not np.isfinite(data).all():
            raise ValueError(f"Invalid vectors in {path}")
        lo, hi = map(float, key[2:4])
        theta = angles(data)
        if theta.min() < lo - 1e-5 or theta.max() > hi + 1e-5:
            raise ValueError(f"Out of range angle in {path}")
        if np.sum(theta[:, 1] > (lo + hi)/2) != int(job["upper_hits"]):
            raise ValueError(f"Upper-angle counter mismatch in {path}")
        flagged = [] if report_recoil else None
        job["shell_error_GeV"] = check_kinematics(
            data, int(job["Z"]), config["lepton"], config.get("berlin", False), flagged=flagged)
        if report_recoil:
            job["recoil_flags"] = flagged
        job.update(integral_nb=float(re.findall(r"total cross section nb\s+(\S+)", log)[-1]),
                   per_million=1e6*len(data)/int(job["attempts"]),
                   production_hz=len(data)/float(job["generation_s"]),
                   ns_per_proposal=1e9*float(job["generation_s"])/int(job["attempts"]),
                   max_deg=theta.max(), last_tenth=int(np.sum(theta[:, 1] >= hi - (hi-lo)/10)))
        yield key, job, theta, data


def analyze(folder):
    groups = {}
    for key, job, theta, data in read_samples(folder):
        groups.setdefault(key[:4] + key[5:], {})[int(job["phase"])] = (job, theta, data[:, 0])
    for key, samples in groups.items():
        if 16 not in samples:
            raise ValueError("Use compare_phase_seeds.py for independent samples")
        _, baseline, energy = samples[16]
        edges = np.linspace(float(key[2]), float(key[3]), 11)
        for phase, (job, theta, photon) in sorted(samples.items()):
            job.update(lower_gap=cdf_gap(theta[:, 0], baseline[:, 0]),
                       higher_gap=cdf_gap(theta[:, 1], baseline[:, 1]),
                       photon_gap=cdf_gap(photon, energy))
            # Compare joint cumulative fractions on a fixed 10 x 10 grid.
            def joint_cdf(pair):
                hist = np.histogram2d(*np.clip(pair, edges[0], edges[-1]).T, bins=edges)[0]
                return hist.cumsum(axis=0).cumsum(axis=1) / len(pair)
            job["joint_gap"] = np.max(np.abs(joint_cdf(theta) - joint_cdf(baseline)))
            counts = np.histogram(np.clip(theta[:, 1], *edges[[0, -1]]), bins=edges)[0]
            job.update({f"bin_{i+1}": n for i, n in enumerate(counts)})
            yield job


def plot(rows, output):
    """One panel per beam and spectrum for a single matched-seed comparison."""
    import matplotlib.pyplot as plt

    groups = sorted({(row["experiment"], row["spectrum"]) for row in rows})
    fig, axes = plt.subplots(len(groups), 3, figsize=(12, 2.2*len(groups)+1.7), squeeze=False)
    colors = ["#165589", "#009178", "#d56524"]
    for i, (exp, spectrum) in enumerate(groups):
        jobs = [r for r in rows if r["experiment"] == exp and r["spectrum"] == spectrum]
        if len({tuple(r[k] for k in ("Z", "theta_min", "theta_max", "seed")) for r in jobs}) != 1:
            raise ValueError("Plot requires one target, window and seed per experiment and spectrum")
        jobs.sort(key=lambda r: int(r["phase"]))
        a, b, c = axes[i]
        for ax in (a, b, c):
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.spines["bottom"].set_color("#cad5df")
            ax.tick_params(length=0, pad=5, colors="#334455", labelsize=9)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#e1e6ed", lw=0.8)
        for ax, key in [(a, "per_million"), (b, "production_hz")]:
            vals = [r[key] for r in jobs]
            bars = ax.bar([r["phase"] for r in jobs], vals, width=.58, color=colors)
            ax.bar_label(bars, labels=[f"{x:.3g}" for x in vals], padding=3, fontsize=10)
            ax.set_ylim(0, max(r[key] for r in rows if r["experiment"] == exp)*1.28)
            ax.set_yticks([])
        lo, hi = float(jobs[0]["theta_min"]), float(jobs[0]["theta_max"])
        label = "1/E" if spectrum == "1/E" else "Coherent"
        a.text(-.13, .5, f"{exp}\n{label}", transform=a.transAxes, ha="right", va="center",
               fontsize=11, weight="bold", color="#18324a")
        for j, row in enumerate(jobs):
            counts = np.array([row[f"bin_{k}"] for k in range(1, 11)])
            x = np.linspace(lo, hi, 11)[:-1]
            y = 100*np.cumsum(counts[::-1])[::-1]/int(row["accepted"])
            c.plot(x, y, color=colors[j % len(colors)], marker=["o", "s", "^"][j % 3],
                   lw=1.35, ms=4, mfc="white", label=row["phase"])
        c.set_yscale("log")
        c.set_ylim(.1, 140)
        c.set_yticks([.1, 1, 10, 100], ["0.1%", "1%", "10%", "100%"])
        c.set_xticks([lo, (hi+lo)/2, hi], [f"{v:g}°" for v in [lo, (hi+lo)/2, hi]])
        c.set_xlim(lo-.03*(hi-lo), hi)
    for ax, title in zip(axes[0], ["Accepted per million proposals", "Accepted pairs per second",
                                   "Pairs above θ threshold"]):
        ax.set_title(title, loc="left", pad=13, fontsize=12, weight="bold", color="#18324a")
    fig.subplots_adjust(left=.14, right=.97, top=.85, bottom=.11, hspace=.49, wspace=.30)
    fig.text(.035, .945, "RBHG v114   /   Angular sampling and throughput",
             color="#18324a", weight="bold", fontsize=18)
    fig.legend(*axes[0, 2].get_legend_handles_labels(), loc="upper right", frameon=False,
               ncol=3, bbox_to_anchor=(.98, .98))
    fig.text(.035, .034, "Bars show phase factor. Timing covers event generation only. "
             "Lines show the fraction with either lepton above each threshold.", fontsize=10)
    fig.savefig(output, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plot", type=Path, help="optional matched-seed comparison (matplotlib)")
    args = parser.parse_args()
    rows = [row for folder in args.folders for row in analyze(folder)]
    if args.plot:
        plot(rows, args.plot)
    with args.out.open("w") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
