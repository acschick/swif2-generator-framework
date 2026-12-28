"""Pool independent v114 scans. Compare each sampler to factor 16 within each setting."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp

from check_phase_vectors import read_samples


def observations(data, theta, z, plane=0):
    # The recoil is computed before either lepton radiates.
    mt = float(np.float32(.93827208)) if z == 1 else 208 * float(np.float32(.931494))
    loss = data[:, 0] + mt - data[:, [1, 5, 9]].sum(axis=1)
    t = (data[:, 10:13]**2).sum(axis=1) - (data[:, 9] - mt)**2
    threshold = (np.e - 2) * float(np.float32(.00051099))**2
    # Reconstruct J_T from the final vectors as in the Berlin histogram.
    jt = (data[:, 2:4] * (data[:, 5] / (data[:, 1] - data[:, 4]))[:, None] +
          data[:, 6:8] * (data[:, 1] / (data[:, 5] - data[:, 8]))[:, None])
    phi = np.arctan2(jt[:, 1], jt[:, 0]) - np.deg2rad(plane)
    return dict(low=theta[:, 0], high=theta[:, 1], photon=data[:, 0],
                cos2phi=np.cos(2*phi), loss=loss, below=t <= threshold)


def pool(folder, used):
    cfg = json.loads((folder / "scan.json").read_text())
    if not cfg["independent"] or cfg["lepton"] != "ee" or not cfg["coherent"]:
        raise ValueError("Expected independent electron-pair scans with coherent spectra")
    grouped = {}
    for key, job, theta, data in read_samples(folder, report_recoil=True):
        exp, z, lo, hi, phase, seed = key
        if seed in used:
            raise ValueError(f"Duplicate seed {seed}")
        used.add(seed)
        obs = observations(data, theta, int(z), 135 if cfg["berlin"] and exp == "CPP" else 0)
        if cfg["berlin"]:
            if (obs["below"].sum() != int(job["zero_loss_pairs"]) or
                    np.any(np.abs(obs["loss"][obs["below"]]) > 1e-8)):
                raise ValueError(f"Radiation fallback mismatch for {key}")
        grouped.setdefault(key[:4], {}).setdefault(int(phase), []).append((job, obs))
    for key, samples in grouped.items():
        if set(samples) != set(cfg["phases"]) or 16 not in samples:
            raise ValueError("Expected complete scan including phase 16")
        if any(len(s) != cfg["repeats"] for s in samples.values()):
            raise ValueError("Missing seed")
        observations_by_phase = {
            phase: {name: np.concatenate([obs[name] for _, obs in pairs])
                    for name in pairs[0][1]} for phase, pairs in samples.items()}
        ref = observations_by_phase[16]
        for phase in sorted(samples, key=lambda n: n if n >= 0 else np.inf):
            jobs = [j for j, _ in samples[phase]]
            obs = observations_by_phase[phase]
            yield stats(key, cfg["berlin"], phase, jobs, obs, ref)


def stats(key, berlin, phase, jobs, obs, ref):
    exp, z, lo, hi = key
    edges = np.linspace(float(lo), float(hi), 11)
    n = len(obs["high"])

    def total(name):
        return sum(float(job[name]) for job in jobs)

    def cumulative(x):
        hist = np.histogram2d(x["low"], x["high"], bins=edges)[0]
        if hist.sum() != n:
            raise ValueError("Out-of-range angles")
        return hist.cumsum(0).cumsum(1) / n

    upper = obs["high"] > edges[5]
    p = upper.mean()
    p0 = np.mean(ref["high"] > edges[5])
    # Independent binomial standard errors for a difference of two proportions.
    error = 1.96*np.sqrt((p*(1-p) + p0*(1-p0))/n) if phase != 16 else 0.
    rates = [int(j["accepted"])/float(j["generation_s"]) for j in jobs]
    integrals = [float(j["integral_nb"]) for j in jobs]
    row = dict(experiment=exp, Z=z, theta_min=lo, theta_max=hi,
               model="Berlin+rad" if berlin else "Heitler", phase="log" if phase == -1 else phase,
               seeds=" ".join(sorted(j["seed"] for j in jobs)), events=n,
               proposals=int(total("attempts")), bad_max=int(total("bad_max")),
               fallback=int(total("zero_loss_pairs")), per_million=1e6*n/total("attempts"),
               production_hz=n/total("generation_s"), min_hz=min(rates), max_hz=max(rates),
               whole_hz=n/total("seconds"), ns_per_trial=1e9*total("generation_s")/total("attempts"),
               integral_nb=np.mean(integrals), integral_sd_nb=np.std(integrals, ddof=1),
               upper=upper.sum(), upper_pct=100*p, difference_pp=100*(p-p0),
               ci_low_pp=100*(p-p0-error), ci_high_pp=100*(p-p0+error),
               joint_gap=np.max(np.abs(cumulative(obs)-cumulative(ref))),
               mean_cos2phi=obs["cos2phi"].mean(), loss_above_1MeV=(obs["loss"] > .001).sum())
    row["recoil_flags_seed_row_keV"] = " ".join(
        f"{j['seed']}/{line}/{error*1e6:.6g}" for j in jobs for line, error in j["recoil_flags"])
    if row["recoil_flags_seed_row_keV"]:
        print("Recoil energy outliers (seed/line/keV)", row["recoil_flags_seed_row_keV"])
    for metric in ["low", "high", "photon", "cos2phi"] + (["loss"] if berlin else []):
        result = ks_2samp(obs[metric], ref[metric], method="asymp")
        row[metric + "_gap"] = result.statistic
        row[metric + "_p"] = result.pvalue
    counts = np.histogram(obs["high"], bins=edges)[0]
    row.update({f"bin_{i+1}": count for i, count in enumerate(counts)})
    return row


def plot(rows, path):
    """Show pooled production speeds with individual seed ranges and tail differences."""
    import matplotlib.pyplot as plt

    palette = {"16": "#567087", "128": "#17796e", "256": "#c36a18", "log": "#6642a4"}
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ("experiment", "model", "theta_min", "theta_max"))
        groups.setdefault(key, []).append(row)
    fig, axes = plt.subplots(len(groups), 2, figsize=(11, 2.12*len(groups)+1.85), squeeze=False)
    fig.subplots_adjust(left=.225, right=.96, top=.84, bottom=.115, hspace=.5, wspace=.27)
    width = max(max(abs(r["ci_low_pp"]), abs(r["ci_high_pp"])) for r in rows)
    for i, ((exp, model, lo, hi), samples) in enumerate(groups.items()):
        a, b = axes[i]
        for ax in (a, b):
            ax.set_ylim(len(samples)-.45, -.55)
            ax.set_yticks([])
            ax.set_axisbelow(True)
            ax.tick_params(length=0, labelsize=9, colors="#425567")
            ax.spines[:].set_visible(False)
            ax.grid(axis="x", color="#e2e7ec")
        a.set_xlim(0, max(s["max_hz"] for s in samples)*1.24)
        a.set_yticks(range(len(samples)), [str(s["phase"]) for s in samples])
        a.text(-.21, .5, f"{exp}   {model}\n{lo}°–{hi}°", transform=a.transAxes,
               fontsize=10, fontweight="bold", va="center", ha="right", color="#142e44")
        b.set_xlim(-width*1.1, width*1.1)
        b.axvline(0, color="#8293a4", linewidth=1)
        for j, s in enumerate(samples):
            color = palette.get(str(s["phase"]), "#567087")
            v = s["production_hz"]
            a.barh(j, v, height=.58, color=color, alpha=.88)
            a.hlines(j, s["min_hz"], s["max_hz"], lw=1.6, color="#152838")
            a.plot(v, j, "o", ms=4, color="#152838")
            a.annotate(f"{v:.3g}", (s["max_hz"], j), (7, 0), textcoords="offset points",
                       va="center", fontsize=9)
            if s["phase"] != 16:
                b.hlines(j, s["ci_low_pp"], s["ci_high_pp"], lw=2, color=color)
                b.plot(s["difference_pp"], j, "o", color=color)
            else:
                b.text(.54, j, "Reference", transform=b.get_yaxis_transform(), va="center",
                       color="#526578", fontsize=9)
    axes[0, 0].set_title("Accepted pairs per second", loc="left", pad=12, fontweight="bold")
    axes[0, 1].set_title("Upper-half change vs. 16 (percentage points)", loc="left", pad=12,
                         fontweight="bold", fontsize=11)
    fig.text(.04, .943, "RBHG v114   /   Independent seed comparisons", fontsize=17,
             fontweight="bold", color="#142e44")
    fig.text(.04, .904, "Coherent spectra   •   Three jobs per setting   •   Berlin uses full polarization and internal radiation",
             fontsize=10, color="#40556a")
    fig.text(.04, .045, "Left: pooled generation rate and range across seeds.   Right: pairs with either angle above the midpoint, with approximate 95% intervals.",
             fontsize=9, color="#40556a")
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    used = set()
    rows = [row for folder in args.folders for row in pool(folder, used)]
    if args.plot:
        plot(rows, args.plot)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with args.out.open("w") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
