"""Run independent RBHG v114 jobs using the RBHG Local source adapter."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
TEMPLATE = ROOT / "generators/RBHG/template_RBHG/temp_lepton_v114.f"


def parse_stats(log, events, phase):
    def numbers(pattern):
        return tuple(map(int, re.search(pattern, log).groups()))

    attempts, trials, hits = numbers(r"Proposal counts\s+(\d+)\s+(\d+)\s+(\d+)")
    failures, accepted = numbers(r"Total failures =\s+(\d+)\s+for\s+(\d+)\s+accepted events")
    bad, = numbers(r"Events exceeding max xsctn =\s+(\d+)")
    actual, = numbers(r"Phase space parameter =\s+(-?\d+)")
    if (actual != phase or accepted != events or attempts < accepted + failures
            or hits > min(trials, accepted) or trials > attempts):
        raise ValueError("inconsistent statistics")
    return dict(accepted=accepted, attempts=attempts, efficiency=accepted/attempts,
                upper_trials=trials, upper_hits=hits, bad_max=bad)


def build(adapter, output, pilot, berlin=False):
    # v114 initializes the exponent before the local adapter reads settings.nml.
    adapter.VARIABLES.append("phase_space")
    try:
        source = adapter.runtime_source(str(TEMPLATE))[0]
    finally:
        adapter.VARIABLES.pop()
    # Time the stages inside the benchmark copy, including any integration.
    for marker, insertion in [
        ("integer*8 attempts,", "integer*8 scan_clock,scan_start,scan_rate\n\t"),
        ("print *, 'Finding maximum", "call system_clock(scan_start,scan_rate)\n\t"),
        ("print *, '*** CROSS_MAX FOUND", "call system_clock(scan_clock)\n\t"
         "print *, 'Search seconds ',dble(scan_clock-scan_start)/scan_rate\n\t"
         "scan_start=scan_clock\n\t"),
        ("print *, 'Starting event generation", "call system_clock(scan_clock)\n\t"
         "print *, 'Integration seconds ',dble(scan_clock-scan_start)/scan_rate\n\t"
         "scan_start=scan_clock\n\tcall flush(6)\n\t"),
        ("failure=dble(attempts", "call system_clock(scan_clock)\n\t"
         "print *, 'Generation seconds ',dble(scan_clock-scan_start)/scan_rate\n\t"),
    ]:
        if source.count(marker) != 1:
            raise ValueError(f"Cannot instrument {marker}")
        source = source.replace(marker, insertion + marker)
    if berlin:
        # Restore the template's commented-out fallback only in the study copy.
        # Both leptons use the same pre-radiation t. Log once per affected call.
        marker = "bt=b_rad*t_rad"
        if source.count(marker) != 1:
            raise ValueError("Unexpected E_rad implementation")
        source = source.replace(marker, marker + """
        if (bt.le.0.d0) then
           print *, 'Nonpositive radiation thickness ',bt,t
           E_rad=E
           Eloss=0.d0
           return
        end if""")
    if pilot:
        counts = "100000,1000000,10000000,100000000,"
        if source.count(counts) != 1:
            raise ValueError("Unexpected maximum search schedule")
        source = source.replace(counts, "1000,10000,100000,1000000,")
    (output / "generator.f").write_text(source)
    subprocess.run(["gfortran", "-O3", "-std=legacy", "-ffixed-line-length-none",
                    "-fd-lines-as-code", "generator.f", "-o", "generator"], cwd=output, check=True)


def run(adapter, args, point):
    experiment, z, lo, hi, phase, seed = point
    row = dict(experiment=experiment, Z=z, theta_min=lo, theta_max=hi, phase=phase, seed=seed)
    folder = args.output / "_".join(map(str, point))
    folder.mkdir()
    config = dict(adapter.core.DEFAULTS)
    for key in adapter.LOGICALS.values():
        config[key] = False
    config.update(EXPERIMENT=experiment, LEPTON=args.lepton, FORM_FACTOR="FFN",
                  BH_XSCTN_FORMULATION="Heitler", POL_DEG="AMO")
    plane = "0" if experiment == "GlueX" else "135"
    if args.berlin:
        config.update(BH_XSCTN_FORMULATION="Berlin", POL_DEG=plane, INTERNAL_RADIATION=True)
    config.update(ASCII_VECTOR_OUTPUT=args.vectors, INTEGRAL_XSECTION=args.integral)
    if args.vectors:
        (folder / "vectors").mkdir()
    if args.coherent:
        # Select the tabulated intensity without changing polarization or matrix element.
        config.update(COBREMS_DISTRIBUTION=True, COBREMS_VARBIN=True)
        path, bins = adapter.core.select_spectrum(
            dict(config, POL_DEG=plane))
        row["spectrum"] = path.name
        (folder / "CobremsDistributions").mkdir()
        (folder / "CobremsDistributions/spectrum.dat").write_text(
            "".join(" ".join(map(str, values)) + "\n" for values in bins))
    else:
        row["spectrum"] = "1/E"
    prefix = experiment.upper()
    config[prefix + "_PHOTON_POLARIZATION"] = 1.0 if args.berlin else 0.0
    config[prefix + "_LEPTON_THETA_MIN"] = lo
    config[prefix + "_LEPTON_THETA_MAX"] = hi
    settings = re.sub(r" ztgt=\d+,", f" ztgt={z},", adapter.namelist(config))
    (folder / "settings.nml").write_text(settings.rstrip()[:-1] + f" phase_space={phase},\n/\n")
    start = time.monotonic()
    with (folder / "job.log").open("w") as log:
        try:
            result = subprocess.run([args.output / "generator", str(seed), "1", str(args.events)],
                                    cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout)
            row["status"] = "ok" if not result.returncode else f"exit_{result.returncode}"
        except subprocess.TimeoutExpired:
            row["status"] = "timeout"
    row["seconds"] = time.monotonic() - start
    if row["status"] == "ok":
        try:
            text = (folder / "job.log").read_text()
            row.update(parse_stats(text, args.events, phase))
            calls = text.count("Nonpositive radiation thickness")
            if calls % 2:
                raise ValueError("Expected paired radiation fallback calls")
            row["zero_loss_pairs"] = calls // 2
            for stage in ("Search", "Integration", "Generation"):
                row[stage.lower() + "_s"] = float(re.search(stage + r" seconds\s+(\S+)", text)[1])
            if args.vectors:
                with (folder / "vectors/vectors_1.txt").open() as vectors:
                    count = 0
                    for count, line in enumerate(vectors, 1):
                        if len(line.split(",")) != 13:
                            raise ValueError("invalid vector width")
                    if count != args.events:
                        raise ValueError("invalid vector count")
            row["events_s"] = args.events / row["seconds"]
        except (AttributeError, ValueError, TypeError, OSError):
            row["status"] = "invalid"
    return row


def summarize(rows, output):
    """Keep censored cells visible and exclude incomplete or suspect cells from ranking."""
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ("experiment", "Z", "theta_min", "theta_max", "phase"))
        groups.setdefault(key, []).append(row)
    cells = []
    for key, jobs in sorted(groups.items()):
        done = [r for r in jobs if r["status"] == "ok"]
        total = lambda name: sum(int(r[name]) for r in done)
        events = total("accepted")
        seconds = sum(float(r["seconds"]) for r in jobs)
        cell = dict(zip(("experiment", "Z", "theta_min", "theta_max", "phase"), key))
        cell.update(completed=len(done), scheduled=len(jobs), timeouts=sum(
            r["status"] == "timeout" for r in jobs), bad_max=total("bad_max"),
            events=events, seconds=seconds, events_s=events/seconds,
            per_million=1e6*events/total("attempts") if events else "",
            upper_hits=total("upper_hits"), upper_trials=total("upper_trials"),
            upper_fraction=total("upper_hits")/events if events else "",
            eligible=len(done) == len(jobs) and not total("bad_max"))
        cells.append(cell)
    for name, data in [("summary", cells), ("fastest", fastest(cells))]:
        with (output / (name + ".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, list(cells[0]))
            writer.writeheader()
            writer.writerows(data)


def fastest(cells):
    best = {}
    for cell in cells:
        key = tuple(cell[k] for k in ("experiment", "Z", "theta_min", "theta_max"))
        if cell["eligible"] and (key not in best or cell["events_s"] > best[key]["events_s"]):
            best[key] = cell
    return best.values()


def phase_code(value):
    if value.lower() == "log":
        return -1
    phase = int(value)
    if phase < 0:
        raise argparse.ArgumentTypeError("use a nonnegative integer or log")
    return phase


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--mac", type=Path, default=ROOT.parent / "RBHG_mac")
    p.add_argument("--berlin", action="store_true", help="fully polarized Berlin with both leptons radiating")
    p.add_argument("--independent", action="store_true", help="assign a unique seed to every scan job")
    p.add_argument("--coherent", action="store_true", help="use run 51038 or 101582 photon intensity")
    p.add_argument("--vectors", action="store_true", help="retain 13-column event files")
    p.add_argument("--integral", action="store_true", help="also evaluate the coherent-energy integral")
    p.add_argument("--pilot", action="store_true", help="use 1%% of the usual maximum search")
    p.add_argument("--phases", nargs="+", type=phase_code, default=[0, 1, 2, 4, 8, 16, 32, 64])
    p.add_argument("--min", nargs="+", type=float, default=[0.3, 0.75])
    p.add_argument("--max", nargs="+", type=float, default=[7., 14.])
    p.add_argument("--experiments", nargs="+", choices=["GlueX", "CPP"], default=["GlueX", "CPP"])
    p.add_argument("--cross-targets", action="store_true", help="test H and Pb at each beam setting")
    p.add_argument("--lepton", choices=["ee", "mu"], default="ee")
    p.add_argument("--events", type=int, default=100)
    p.add_argument("--seed", type=int, default=12345, help="first seed shared across settings")
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--timeout", type=float, default=120)
    args = p.parse_args()
    if args.berlin and (not args.coherent or args.lepton != "ee"):
        p.error("--berlin requires --coherent and electron pairs")
    if (min(args.events, args.workers, args.repeats, args.timeout) <= 0
            or not math.isfinite(args.timeout)
            or args.seed < 1 or args.seed + 7919*(args.repeats-1) > 2147483647
            or max(args.phases) > 2147483647 or args.events > 2147483647
            or not all(0 < a < b <= 180 for a in args.min for b in args.max)):
        p.error("require nonnegative integer phases, positive job sizes and 0 < min < max <= 180")
    sys.path.insert(0, str(args.mac.resolve() / ".development"))
    from rbhg_gui import engine
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    build(engine, args.output, args.pilot, args.berlin)
    metadata = dict(vars(args), template_sha256=hashlib.sha256(TEMPLATE.read_bytes()).hexdigest())
    (args.output / "scan.json").write_text(json.dumps(metadata, default=str, indent=2))
    beams = [(exp, z) for exp in args.experiments for z in (1, 82)
             if args.cross_targets or (exp == "GlueX") == (z == 1)]
    jobs = sorted(set((exp, z, lo, hi, phase, args.seed + 7919*i)
                      for (exp, z), lo, hi, phase, i in itertools.product(
                          beams, args.min, args.max, args.phases, range(args.repeats))))
    if args.independent:
        if args.seed + 7919*(len(jobs)-1) > 2147483647:
            p.error("seed range too large")
        jobs = [(*point[:-1], args.seed + 7919*i) for i, point in enumerate(jobs)]
    random.Random(114).shuffle(jobs)
    fields = ("experiment Z theta_min theta_max phase seed status seconds accepted attempts "
              "efficiency events_s upper_trials upper_hits bad_max spectrum search_s integration_s generation_s zero_loss_pairs").split()
    rows = []
    with (args.output / "jobs.csv").open("w", newline="") as f, ThreadPoolExecutor(args.workers) as pool:
        writer = csv.DictWriter(f, fields)
        writer.writeheader()
        for row in pool.map(lambda point: run(engine, args, point), jobs):
            writer.writerow(row)
            f.flush()
            rows.append(row)
    summarize(rows, args.output)


if __name__ == "__main__":
    main()
