# RBHG v114 angular sampling

[Latest independent-seed results](#independent-results) include direct log sampling and polarized Berlin. Review the [radiation caveat](#radiation-caveat) for CPP.

Use these lines in a SWIF2 configuration. Give each comparison its own study name to avoid reusing previous output.

```
FORTRAN_TEMPLATE             temp_lepton_v114.f
PHASE_FACTOR                 16
```

The exponent defaults to 16. The launcher records it in the experiment parameters and rejects explicit settings on unsupported templates. Existing v113 configurations remain valid. Zero samples uniformly in cos θ. For a positive integer N, RBHG draws each lepton uniformly between the two bounds transformed by θ^(1/N), then raises that draw to N and applies the Jacobian. N = 1 samples uniformly in θ. With positive lower bounds, large N approaches uniform sampling in log θ. For example, at 0.75°–14° and N = 16, approximately 23.5% of single-lepton proposals lie above the arithmetic midpoint. The corresponding probability for either lepton is about 41.5%.

The framework owns [the source](../template_RBHG/temp_lepton_v114.f). The scan uses the sibling RBHG_mac checkout's Python adapter directly. For the desktop version picker, a local relative symlink from `RBHG_mac/Fortran templates/lepton_v114.f` can point to the same file. Keep that link local. A standalone Mac distribution needs the actual source instead. The existing GUI uses the literal 16 default. Use the scan command for configurable factors without rebuilding the app.

Run the phase tests from the framework root with `python3 -m unittest discover -s generators/RBHG/phase_study`. The Mac adapter is only required to generate scan data. The vector checks use NumPy and the independent-seed comparison uses SciPy.

## Run a grid on the Mac

From the framework root with Python 3 and gfortran, choose a new output directory per run.

```sh
python3 generators/RBHG/phase_study/phase_scan.py output/screen --pilot \
  --min 0.3 0.75 --max 7 14 --phases 1 2 4 8 16 32 64 128 \
  --events 60 --repeats 2 --workers 6 --timeout 12

python3 generators/RBHG/phase_study/phase_scan.py output/confirm \
  --experiments GlueX --min 0.75 --max 14 --phases 16 64 128 \
  --events 5000 --repeats 5 --workers 4 --timeout 600
```

Use `--mac PATH` for a different RBHG_mac checkout, `--cross-targets` for both H and Pb under each beam setting, or `--lepton mu` for muons. The runner compiles once with -O3, shuffles the Cartesian product and uses matched seeds across settings. Each worker has a separate working directory, settings file and log. The default maximum search uses 111,100,000 trials. Pilot runs use 1,111,000 trials in the generated copy only. Shortening the search can underestimate the maximum and inflate acceptance. Recheck candidates using the full search.

The benchmark isolates unpolarized Heitler generation with a 1/E spectrum, FFN and the full physical x range. GlueX uses 7–11.4 GeV and CPP uses 4.5–6 GeV. Radiation, cross-section integration, histograms and vector writing are off. Run times include the maximum search and exclude compilation. Machine load and subprocess timing resolution affect short jobs.

- `scan.json` records parameters and template hash. `jobs.csv` records seed, status, wall seconds and raw statistics.
- `summary.csv` pools accepted events over all proposals in completed jobs, including retries omitted by the legacy rejection counter. Throughput divides completed events by the sum of worker seconds including timeouts.
- `upper_trials` counts proposals reaching angular sampling with either lepton above the arithmetic midpoint. `upper_hits` counts accepted pairs in that region before radiation. Compare upper_hits / accepted across factors to check for shifts. Compare upper_hits / upper_trials for conditional efficiency.
- `fastest.csv` lists the highest observed events/s among settings with every repeat complete and no observed maximum exceedance. Windows without eligible settings are omitted. A maximum exceedance means RBHG changed the rejection bound during generation. Zero observed exceedances cannot prove the bound valid.

## Initial Mac measurements

[All measured settings](RBHG_phase_results.csv) cover 310 electron-pair jobs. 284 completed with 37,840 accepted pairs and zero observed maximum exceedances. The 26 timeouts occurred at 0, 1 or 2. Timeout limits varied by scan. Only compare timings within a scan. Some scans overlapped on the Mac.

| Scan | Search | Events per job | Seeds | Workers | Timeout (s) | Completed |
|---|---|---:|---:|---:|---:|---:|
| screen | pilot | 60 | 2 | 6 | 12 | 114/128 |
| angles | pilot | 150 | 3 | 5 | 20 | 120/120 |
| targets | pilot | 200 | 3 | 4 | 7 | 36/48 |
| full | full | 500 | 2 | 3 | 150 | 8/8 |
| cpp | full | 300 | 2 | 6 | 180 | 6/6 |

### Full maximum search

| Beam and target | θ range | Factor | Accepted per million proposals | Events/s | Upper-angle pairs |
|---|---|---:|---:|---:|---:|
| GlueX H | 0.75°–14° | 16 | 33.97 | 33.14 | 67/1000 |
| GlueX H | 0.75°–14° | 128 | 39.87 | 31.23 | 77/1000 |
| CPP Pb | 0.75°–14° | 16 | 30.71 | 12.62 | 54/1000 |
| CPP Pb | 0.75°–14° | 128 | 34.50 | 13.04 | 59/1000 |
| CPP Pb | 0.3°–7° | 16 | 7.76 | 6.20 | 25/600 |
| CPP Pb | 0.3°–7° | 64 | 8.60 | 6.32 | 29/600 |
| CPP Pb | 0.3°–7° | 128 | 8.68 | 6.30 | 24/600 |

128 improved acceptance by 12–17% over 16 here. The fixed search cost dominates short jobs. CPP at 0.3°–7° shows almost identical throughput at 64 and 128. The upper-angle counts show no consistent loss with increasing factor, but the samples cannot exclude small shifts or localized distortions.

### Fastest observed pilot factors

| θ range | GlueX H | CPP Pb |
|---|---:|---:|
| 0.3°–7° | 64 | 128 |
| 0.3°–14° | 64 | 64 |
| 0.75°–5.3° | 32 | 64 |
| 0.75°–7° | 16 | 16 |
| 0.75°–13.12° | 128 | 32 |
| 0.75°–14° | 128 | 128 |
| 1.5°–5.3° | 16 | 256 |
| 1.5°–13.12° | 64 | 32 |

The screen used powers of two from 1 through 128 for maxima of 7° and 14°. The angles scan used powers of two from 16 through 256 for the other maxima. The target scan repeated 0.75°–7° at 0, 16, 64 and 128 with both targets at each beam setting. At factor 16, switching from H to Pb reduced acceptance from 59.3 to 31.0 per million at GlueX energies and 84.7 to 49.9 at CPP energies. In this longer pilot the fastest factors were 64 or 128, illustrating the uncertainty in the short-job ranking.

Keep 16 as the compatibility default. Compare 64 and 128 against it at production job sizes, with additional seeds, the intended beam spectrum and radiation settings. Check binned single-lepton and joint angular distributions before changing production defaults. These measurements cannot establish a universal optimum or a separate best exponent for each target.

## Larger runs with the full integral, spectra and saved vectors

Each comparison uses unpolarized Heitler electron pairs, FFN and no radiation. The two spectrum choices are 1/E and the 649-bin intensity tables shipped with RBHG Local for GlueX 51038 and CPP 101582. Only the intensity changes. A polarized Berlin comparison would also change the matrix element. The integral is computed at 8.8 or 5.7 GeV, so it should agree between spectra at the same factor and seed.

The following commands reproduce the settings. Use fresh output folders. The measured runs overlapped on the Mac, so elapsed times will vary. Each executable runs all four stages of the maximum search, all four stages of the integral (111,100,000 trials each across four stages), then accept–reject until its requested number of pairs has been written. Stage timings come from Fortran system_clock. The event loop timing includes vector writing.

```sh
scan=generators/RBHG/phase_study/phase_scan.py
for mode in base peak; do
    flag=""
    if [ "$mode" = peak ]; then flag="--coherent"; fi
    python3 "$scan" "output/large_cpp_$mode" --experiments CPP --min 0.3 --max 7 \
      --phases 16 128 256 --events 2500 --repeats 1 --workers 3 --timeout 2400 --vectors --integral $flag
    python3 "$scan" "output/large_gluex_$mode" --experiments GlueX --min 0.75 --max 14 \
      --phases 16 128 256 --events 10000 --repeats 1 --workers 3 --timeout 2400 --vectors --integral $flag
done
python3 generators/RBHG/phase_study/check_phase_vectors.py output/large_{cpp,gluex}_{base,peak} \
  --out output/phase_vectors.csv --plot output/phase_vectors.png
```

The vector check uses NumPy and the optional plot uses Matplotlib. The program checks the log for every sampling stage, checks vector counts, finite values, angles, four-momentum conservation and particle energies against their mass shells, then cross-checks the upper-angle count against the generator. Each event contributes once to the histogram according to the larger lepton angle. The ten equal-width bins span the full range. The last bin starts at 12.675° for GlueX and 6.33° for CPP. The lower, higher and photon gaps are maximum absolute differences between empirical cumulative distributions and the matched factor-16 reference. The joint gap uses a 10 × 10 cumulative grid of the ordered angles. One shared seed (12345) makes the comparisons correlated. These gaps are descriptive, with no independent-sample significance implied.

### Why doubling the exponent has diminishing returns

For lower and upper bounds a and b, define L = ln(b/a). The density for one angle under exponent N > 0 is

$$
q_N(θ) = \frac{(θ/a)^{1/N}}{θ N (\exp(L/N)-1)}.
$$

As N increases, this approaches 1/(θ L). The proposal stays positive over the interval. The Jacobian in the generator corrects for the proposal. With a valid rejection bound this leaves the accepted distribution unchanged. In practice a missed maximum can change the acceptance rule during a job, and finite samples can leave rare bins empty.

For M > N the largest ratio of proposal densities occurs at a. The pair proposal is the product of the two single-angle densities. With unchanged physics and tight, exact rejection bounds, the ratio of acceptance efficiencies is therefore bounded by

$$
\frac{\epsilon_M}{\epsilon_N} \le
\left[\frac{N (\exp(L/N)-1)}{M (\exp(L/M)-1)}\right]^2.
$$

This follows by evaluating the new target-to-proposal ratio at the old maximum. The new maximum must be at least that large. Doubling 128 to 256 can improve ideal acceptance by at most 1.15% for GlueX or 1.24% for CPP. The limit applies to the ideal expected acceptance, not the finite-sample estimate or runtime. Exponentiation cost and the estimated maximum can both affect measured results.

### Larger run results

[Per-job timings, integrals and bin counts](RBHG_phase_vectors.csv) cover 3,817,801,271 production proposals and 75,000 accepted pairs. All 12 jobs completed. No production proposal exceeded the estimated maximum. All vector checks passed. No bin of the larger-angle histogram was empty. The largest cumulative discrepancy relative to 16 was 1.56 percentage points for the higher angle and 0.92 percentage points on the joint grid.

| Setting | 16 → 128 acceptance gain | 16 → 128 generation rate gain | 16 → 128 whole-job rate gain | Last-bin counts at 16 / 128 / 256 |
|---|---:|---:|---:|---:|
| GlueX 1/E | 15.7% | 10.6% | 4.4% | 80 / 78 / 73 |
| GlueX coherent | 16.0% | 10.5% | 5.7% | 87 / 76 / 75 |
| CPP 1/E | 18.5% | 14.5% | 7.1% | 31 / 27 / 25 |
| CPP coherent | 19.6% | 15.5% | 8.6% | 23 / 25 / 26 |

The larger-angle tail above the midpoint had slightly fewer pairs at 128 than at 16 in all four comparisons. The difference ranged from 0.13 to 0.44 percentage points. The final bin moved in both directions. Replication with independent seeds is needed to distinguish a small systematic shift from correlated fluctuations.

At 128, coherent intensity increased generation time from 64.1 to 105.0 seconds for GlueX and from 116.5 to 160.4 seconds for CPP. The spectra required more proposals and each proposal took longer. The whole-job timing change from 128 to 256 was within 2% in every case. Factor 128 is the practical candidate for further validation.

![Generation efficiency, throughput and upper-angle coverage](RBHG_phase_vectors.png)

## Independent seed study with logarithmic sampling

Use `PHASE_FACTOR log` for the direct logarithmic transformation or `--phases 16 128 256 log` in the scan. The default remains 16. The v114 Fortran source reserves −1 internally for log mode. With angles in radians it draws x uniformly on [ln a, ln b], evaluates θ = exp(x) and uses θ sin θ for each lepton's absolute Jacobian with respect to cos θ. The maximum search, coherent-energy integral and event loop all use the same transformation. Both angular bounds must be positive.

### Radiation caveat

The template computes a radiation thickness proportional to ln(t/m² + 2) − 1. It becomes nonpositive at t ≤ (e − 2)m², about 1.88 × 10⁻⁷ GeV² for electrons. The current inverse sampler assumes positive thickness and can retry indefinitely outside its domain. This affects low-angle CPP settings. The existing no-loss return in the template is commented out.

For Berlin study builds only, the scan implements that return in its generated copy. It keeps the pair, with zero loss for both leptons, and logs each affected call. Both calls see the same momentum transfer, so the affected pair count is half the number of calls. This is a modeling assumption that needs physics review before production. The farm and standard Mac radiation routine have no such guard. The first unguarded CPP batch was stopped and excluded before the guarded runs.

The 13-column format omits radiation photons. Validation therefore checks the outgoing particles' mass shells and requires nonnegative missing energy within numerical tolerance. The missing momentum magnitude must be no larger than that energy plus two lepton masses, allowing for collinear momentum rescaling. The check independently reconstructs pre-radiation t from the recoil, verifies the fallback count and checks zero loss below threshold. The Heitler control requires four-momentum closure directly.

### Reproduction

Use a new output directory per scan. The benchmark starts 12 concurrent single-process jobs per batch and uses the full search and integral. These runs used all four sampler choices on the same coherent intensity within an experiment. Each sampler has three different seeds, with no seed shared across settings. The first seed of each batch is shown below. Remaining seeds increment by 7919 in sorted job order.

```sh
phase_batch() {
    python3 -B generators/RBHG/phase_study/phase_scan.py "output/study_$1" \
      --experiments "$2" --min "$3" --max "$4" --events "$5" --seed "$6" \
      --independent --phases 16 128 256 log --workers 12 --timeout 2400 \
      --repeats 3 --vectors --integral --coherent "${@:7}"
}
phase_batch cpp_berlin CPP 0.3 7 1200 300001 --berlin
phase_batch gluex_berlin GlueX 0.75 14 5000 500001 --berlin
phase_batch cpp_heitler CPP 0.3 7 1200 700001
phase_batch gluex_heitler GlueX 0.75 14 5000 900001
python3 generators/RBHG/phase_study/compare_phase_seeds.py \
  output/study_{gluex,cpp}_{heitler,berlin} \
  --out output/phase_independent.csv --plot output/phase_independent.png
```

The comparison uses NumPy, SciPy and optionally Matplotlib. Berlin uses the example configuration's constant polarization fraction 1.0, planes of 0° for GlueX and 135° for CPP, and radiation from both leptons. The unpolarized Heitler control has radiation disabled. Comparisons across these two models include all three changes. Each sampler is evaluated against 16 within its own model and experiment.

The upper fraction counts pairs with either lepton above the angular midpoint. Differences use approximate independent binomial 95% intervals in percentage points. The cumulative grid compares both ordered angles jointly. Two-sample Kolmogorov–Smirnov tests compare the smaller angle, larger angle, photon energy, cos(2φ) of the final-state transverse current relative to the polarization plane, and missing energy for radiative jobs. Raw p-values are diagnostic, especially for missing energy with many ties. The phase comparisons share the factor-16 reference. Finite samples cannot certify identical distributions.

### Recoil diagnostic

The default vector checker stops if an outgoing energy differs from its mass-shell value by more than 10⁻⁶ GeV. The independent comparison records recoil exceptions in the CSV as seed, row and absolute error in keV, keeps the events in the angular counts and still fails on lepton exceptions.

For GlueX Berlin at 16, seed 531677, row 1600, the recoil energy is 8.02435 keV below the mass-shell prediction. The incoming momentum minus the measured recoil determines the lepton pair momentum before radiation. Solving for the two magnitudes along the saved lepton directions gives pre-radiation energies 7.773352818 and 0.003450905 GeV. Substitution in the template's kinematic equation gives Ap − Bp E₂ = −3.8097 × 10⁻⁶ GeV² while Cp p₂ = +3.8097 × 10⁻⁶ GeV². The selected quadratic root satisfies the squared equation but fails the original sign constraint. The larger angle was 7.02058°, below 7.375°. Excluding this row changes the midpoint fraction by less than 0.001 percentage point. The study leaves the existing root selection unchanged.

### Independent results

[Detailed measurements](RBHG_phase_independent.csv) cover 48 completed jobs with 48 distinct seeds, 12,752,061,943 production proposals and 148,800 accepted pairs. Each job completed 111.1 million trials for the search and another 111.1 million for the integral. Every comparison used three jobs per sampler, with 5,000 events per GlueX job and 1,200 per CPP job. No observed proposal exceeded the estimated maximum. Thirty-six jobs reported floating-point underflow (both CPP groups and GlueX Berlin) across all samplers. All saved vector components were finite. The source of the underflows was not isolated.

| Beam and model | 16 pairs/s | 128 pairs/s | 256 pairs/s | Log pairs/s | Log whole-job gain vs. 16 | Log whole-job gain vs. 128 |
|---|---:|---:|---:|---:|---:|---:|
| GlueX Heitler | 86.34 | 96.68 | 96.26 | 99.74 | 10.2% | 5.8% |
| GlueX Berlin with radiation | 31.68 | 34.96 | 35.25 | 36.24 | 11.2% | 5.0% |
| CPP Heitler | 10.66 | 11.89 | 11.89 | 12.50 | 9.9% | 5.1% |
| CPP Berlin with radiation | 4.61 | 5.18 | 5.26 | 5.34 | 11.1% | 3.6% |

The rates in the first four numeric columns cover generation and writing only. Whole-job gains include both initial stages. Log had the highest observed rate in each comparison. Only three timing replicates were available and small differences may depend on load and compiler. CPP Berlin used the zero-loss fallback for 722 of 14,400 pairs (5.01%). GlueX Berlin used it for none.

![Sampler rates and upper-angle differences](RBHG_phase_independent.png)

Every pooled histogram of the larger angle populated all ten bins. The log-to-16 midpoint differences ranged from −0.32 to +0.53 percentage points and all four approximate 95% intervals included zero. The smallest raw p-value was 0.0317 for the GlueX Berlin larger angle, log versus 16. None of the 54 comparisons passed a Bonferroni threshold of 0.05/54. This result supports further use of direct log in validation. It does not rule out small shape changes. The radiation and recoil issues above warrant review before a production change.
