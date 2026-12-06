# Scripts that reproduce the paper

The R code that produces and checks every table and figure of *A Utility Score
Framework for Dose Optimization Studies with Binary Efficacy-Safety Endpoints:
Sample Size Determination and Bias Characterization* (Gu, Xu, Xu and Yuan) and
its Supplement. Table, figure, section and equation numbers in the scripts and
below refer to the revised manuscript.

Each script sets its design parameters in one block, recomputes its table or
figure from them, compares every cell with the value printed in the paper, and
then re-derives the numbers the text states about it. The paper's simulated
values were produced by these scripts at the default 10⁶ replications, so a
default run reproduces them to the printed precision.

## Running

**Everything at once, in RStudio:** open `scripts/run_all.R` and click
*Source*. Each script runs in its own R process and writes its console output
to `scripts/logs/<script>.log`; a summary of minutes and `[ok]`/`[XX]` check
lines is printed at the end. The settings at the top of `run_all.R` choose the
replication count (`NSIM`), the number of worker processes (`CORES`) and the
scripts to run. From a terminal, `Rscript scripts/run_all.R` or
`sh scripts/run_all.sh` does the same.

**One script:**

```sh
Rscript scripts/table05_sample_size_pcs.R      # from the folder above scripts/, or
cd scripts && Rscript table05_sample_size_pcs.R # from scripts/
```

Every simulation uses 10⁶ replications by default. The time-to-event scenarios
and the PCS simulation check run in parallel on all physical cores but one
(forked processes on macOS and Linux, a socket cluster on Windows). Every
scenario has its own seed, so the results do not depend on the number of cores.
With 10⁶ replications a full run takes about 30 minutes on a 24-core laptop and
about 1.5 hours on 4 cores. Supplementary Tables S3 and S4 come from the same 36
time-to-event scenarios: `table08_type1_tte.R` saves them in `scripts/cache/`
and `table10_tte_summary.R` reuses them when every input matches.

Base R only: no contributed packages, no compiled code, no internet access.
Developed with R 4.3.3. The `survival` package is used in one place, an
optional cross-check of the closed-form Cox fit in `table08_type1_tte.R`; the
script skips that check when `survival` is not installed.

Environment variables: `DOSEOPT_NSIM` sets the replication count of every
simulation, `DOSEOPT_CORES` the number of worker processes, and
`DOSEOPT_NOCACHE=1` makes `table10_tte_summary.R` simulate again instead of
reusing the saved scenarios. `DOSEOPT_PSOCK=1` uses the Windows socket cluster
on any system, and `DOSEOPT_CSV=<dir>` also writes the recomputed table as a
CSV file.

```sh
DOSEOPT_NSIM=50000 Rscript scripts/table06_selection_bias.R   # quick pass
DOSEOPT_NSIM=20000 sh scripts/run_all.sh                      # whole pipeline in minutes
```

At a replication count other than 10⁶, simulated values are compared in units
of the standard error of the difference between two independent runs, and
statements that hold only at 10⁶ precision are shown as `[--]` instead of being
checked.

## Scripts

The script names do not follow the paper's table numbers; the second column
gives what each one produces. Figures are written to `figures/` and LaTeX table
fragments to `tables/`, both in the folder above `scripts/`; the other scripts
print their tables to the console (and to `scripts/logs/`).

| Script | Produces | Method | Runtime |
|---|---|---|---|
| `fig1_workflow.R` | Figure 1 | diagram | < 1 s |
| `fig_bias_nonnull.R` | Figure 2, Equation (32), the numbers of Section 4.2 | analytic + 10⁶ Monte Carlo per point | 10 s |
| `fig_pcs_map.R` | Figure 3, the numbers of Section 5.3 | exact enumeration | 20 s |
| `fig_type1_fraction.R` | Figure 4, Equation (43), Section 5.5.4 | 10⁶ binary and time-to-event Monte Carlo, parallel | 15 min on 4 cores |
| `table05_sample_size_pcs.R` | Table 4, Supplementary Table S2, Section 5.2 | exact enumeration, 10⁶ PCS check | 1 min |
| `table04_phi_sensitivity.R` | Table 5 | exact enumeration | 3 s |
| `table06_selection_bias.R` | Table 6, Section 5.4, Supplementary Section S4 | analytic + 10⁶ Monte Carlo | 40 s |
| `table07_type1_binary.R` | Table 7 | analytic + 10⁶ Monte Carlo | 40 s |
| `table09_test_summary.R` | Sections 5.5.1–5.5.2 (summary of Table 7) | 10⁶ Monte Carlo | 40 s |
| `table10_tte_summary.R` | Table 8, Supplementary Table S4 | summary of Tables 7 and S3 | 1 min after `table08` |
| `table08_type1_tte.R` | Supplementary Table S3 | 10⁶ Monte Carlo with Cox fits, parallel | 35 min on 4 cores |
| `tableS6_eta_sample_size.R` | Supplementary Table S5, Equation (11), Appendix A.4.3 | exact enumeration | 3 min |
| `tableS7_margin_scores.R` | Supplementary Table S6, Section S7 | 10⁶ Monte Carlo | 1.5 min |
| `appendixA3_least_favorable.R` | Proposition 1 (Appendix A.3) | analytic + 10⁶ Monte Carlo | 1 min |

Supplementary Tables S5 and S6 are written to
`tables/tableS6_eta_sample_size.tex` and `tables/tableS7_margin_scores.tex`.
The Supplement carries both inline; each script compares its output with that
copy when the Supplement's source is in the folder above `scripts/`, and skips
the comparison otherwise. `fig_type1_fraction.R` also writes the plotted values
to `tables/fig_type1_fraction.csv`, and `DOSEOPT_REPLOT=1` redraws the figure
from that file.

Four files hold code that several scripts need. Each script `source()`s them at
the top, before it sets any design parameter, so the whole chain behind a
number is visible from the script that produces it. None of them has side
effects on load.

| Shared script | Contents | Loaded by |
|---|---|---|
| `dose_opt_core.R` | outcome probabilities and utility moments (Eqs. 14–16); approximate sample size (Eqs. 24–25); exact PCS and minimal *n* (Eqs. 26–28); selection bias (Eqs. 30, 31, 35); Type I error (Eqs. 38, 45) | all analysis scripts |
| `null_case_simulation.R` | the two-arm binary Monte Carlo under the null | Tables 6–8, S4, S6, Figure 4 |
| `tte_simulation.R` | the time-to-event Monte Carlo and a closed-form two-group Cox fit | Tables 8, S3, S4, Figure 4 |
| `plot_style.R` | colours, device settings and output paths | figure scripts, Tables S5–S6 |

## What reproduces

At the default 10⁶ replications every script reproduces the paper to its
printed precision, on Windows and Linux and for any number of cores. That
covers:

- all 576 cells of Table 4 and Supplementary Table S2, and all 84 of Table 5
  (deterministic);
- every cell of Tables 6–8 and of Supplementary Tables S3–S6;
- every simulated number in Sections 5.2–5.5 and in Supplementary Sections S3,
  S4 and S7;
- the decomposition of Proposition 1, against Monte Carlo, to within 2×10⁻⁴
  in six configurations, including unequal arms and λ_u > 0.

`scripts/logs/` holds the console output of one full run at 10⁶ replications,
so the results can be read without running anything. A few checks concern
properties of the designs that the paper does not state; they are marked "not
stated in the paper".

## Conventions

- **Outcome order** is that of Table 1 throughout: (response, no AE),
  (response, AE), (no response, no AE), (no response, AE). The same order is
  used for π, for the utility vector **u** and for the efficacy indicator
  **x** = (1, 1, 0, 0).
- **Ties.** The selection rule (Eq. 12) selects Dose H on a strict excess, so a
  difference exactly equal to λ_u selects Dose L. On the integer lattice the
  cut point is ⌊λ_u · den · *n*⌋. This matters at small *n*.
- **Exact search.** `design_exact()` searches upward from *n* = 2 rather than
  from a window around the normal-approximation answer, because PCS is not
  monotone in *n* on a lattice.
- **Bound on the bias.** Eq. (31) is evaluated at λ_u = 0 whatever λ_u is
  passed: by Proposition 1(c) it then bounds the bias over the whole null
  hypothesis when p₀ ≤ ½. `appendixA3_least_favorable.R` checks this.
- **Counts, not patients.** The binary simulations draw the four outcome counts
  of each arm directly, efficacy first and safety conditional on it
  (Section 5.1.1), which makes 10⁶ replications per scenario fast.

## Relation to the `DoseOptDesign` package

The R package `DoseOptDesign` is the authors' implementation of the methods.
The scripts were written from the paper rather than from the package code and
then checked against the package on the published designs. They differ from it
in two places: the exact search starts from *n* = 2, and the two-sample Cox
analysis is computed in closed form instead of with `survival::coxph`; the two
agree to machine precision.
