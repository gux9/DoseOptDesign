# Reproducing the paper

This folder holds the R scripts that produce every table and figure of

> Gu, X., Xu, C., Xu, L., & Yuan, Y. A Utility Score Framework for Dose
> Optimization Studies with Binary Efficacy-Safety Endpoints: Sample Size
> Determination and Bias Characterization.

It is not part of the installed package, and the scripts do not need it: they
use base R only.

| Folder | Contents |
|---|---|
| `scripts/` | one script per table or figure, the shared code they load, and `run_all.R` |
| `scripts/logs/` | the console output of a full run at 10⁶ replications, with every check |
| `figures/` | Figures 1–4 as written by the scripts |
| `tables/` | Supplementary Tables S5 and S6 as LaTeX, and the values plotted in Figure 4 |

To run everything, open `scripts/run_all.R` in RStudio and click *Source*, or
from this folder:

```sh
Rscript scripts/run_all.R                       # 10^6 replications, about 1.5 hours on 4 cores
DOSEOPT_NSIM=20000 Rscript scripts/run_all.R    # quick check of the pipeline
```

`scripts/README.md` maps each script to its table or figure and explains the
settings, what reproduces exactly and the conventions in the code.
