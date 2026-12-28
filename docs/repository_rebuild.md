# Repository history

The first version of this repository (July 2026) held a research notebook, a
precomputed grid and an early chain of 5,001 samples. It was then rebuilt around
separate scripts. The first version is still available in the git history.

## Changes in the rebuild

- **Scripts instead of a notebook.** The model and the diagnostics became
  separate files in `src/`.
- **New chain.** `results/chain_1.txt` was replaced by a chain of 40,001 samples.
- **Burn-in.** The earlier diagnostics did not remove the initial samples. The
  first 25% are now discarded.
- **Local copy of `Ceffyl.py` removed.** It had no executable differences from
  the installed package, which is now imported directly.

## Later corrections

- **`M_star`.** The script had `M_star = 1e8` solar masses, but the stored chain
  was made with `1e9`. This was checked by recomputing the likelihood of 1,500
  stored samples from the `30f_fs{cp}_ceffyl` data. With `1e9`, the values match
  the stored ones up to a constant (scatter of 0.03 in ln L); with `1e8`, they do
  not (scatter of 14).
- **`gamma`** is the slope of the mass distribution. The README described it as a
  redshift parameter.
- **`populationIII_analysis.py`** was moved back to `src/`. At the top level it
  could not import `sampler_utils`, and its paths pointed outside the repository.
- **Output folder.** New runs are written to `chains/`, so that they do not
  overwrite the published chain.
