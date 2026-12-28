# Population III Gravitational-Wave Background: an exploratory toy model

> **Status: exploratory toy model.** This is a short project built to see how a
> simple merger-rate parameterization behaves against pulsar timing array data.
> It is not a measurement of the Population III black-hole population, and its
> parameters should not be quoted as astrophysical results.

![Posterior corner plot](figures/corner_corrected.png)

The project was developed during a research visit to the University of
Birmingham (January to March 2026). It samples a four-parameter merger-rate
model against the NANOGrav 15-year free spectrum, using the `ceffyl` likelihood
and `PTMCMCSampler`.

---

## What the model is

The motivation is that remnants of Population III stars may have seeded black
holes that later grew by mergers and accretion. The growth itself is **not**
modelled here. The model simply assumes a population of merging binaries with
chirp masses between 10^6 and 10^10 solar masses and redshifts up to 6, with rate

```text
R(z, M) = R0 * (1 + z)^alpha * exp[-(z / z0)^beta] * (M / M_star)^(-gamma) * exp(-M / M_max)
```

per unit redshift and per unit ln M, where M is the chirp mass.

| Parameter | Role | Prior |
|---|---|---|
| `log10_R0` | Overall normalization | Uniform(-60, -15) |
| `alpha` | Growth of the rate with redshift | Uniform(0, 6) |
| `beta` | Sharpness of the high-redshift cutoff | Uniform(0, 10) |
| `gamma` | Slope of the **mass** distribution | Uniform(2, 3) |

Fixed values: `z0 = 2`, `M_star = 1e9` and `M_max = 1e11` solar masses.

---

## What the data constrain

**The data constrain one number: the overall amplitude of the background.**

- `alpha`, `beta` and `gamma` have posteriors that match their priors. The data
  say nothing about them individually.
- `log10_R0` looks constrained, but its width mostly reflects the prior on
  `gamma`. The two are almost perfectly degenerate (correlation of about -0.98):
  a steeper mass slope can be compensated by a different normalization.

This is expected. For circular binaries driven only by gravitational waves, any
population gives the same spectral shape, `h_c ~ f^(-2/3)`. The population
parameters change only its amplitude, so the spectrum alone cannot separate them.

---

## Limitations

- **`R0` is not a physical merger rate.** The strain integral is simplified: it
  weights sources by 1/D_L^2 and leaves out the comoving-volume and
  (1 + z) factors. `R0` is a normalization in the model's own units and should
  not be compared with rates from LIGO-Virgo-KAGRA or from the literature.
- The model has no black-hole growth, environment or eccentricity.
- The results depend on the assumed parameterization and priors.
- Only one chain is stored, so no Gelman-Rubin test is given.

---

## Repository structure

```text
popiii-nanograv-bayesian-analysis/
├── docs/
│   └── repository_rebuild.md         history of the repository
├── figures/                          diagnostics of the stored chain
├── results/
│   ├── chain_1.txt                   stored PTMCMC chain
│   └── pars.txt                      parameter names
├── src/
│   ├── populationIII_analysis.py     model and MCMC run
│   ├── posterior_diagnostics.py      trace, corner and autocorrelation plots
│   └── sampler_utils.py              sampler setup, adapted from ceffyl
├── requirements.txt
└── README.md
```

---

## Usage

```bash
git clone https://github.com/AndreCaire/popiii-nanograv-bayesian-analysis.git
cd popiii-nanograv-bayesian-analysis
```

### Reproduce the diagnostics of the stored chain

```bash
python -m pip install numpy matplotlib corner
python src/posterior_diagnostics.py
```

This removes the first 25% of the chain as burn-in, prints the posterior
quantiles and rewrites the plots in `figures/`.

| Parameter | Integrated autocorrelation time | Effective sample size |
|---|---:|---:|
| `log10_R0` | ~7.0 | ~4,300 |
| `alpha` | ~2.6 | ~11,500 |
| `beta` | ~2.3 | ~12,800 |
| `gamma` | ~7.1 | ~4,200 |

### Run the full analysis

The likelihood data are not included. Download the NANOGrav 15-year KDE free
spectra (v1.0.0) and point `CEFFYL_DATA_DIR` to the folder
`30f_fs{cp}_ceffyl`, the one used for the stored chain:

```bash
python -m pip install -r requirements.txt
export CEFFYL_DATA_DIR="/path/to/30f_fs{cp}_ceffyl"
python src/populationIII_analysis.py
```

New chains are written to `chains/`, so the stored chain is not overwritten.

---

## Possible next steps

- Use the full background integral, so that `R0` becomes a physical rate.
- Sample the amplitude directly, since it is what the data constrain.
- Pin exact dependency versions and run several independent chains.

---

## Credits

`src/sampler_utils.py` is a reduced adaptation of sampler utilities distributed
with `ceffyl`, `enterprise_extensions` and `PTMCMCSampler`. Their attribution and
licences apply to that code.

**Author:** André Pinheiro de Andrade Caire

I thank Patricia Schmidt (University of Birmingham) for her supervision and
guidance during this project.
