# Inference on Winners

This project contains materials for understanding and implementing inference methods for data-selected winners, based on **Andrews, Kitagawa & McCloskey (2024)** published in the *Quarterly Journal of Economics*.

## Overview

When selecting the "best" option from multiple alternatives based on noisy estimates, the selected winner's estimate is biased upward (the **winner's curse**). This project provides:

1. **Mathematical documentation** of hybrid confidence intervals
2. **R implementation** for computing valid confidence intervals
3. **Educational slides** connecting theory to code

## Key Concepts

### The Winner's Curse
- Selecting $\hat{\theta} = \arg\max_\theta X(\theta)$ creates selection bias
- The winner's estimate $X(\hat{\theta})$ is systematically too optimistic
- Standard confidence intervals have incorrect coverage

### Two Inference Approaches

| Approach | Method | Trade-off |
|----------|--------|-----------|
| **Projection CI** | Build joint confidence set, project | Valid unconditionally, but wide |
| **Conditional (ET)** | Condition on selection event | Exact conditional coverage, narrow, but can fail unconditionally |

### The Hybrid Solution
Combines both approaches by intersecting:
- The selection truncation region $[\mathcal{L}, \mathcal{U}]$
- The projection confidence interval $[\mu - c_\beta\sigma, \mu + c_\beta\sigma]$

**Hybrid truncation region:**
$$\mathcal{Y}^H = \left[\max\{\mathcal{L}, \mu - c_\beta\sigma\}, \min\{\mathcal{U}, \mu + c_\beta\sigma\}\right]$$

## Files

### Documentation
- `hybrid_ci_slides.pdf` - Beamer presentation explaining hybrid CI with R code
- `hybrid_ci_slides.tex` - LaTeX source for slides

### R Code
- `inference R code/INFER.R` - Complete R implementation by J. Rowley
  - Key sections:
    - `LTILDE/UTILDE` computation (truncation bounds)
    - `HYBD_MED_ESTIMATE` (hybrid median estimation via bisection)
    - `PTRN2` function (truncated normal CDF)

## Key R Variables to Math Mapping

| R Variable | Mathematical Notation | Description |
|------------|----------------------|-------------|
| `YHAT` | $Y(\hat{\theta})$ | Winner's outcome estimate |
| `LTILDE` | $\mathcal{L}$ | Lower truncation bound |
| `UTILDE` | $\mathcal{U}$ | Upper truncation bound |
| `CV_BETA` | $c_\beta$ | Critical value for projection CI |
| `L.BOUND` | $a^H(\mu)$ | Hybrid lower bound |
| `U.BOUND` | $b^H(\mu)$ | Hybrid upper bound |
| `MED_HYBD_ESTIMATE` | $\hat{\mu}^H_{0.5}$ | Hybrid median estimate |

## Algorithm Summary

1. **Compute truncation bounds** $\mathcal{L}$, $\mathcal{U}$ from selection event
2. **Choose $\beta$** (tuning parameter, typically 0.005 to 0.05)
3. **For each candidate $\mu$**, compute hybrid bounds $a^H(\mu)$, $b^H(\mu)$
4. **Use bisection** to find $\mu$ where truncated normal CDF equals target quantile
5. **Construct CI** from lower and upper quantiles

## References

- Andrews, I., Kitagawa, T., & McCloskey, A. (2024). *Inference on Winners*. Quarterly Journal of Economics.

## Usage

To compile the slides:
```bash
cd /Users/anzony.quisperojas/Documents/GitHub/python/inference_on_winners
pdflatex hybrid_ci_slides.tex
pdflatex hybrid_ci_slides.tex  # Run twice for cross-references
```

To run the R code:
```r
source("inference R code/INFER.R")
```
