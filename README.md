# 🎲 Monte Carlo Methods — Quantile Estimation in R

> Academic project · M1 MIDO, 2024–2025 · Monte Carlo Methods Course · Paris Dauphine-PSL

[![R](https://img.shields.io/badge/R-4.x-276DC3?style=flat&logo=r&logoColor=white)](https://www.r-project.org/)
[![Status](https://img.shields.io/badge/Status-Complete-success)](.)

---

## 📌 Overview

This project implements and compares **Monte Carlo simulation methods** for quantile estimation of a **negative weighted mixture distribution** — a non-standard density defined as a linear combination of two Gaussians:

$$f(x) \propto f_1(x) - a \cdot f_2(x), \quad f_1 = \mathcal{N}(\mu_1, \sigma_1^2), \quad f_2 = \mathcal{N}(\mu_2, \sigma_2^2)$$

The project is structured in **3 parts**, progressively building from basic simulation to advanced variance reduction techniques.

---

## 🗂️ Repository Structure

```
monte-carlo-quantile-estimation/
│
├── Part1/
│   ├── Projet_Levy_Zouari.Rmd          # R Markdown source — Part 1
│   └── Levy_Zouari-Monte_Carlo_Part1.pdf  # Rendered report — Part 1
│
├── Part2/
│   ├── Levy_Zouari-MonteCarlo_Project_Part2.Rmd   # R Markdown source — Part 2
│   └── Levy_Zouari_Monte_Carlo_Part2.pdf           # Rendered report — Part 2
│
├── Part3/
│   ├── Levy_Zouari-MonteCarlo_Project_Part3.Rmd   # R Markdown source — Part 3
│   └── Levy_Zouari-Projet3_Monte_Carlo.pdf         # Rendered report — Part 3
│
└── README.md
```

---

## 📐 Methods — Part by Part

### Part 1 — Distribution Definition & Simulation

**Goal:** Understand the negative weighted mixture and implement two simulation algorithms.

- **Theoretical analysis**: conditions on σ₁, σ₂ for f to be a valid density; derivation of the bound a* and normalisation constant
- **Inverse CDF method**: closed-form CDF as a combination of Gaussian CDFs; bisection algorithm for quantile inversion; `inv_cdf(n)` generating n samples
- **Accept-Reject algorithm**: proposal distribution g = f₁; theoretical acceptance rate r = 1 − a; `accept_reject(n)` with empirical validation

**Parameters:** μ₁ = 0, μ₂ = 1, σ₁² = 3, σ₂² = 1, a = 0.2, a* ≈ 0.322

---

### Part 2 — Stratified Sampling & Empirical CDF

**Goal:** Improve simulation efficiency and estimate the CDF/quantile function.

- **Stratified accept-reject**: partition ℝ into (D₀, D₁, ..., Dₖ) with a refined dominating function g; theoretical acceptance rate τₖ ≥ δ for any δ ∈ [0,1]; `stratified(n)` and `stratified(n, delta)`
- **Empirical CDF**: Monte Carlo estimator Fₙ(x) = (1/n)Σ 1{Xᵢ ≤ x}; strong consistency via Glivenko-Cantelli theorem; 95% confidence intervals via CLT
- **Empirical quantile function**: Qₙ(u) = X₍⌈nu⌉₎; CLT for quantile estimators via Lindeberg-Lévy; precision analysis for extreme quantiles u ∈ {0.5, 0.9, 0.99, 0.999, 0.9999}

---

### Part 3 — Quantile Estimation & Variance Reduction

**Goal:** Estimate tail probabilities δ = P(X ≥ q) and compare three Monte Carlo estimators.

- **Naïve reject estimator**: conditional simulation on {X ∈ A} via accept-reject; 95% CI at precision ε
- **Importance Sampling**: Cauchy proposal g(x; μ₀, γ) with μ₀ = (μ₁+μ₂)/2, γ = max(σ₁, σ₂); estimator δ̂ = (1/n)Σ [f(Xᵢ)/g(Xᵢ)] · 1{Xᵢ ≥ q}
- **Control Variate**: score function sμ₁(x|θ) = ∂log f(x|θ)/∂μ₁ as control variable; E[sμ₁(X|θ)] = 0 ensures unbiasedness

**Comparison summary:**

| Method | Variance | Complexity | Best use case |
|--------|----------|------------|---------------|
| Naïve Reject | High | O(n) | Simple, general purpose |
| Control Variate | Lower | O(n) | When control is correlated with target |
| Importance Sampling | Lowest (tail events) | O(n) | Rare events, tail probabilities |

---

## 🔑 Key Results

- The accept-reject acceptance rate approaches 0 as a → a*, confirming the theoretical bound
- The inverse CDF and accept-reject methods produce identical empirical distributions (validated graphically)
- Stratified sampling achieves any target acceptance rate δ ∈ [0,1] with an appropriate partition
- For extreme quantiles (u → 0 or u → 1), the CLT variance u(1−u)/f(Q(u))² → 0, meaning tail quantiles are easier to estimate than central ones
- Importance sampling with a Cauchy proposal significantly outperforms naïve methods for tail probability estimation

---

## 🛠️ Tools & Packages

| Tool | Purpose |
|------|---------|
| R 4.x | Statistical computing |
| `stats` | `dnorm`, `pnorm`, `qnorm` for Gaussian computations |
| `ggplot2` | Visualisations (density plots, CDF, quantile checks) |
| R Markdown | Reproducible reports |

---

## 🚀 How to Run

Each part is self-contained. Open in RStudio and knit to HTML:

```r
# Part 1
rmarkdown::render("Part1/Projet_Levy_Zouari.Rmd")

# Part 2
rmarkdown::render("Part2/Levy_Zouari-MonteCarlo_Project_Part2.Rmd")

# Part 3
rmarkdown::render("Part3/Levy_Zouari-MonteCarlo_Project_Part3.Rmd")
```

> All scripts use `set.seed()` for reproducibility.

---

## 📝 Note

This is an observational academic project. The theoretical derivations are original work. All numerical results are reproducible from the provided R Markdown files.
