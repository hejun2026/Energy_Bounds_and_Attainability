# MATLAB Code for *Energy Bounds and Attainability for Gudeco Approximation*

This folder accompanies the manuscript

> J. He, S.-L. Wu, *Energy Bounds and Attainability for Gudeco Approximation of
> Partially Symmetric Tensors*, submitted to SIAM J. Matrix Anal. Appl.

It reproduces every numerical statement of Section 5 — Tables 3.1, 5.1, 5.2,
5.3 and Figures 5.1–5.3 — together with the flat-family thresholds of
Theorem 4.9.

**Status of this version.** All six scripts were re-run on 2026-11-27 with
MATLAB R2018b, and every deterministic entry of every table and every figure
reproduces the printed digits (see §7 for the item-by-item log). The only
column that does not reproduce exactly is the wall-clock `time (s)` column of
Table 5.1, which is hardware- and load-dependent by nature. Two small
corrections to the manuscript text came out of the re-run and are listed at the
end of §7.

Every script is **standalone and self-contained**: all helper routines are
local functions at the end of the same file, so there is no path setup, no
shared toolbox directory, and no dependency between scripts. Run a script from
this folder and it writes its own `results_*.txt` (or `.eps`) here.

---

## 1. Requirements

- **MATLAB R2018b** was used for the results in the paper and for the
  verification log of §7. The scripts use local functions at the end of the
  file, so R2016b or newer suffices.
- **No toolboxes.** Only base MATLAB: `qr`, `svd`, `eig`, `perms`, `ndgrid`,
  `kron`, `null`, `orth`, `polyfit`, `nchoosek`, `histc`, `print`.
- A working graphics backend for `draw_figs.m` (any MATLAB on a desktop
  session; `-nodisplay` on Linux needs `-softwareopengl` or a virtual display).
- **Memory.** The largest objects are dense tensors of `n^(2d)` entries. The
  heaviest configuration used is `(n,d) = (4,5)` in `sguaps_brackets.m`, i.e.
  `4^10 ≈ 1.05e6` entries (`8 MB` per tensor, a few copies alive at once), plus
  the auxiliary matrix `K` of size `n^(2d−1) × n²` (`262144 × 16`, `33 MB`).
  `(5,4)` (`5^8 ≈ 3.9e5`) and `(5,3)`, are smaller. Nothing here needs more than a
  few hundred MB.

## 2. Files at a glance

| File | Role | Output | Paper |
|---|---|---|---|
| `sguaps_brackets.m` | SGUA-PS on random PS tensors with the certified bracket `λ₀² ≤ f* ≤ ‖T‖_F²` | `results_sguaps_brackets.txt` | §5.1, Table 5.1 |
| `moment_check.m` | Exact Wick-pairing assembly of the moment operator; spectrum vs. closed form; Monte Carlo check of `E[f]`; average vs. uniform bound | `results_moment_check.txt` | §5.2, Table 5.2, Table 3.1 |
| `randps_rho.m` | Sampling distribution of `ρ² = ‖T‖_σ²/‖T‖_F²` on random PS tensors vs. `c_{n,d}` | `results_randps_rho.txt` | §5.2, paragraph after Fig. 5.2 |
| `rigidity_probe.m` | Rigidity probes of flat gudeco tensors `G = G_S/n`: hiding-space dimensions, gains, log–log slopes, flat-family thresholds | `results_rigidity_probe.txt` | §5.3, Table 5.3, Fig. 5.3 |
| `nonrank1_probe.m` | Same protocol for the non-rank-one patterns `S₁, S₂, S₃ = 𝟏𝟏ᵀ − 2I` at `(3,2)` | `results_nonrank1_probe.txt` | §5.3, last two rows of Table 5.3 |
| `draw_figs.m` | Generates the three vector figures of the paper | `fig1_spectrum.eps`, `fig2_bounds.eps`, `fig3_loglog.eps` | Figs. 5.1–5.3 |

Suggested order: `sguaps_brackets` → `moment_check` → `randps_rho` →
`rigidity_probe` → `nonrank1_probe` → `draw_figs`.
The order is not enforced; each script is independent, and the scripts do not
share state or files.

The `results_*.txt` files shipped with this folder are the reference outputs of
the run logged in §7. They are overwritten every time the corresponding script
is executed.

## 3. Conventions used throughout

**Tensor layout.** A partially symmetric (PS) tensor of order `2d` is stored as
an `n × … × n` array with `2d` modes, modes `1..d` being the first block and
modes `d+1..2d` the second. Flattening to an `n^d × n^d` matrix follows MATLAB
column-major order, so **mode 1 varies fastest**; the linear index of a tuple
is `Σ_s (i_s − 1) n^(s−1)`. In this layout

```
T(i₁..i_d, j₁..j_d) = u_{i₁}···u_{i_d} v_{j₁}···v_{j_d}
```

is exactly `reshape(kron(vv, vu), [n,...,n])` with `vu = kron(u,...,u)` and
`vv = kron(v,...,v)`, which is what the local routine `psrankone` returns.
Note the order of the Kronecker factors: `vv` is the slow (block) index.

**Random PS test tensors** (`randps`): Gaussian matrix `M ∈ R^{n^d × n^d}`,
averaged over the `d!` simultaneous permutations of the first and of the second
block of modes. This is the random model of Experiment 1 and of the sampling
study behind Corollary 3.10.

**Gudeco / flat tensors** (`buildflat`): given an orthogonal pair `(U,V)` and a
sign pattern `S ∈ R^{n×n}`,

```
G_S = Σ_{i,j} S_ij · (u_i^∘d ∘ v_j^∘d),      G = G_S / n,
```

so that `‖G‖_σ = 1/n` exactly by the norm identity of Proposition 2.5. All
"gain" columns use the normalization `c = 1/n` and report

```
gain(t) = n·‖G + t·E‖_σ − 1,
```

i.e. the relative increase of the spectral norm over the flat value. Strictly
positive gain means the direction `E` breaks flatness.

**Sign patterns** (`signten(n,pk)` in `rigidity_probe.m`):

| `pk` | name | `S` | where |
|---|---|---|---|
| 1 | all-positive | `𝟏𝟏ᵀ` | Table 5.3, Fig. 5.3 |
| 2 | checkerboard | `S_ij = (−1)^{i+j}` | Table 5.3, Fig. 5.3 |
| 3 | mixed | `[1 1; 1 −1]`, `n = 2` only | Table 5.3, Fig. 5.3 |
| 4 | stripe | `[1 −1; 1 −1]`, `n = 2` only | Table 5.3 |

`nonrank1_probe.m` carries its own list (all-positive reference, `S₁`, `S₂`,
`S₃ = 𝟏𝟏ᵀ − 2I`).

**Spectral norms** are computed by AHOPM (alternating higher-order power
method) applied to all `2d` modes, taking the largest `|λ|` over restarts.
Each return value is an *achieved* rank-one pairing, hence a certified **lower**
bound of `‖T‖_σ`. Subroutines:

- `hopmps` (`sguaps_brackets.m`) — multistart, returns `(λ, z, w)`;
- `hopmrand` (`randps_rho.m`) — multistart, returns `λ` only;
- `hopmgen` (all other scripts) — multistart **plus the grid points**
  `(±u_i, ±v_j)` of the underlying orthogonal pair as extra initial values.
  This matters: on a flat tensor `G` a purely random start can converge to a
  local maximum below `1/n`, which would make a flat case look non-flat. The
  grid starts certify the flat value and make the probes trustworthy.

All routines return the *signed* pairing value; callers take `abs`.

**Hiding space** `H(U,V)`: the local routine `spanmat` builds the column space
of the grid terms `u_i^∘d ∘ v_j^∘d` together with the two families of
first-order tangent terms; `psbasemat` builds an orthonormal basis of the PS
subspace. The hiding space is then the null space of `(P'*B)'`, computed with
`null`. Its measured dimension reproduces the lower bound of Lemma 4.4
**exactly** at the tested sizes: `1, 9, 36, 4, 55` for
`(n,d) = (2,2), (3,2), (4,2), (2,3), (3,3)`.

## 4. What each script does

### 4.1 `sguaps_brackets.m` — Experiment 1

Runs SGUA-PS (Tang–Yang 2026, Algorithm 5.1, real case) with shift `s = 1`,
tolerance `1e-9`, at most 200 iterations, on random PS tensors for the seven
configurations `(4,2), (4,3), (4,4), (4,5), (5,2), (5,3), (5,4)`, 20 trials
each (seed `20261106`).

Per trial:

1. a 50-start AHOPM (300 iterations, `tol = 1e-10`) produces a unit pair
   `(z₀,w₀)` and the certified value `λ₀ = ⟨T, z₀^∘d ∘ w₀^∘d⟩ ≤ ‖T‖_σ`;
2. SGUA-PS is run once from the **augmented** initialization `[z₀ | random
   completion]`, whose initial energy is already `λ₀²`, and once from three
   fully random orthogonal pairs, keeping the better energy `f`;
3. the code reports `sqrt(1 − f/‖T‖_F²)`, the iteration count summed over both
   runs, the runtime, and the ratios `f/λ₀²`, `f/(n²λ₀²)`, `f/‖T‖_F²`.

The bracket `λ₀² ≤ f* ≤ ‖T‖_F²` is solver-free: no convergence analysis of
SGUA-PS is used. The column `max f/(n²λ₀²)` is the empirical distance to the
spectral barrier `n²‖T‖_σ²`; the printed values `0.17–0.25` mean every run
stayed below a quarter of it. On random PS tensors that barrier is often above
`‖T‖_F²`, so the middle column must not be read as unused energy — this is the
point of the paragraph following Table 5.1. The update step is the polar
(orthogonal Procrustes) factor `U = P Wᵀ` of the `n × n` matrix assembled from
the current coordinates, with the shift added along `sign(λ_ij)·U(:,i)`. The
routine returns the **best energy seen along the iterations** rather than the
last one, so no monotonicity is assumed.

Runtime: the dominant cost is `(4,5)`, where each `kron` block has length
`4^5 = 1024` and the assembled `K` matrix is `4^9 × 16 ≈ 4.2e6` entries. A full
run over all seven configurations and 20 trials took **12 min** wall-clock in
the §7 re-run, of which `(4,5)` and `(5,4)` account for about 75%.

### 4.2 `moment_check.m` — Experiment 2

Three parts, all with `(n,d)` up to `(3,5)`:

**(a) Spectrum.** The moment operator `A = E[u^∘d (u^∘d)ᵀ]` on `R^{n^d}` is
assembled **exactly** from Wick pairings: `momentA` enumerates all `(2d−1)!!`
perfect matchings, forms the indicator tensor of each matching, sums, and
divides by `∏_{i=0}^{d−1}(n+2i)`. The restriction to `Sym^d` is diagonalized
in the orthonormal monomial basis given by `symbasis`, and the sorted
eigenvalues are compared with the closed-form multiset
`{μ_j with multiplicity dim H_{d−2j}}` of Propositions 3.5 and 3.6. Reported:
`dim Sym^d`, `λ_d`, `μ₁`, `μ₂`, the smallest eigenvalue, and the relative
error of the whole multiset. Expect errors at the level `1e-16`; at `(3,5)` the
three layers are `0.0115440115`, `0.0634920635`, `0.1428571429` with
multiplicities `11, 7, 3`.

The rows `d = 4, 5` deliberately include `μ₂`, i.e. layer `j = 2`, the first
layer where the lift-norm constant is nontrivial.

**(b) Moment identity.** For one random PS tensor at `(3,2)`, the exact value
`n² tr(A M Aᵀ Mᵀ)` is compared with the sample mean of `f(U,V)` over 4000
Haar-random orthogonal pairs (seed `20261108`). Expect a relative error of
order `1e-3`, i.e. the Monte Carlo standard error for 4000 samples.

**(c) Average vs. uniform bound.** For eight configurations, prints
`c_{n,d} = (d!)²n²/∏(n+2i)²`, the uniform ratio `n^{-(2d−1)}`, their quotient,
and the implied error bound `sqrt(1 − c_{n,d})`. This is Table 3.1.

Runtime: **38 s** wall-clock including MATLAB startup in the §7 re-run,
dominated by the `(3,5)` Wick assembly — `3^10 ≈ 5.9e4` entries and `945`
matchings.

### 4.3 `randps_rho.m`

Samples `ρ² = ‖T‖_σ²/‖T‖_F²` on random PS tensors for
`(2,2), (3,2), (4,2), (3,3), (4,3)`, 3 tensors each, using a 500-start AHOPM
(800 iterations, `tol = 1e-10`) as a **certified lower** bound of `ρ²`
(seed `20261109`). Prints `c_{n,d}`, and the mean/min/max of `ρ²` together
with `mean/c`. This is the sampling evidence for the paragraph following
Figure 5.2: on random PS tensors `ρ²` exceeds `c_{n,d}` by a factor `1.3–3.9`
at these sizes, so the spectral bound is the sharper estimate there, while
`ρ²` can fall below `1/n²` (e.g. at `(4,3)`, `0.040 < 0.0625`).

Runtime: about **2 min** in the §7 re-run. This is the most restart-hungry
script — 500 starts × 800 iterations × `2d` modes per tensor, 15 tensors in
total — although the tensors themselves are small (`(4,3)` is the largest,
`4^6 = 4096` entries).

### 4.4 `rigidity_probe.m` — Experiment 3

Seed `20261107`. For each configuration and pattern a flat gudeco tensor
`G = G_S/n` is built from a Haar-random pair and a sign pattern of the table in
§3.

- **Part A** (10 configurations, Table 5.3): measured `dim H`; for up to six
  random hiding directions, gains at `t ∈ {0.003, 0.01, 0.03, 0.1, 0.3}`, the
  log–log slope fitted on the positive gains, and the largest gain at
  `t = 0.3`. A direction whose gains all stay below `1e-9` is printed `FLAT`.
- **Part A′** (Table 5.3, row "`(2,2)` stripe"): the same protocol for
  `S = [1 −1; 1 −1]`. At `n = 2` the hiding space is one-dimensional and the
  measured gain does not depend on the draw of `(U,V)` (checked against five
  independent draws), so this row contains no randomness. The random stream is
  saved with `rngstate = rng` and restored with `rng(rngstate)` around the
  block, so Parts B and C reproduce their original values.
- **Part B1**: the structured direction `W = 2 (u₁∘u₂) ∘ (v₁∘v₂)` (symmetrized
  within each block, `‖W‖_F = 1`) at `(2,2)` checkerboard, `t` up to `5`,
  compared with the prediction `max{1,t} − 1` of Theorem 4.9. The flat segment
  ends exactly at `t = 1`, i.e. `|nt| = 2`.
- **Part B2**: the four mixed-parity directions `W_{ab,ce}` with `a+b` and
  `c+e` odd at `(3,2)` checkerboard, compared with `max{1, 3t/2} − 1`.
- **Part C**: flatness threshold of one random hiding direction at `(2,3)` and
  `(3,3)`, on the amplitude grid `{0.3, 0.5, 0.7, 1.0, 1.5}`. Observed: gains
  at round-off up to `t = 0.5`, then `2.2e−2` (resp. `4.2e−2`) at `t = 0.7`,
  `0.31` at `t = 1`, `0.90` (resp. `0.77`) at `t = 1.5` — the transition lies
  between `0.5` and `0.7`, consistent with the flat segments of Theorem 4.5.

Runtime: the slowest script, **10–15 min**. Cost is driven by the restart
count rather than by tensor size: `hopmgen` uses `n² + 100` starts with up to
500 iterations per probe point, and Part A alone has 11 configurations × up to
6 directions × 5 amplitudes ≈ 300 probe points. Measured per-probe times are
`0.3–0.5 s` at `(2,3)` and `(3,3)` but about `10 s` at `(4,2)`, where the
non-flat gain forces the iterations to run to the cap; `(4,2)` accounts for
most of the total.

### 4.5 `nonrank1_probe.m`

Same protocol as Part A of `rigidity_probe.m`, restricted to `(n,d) = (3,2)`
(`dim H = 9`, six directions, same `t` grid, seed `20261107`), for the
non-rank-one patterns `S₁ = [1 1 1; 1 −1 1; 1 1 −1]`,
`S₂ = [1 1 1; 1 1 −1; 1 −1 1]` and `S₃ = 𝟏𝟏ᵀ − 2I`, plus the all-positive
pattern on the same `(U,V)` as a rank-one rigid reference. `S₁` and `S₃` supply
the last two rows of Table 5.3; `S₂` is an extra control and is not tabulated.
The all-positive reference here is drawn from a different `(U,V)` than the
tabulated `(3,2)` all-positive row of `rigidity_probe.m`, so it gives
`4.57e−01` where Table 5.3 prints `4.70e−01`; that is a difference between
draws, not a discrepancy.
This covers the case `d = 2, n ≥ 3` left open in Section 6.

Runtime: about **5 min** (4 patterns × 6 directions × 5 amplitudes = 120 probe
points at `(3,2)`, where the tensors have `3^4 = 81` entries).

### 4.6 `draw_figs.m`

Writes the three EPS files **under the names the manuscript expects**, so the
script can be run directly in the folder that holds the `.tex` file:

- `fig1_spectrum.eps` — sorted spectrum of `A|_{Sym^5}` at `(3,5)`, drawn from
  the closed form with the three layers `μ₀ < μ₁ < μ₂` marked. Deterministic,
  no `eig` call. (Fig. 5.1.)
- `fig2_bounds.eps` — `c_{n,d}` (solid, markers) against `n^{-(2d−1)}`
  (dashed) for `d = 2,3,4,5` and `n = 2..30`, log–log. Deterministic.
  (Fig. 5.2.)
- `fig3_loglog.eps` — log–log gains of the probes at `(2,2)` all-positive,
  `(2,2)` mixed and `(3,2)` checkerboard, with slope-`1` and slope-`1.91`
  reference lines (seed `20261107`). (Fig. 5.3.)

Re-running the script on 2026-11-27 reproduced all three files of the
manuscript **byte for byte**, apart from the `%%CreationDate` and `%%Title`
header lines of the EPS. This is the one place where the shipped files differed
from what the code produces: the copies in the manuscript folder carried the
internal titles `./fig3_spectrum.eps`, `./fig1_bounds.eps` and
`./fig2_loglog.eps`, i.e. they were the old output names renamed by hand. The
script now writes the names the manuscript expects directly, and the three
figures in the parent folder have been regenerated from it, so no renaming step
is left in the workflow. If the journal objects to the in-figure
`title(...)`, deleting those three lines is the only change needed; note that
this changes the figures themselves.

## 5. Map from scripts to claims

| Claim in the paper | Statement | Checked by |
|---|---|---|
| Pointwise bracket `‖T‖_σ² ≤ f* ≤ min{‖T‖_F², n²‖T‖_σ²}` | Lemma 3.1, Thm. 3.2 | `sguaps_brackets.m` (empirically), `moment_check.m` |
| `A` has the closed-form spectrum `{μ_j}` with multiplicities `dim H_{d−2j}` | Prop. 3.6 | `moment_check.m` (a) |
| Moment identity `E[f] = n² tr(AMAᵀMᵀ)` | Prop. 3.5 | `moment_check.m` (b) |
| Average bound beats `n^{-(2d−1)}` by a growing factor | Cor. 3.9, Cor. 3.10, Table 3.1, Fig. 5.2 | `moment_check.m` (c), `draw_figs.m` |
| On random PS tensors the spectral bound is typically the sharper branch | paragraph after Fig. 5.2 | `randps_rho.m` |
| Hiding space has positive dimension for `d ≥ 3`; measured `dim H` equals the lower bound | Lemma 4.4, Thm. 4.5 | `rigidity_probe.m` Parts A, C |
| Every hiding direction is flat for `d ≥ 3` | Thm. 4.5 | `rigidity_probe.m` Part C |
| Closed-form flat family `‖G_S + tW‖_σ = max{1,|t|/2}` and its threshold | Thm. 4.9, Fig. 5.3 | `rigidity_probe.m` Part B1, B2 |
| Rigid patterns at `d = 2` (all-positive, stripe, mixed) | Lemma 4.14, 4.15, Prop. 4.17, Table 5.3 | `rigidity_probe.m` Parts A, A′ |
| `d = 2, n ≥ 3` non-rank-one patterns (open in §6) | Table 5.3, last two rows | `nonrank1_probe.m` |

## 6. Reproducibility

| Seed | Used by |
|---|---|
| `20261106` | `sguaps_brackets.m` |
| `20261107` | `rigidity_probe.m`, `nonrank1_probe.m`, Fig. 5.3 in `draw_figs.m` |
| `20261108` | `moment_check.m` (Monte Carlo part) |
| `20261109` | `randps_rho.m` |

Seeds are set with `rng(<seed>)` at the top of each script, after `clear`.
Random orthogonal matrices are the QR factor of a Gaussian matrix, with the
sign of the diagonal fixed (`Q*diag(sign(diag(R)))`) where a Haar draw is
wanted. Results are reproducible **within a MATLAB version**: given the seeds,
the AHOPM maxima are deterministic, but a different BLAS or `qr` can change the
last digits. Wall-clock times are not reproducible by nature; see §7.

`moment_check.m` (part a) and `draw_figs.m` (Figs. 5.1, 5.2) are *analytic*:
their output does not depend on any random draw at all.

## 7. Verification log (2026-11-27, MATLAB R2018b, Windows)

All six scripts were executed end to end. Comparison with the typeset tables:

| Item | Result |
|---|---|
| Table 5.2, six rows | `λ_d`, `μ₁`, `μ₂`, `dim Sym^d` and the multiset relative errors (`3.6, 3.4, 1.4, 2.6, 2.4, 3.9 ×10⁻¹⁶`) reproduce **digit for digit** |
| Table 5.2, Monte Carlo line | exact `6.06564469`, MC mean `6.05827562`, rel. err. `1.21e−03` — all three printed values reproduce |
| Table 3.1, eight rows | uniform / average / factor / `e(T) ≤` reproduce **digit for digit** |
| Table 5.1, seven rows | `rel. error`, `iters`, `min f/λ₀²`, `max f/(n²λ₀²)`, `max f/‖T‖_F²` reproduce **digit for digit**; the `time (s)` column differs — see below |
| `randps_rho.m` | means `0.6647, 0.2603, 0.1471, 0.1150, 0.0448` → the paper's `0.66, 0.26, 0.15, 0.12, 0.04`; ratios `2.66, 1.63, 1.32, 3.91, 2.87` → the paper's range `1.3–3.9` |
| Table 5.3, Part A (10 rows) | reproduce **digit for digit** |
| Table 5.3, row `(2,2)` stripe | `4.40e−02` at `t = 0.3`, slope `2.00` → the paper's `4.40×10⁻²`, `2.00` (more digits from a scratch run: `4.403e−02`, `1.996`) |
| Table 5.3, last two rows | `S₁`: `2.94e−01`, slope `1.07`; `S₃`: `1.88e−01`, slope `1.99` — reproduce |
| `draw_figs.m` | three EPS files identical to the manuscript's apart from `%%CreationDate`/`%%Title` |

**The stripe row of Table 5.3.** `Part A′` of `rigidity_probe.m` was added
during this revision, because the row `(2,2)` stripe of Table 5.3 is produced
by no other script. It is deterministic at `n = 2` (`dim H = 1`, gain
`4.40e−02`, slope `2.00`), and the random stream is saved with `rngstate = rng`
and restored with `rng(rngstate)` around it. Re-running the extended script
therefore reproduces the previous `results_rigidity_probe.txt` **byte for
byte**, apart from the three added lines. Total runtime of the extended script:
**12 min 5 s** including MATLAB startup.

**The `time (s)` column of Table 5.1.** On an idle machine this re-run gives
`0.05, 0.11, 0.57, 7.50, 0.12, 0.39, 3.83` s against the paper's
`0.07, 0.10, 0.56, 6.61, 0.11, 0.38, 3.62` s, i.e. agreement within about
15% but not to the last digit; the same script run with four MATLAB instances
in parallel gives `0.08, 0.19, 0.85, 8.20, 0.12, 0.48, 4.23` s. The column is
therefore a hardware/load indicator, not a reproducible quantity, and the
README of any earlier version that presented it as reproducible was wrong.
All other columns of Table 5.1 are exactly reproducible.

**Two corrections to the manuscript text, both applied in the submitted
version.**

1. §5.2, paragraph after Fig. 5.2: the range `1.3`–`4.1` now reads `1.3–3.9`.
   The measured `mean/c` ratios are `2.66, 1.63, 1.32, 3.91, 2.87`.
2. Table 5.3 and the Fig. 5.3 caption print `< 2×10⁻¹⁵` instead of `< 10⁻¹⁵`.
   The measured maxima are `4.4e−16` ((2,2) checkerboard), `1.1e−15` ((2,3)
   all-positive), `8.9e−16` ((2,3) checkerboard), `4.4e−16` ((3,3) all-positive)
   and `1.1e−15` ((3,3) checkerboard), so two rows do exceed `10⁻¹⁵`, by one
   unit in the last printed digit. The `10⁻⁹` flatness criterion stated in the
   caption is a different threshold and is unchanged. The sentence about the
   `(3,2)` mixed-parity directions is unaffected (measured gain at `t = 0.3` is
   `4.4e−16`/`6.7e−16`).

## 8. Practical notes and pitfalls

- **Do not lower the restart counts** in `hopmgen`/`hopmrand` when reusing the
  probes. With too few starts the AHOPM may return a local maximum below the
  true spectral norm; on a flat tensor that shows up as a spurious negative
  gain and would look like a counterexample to flatness.
- **`gain` is normalized by `c = 1/n`**, because the probes use `G = G_S/n`.
  The thresholds of Theorem 4.9 are stated for `G_S` as `|nt| = 2`; in this
  normalization they read `|t| = 2/n`.
- The `time` column of `results_sguaps_brackets.txt` is the *sum* of the two
  SGUA-PS runs (augmented and best of three random restarts), so it is not the
  cost of a single call.
- `f` reported by `sguaps` is the best energy seen along the iterations, not
  the final iterate. The shifted scheme is **not** monotone in `f`, so this
  choice is deliberate.
- `sguaps_brackets.m` and `moment_check.m` assemble dense `n^d × n^d`
  matrices; increasing `d` by one multiplies memory by `n²`. `(4,5)` is close
  to the practical limit of this dense implementation, `(5,5)` is not
  advisable.
- The scripts write into the current working directory. `cd` into this folder
  before running them, and run `draw_figs.m` in the folder holding the `.tex`
  file, otherwise the `.eps` files land elsewhere.

## 9. Reference

The manuscript, its bibliography (`references.bib`) and the three figures are
in the parent folder. The algorithm implemented in `sguaps_brackets.m` is
Algorithm 5.1 of

> Y. Tang, Q. Yang, *The generally unitarily decomposable partially symmetric
> tensors and their approximation*, SIAM J. Matrix Anal. Appl. 47 (2026),
> no. 3, 1044–1077.

The uniform ratio `n^{-(2d−1)}` used as the comparison baseline is from

> L. Qi, *The best rank-one approximation ratio of a tensor space*,
> SIAM J. Matrix Anal. Appl. 32 (2011), no. 2, 430–442.

> AI生成
