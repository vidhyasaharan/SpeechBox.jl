# Code review — SpeechBox.jl v0.5.0 (2026-12-22)

**Scope.** Everything tracked in the repository at commit `85ff12e` (master): `src/` (16 files), `test/`,
`docs/`, `dev docs/`, `README.md`, `Project.toml` files and the GitHub workflows. The parts of
TimeFrequencyAnalysis.jl (TFA, v0.4.2) that SpeechBox calls were read to check the call sites, but TFA itself
is not reviewed here.

**What this lists.** Errors, inconsistencies and improvements to existing code and docs. New functionality is
deliberately excluded (finishing RAPT, for instance, is not proposed; only the defects in the RAPT code that
exists are).

**Baseline.** On Julia 1.13.5 with TFA 0.4.2 the test suite passes (5096/5096) and `docs/make.jl` builds
with no warnings. Every item in section 1 slips past both.

**How items were checked.** Items marked *(reproduced)* were run against the package and the observed result
is quoted. Items marked *(by inspection)* follow from reading the code and were not executed.

**Summary.**

| Section | Items | Nature |
|---|---|---|
| 1. Errors | 16 | Wrong results, crashes on valid input, silent garbage |
| 2. Inconsistencies | 17 | Docs vs code, code vs code, stale material |
| 3. Recommendations | 15 | Robustness, performance, maintainability, tests, infrastructure |

The three that most affect results are **1.1** (categorical sampling is biased, which affects k-means++ and
GMM sampling), **1.2** (the EM covariance update is not the maximum-likelihood update) and **1.3** (LPC on
short or silent frames returns unstable filters or `NaN`).

---

## 1. Errors

### Numerical / algorithmic

**1.1 Categorical sampling draws from the wrong distribution** *(reproduced)* —
[GMM.jl:244](../src/GMM.jl#L244), [kmeans.jl:40](../src/kmeans.jl#L40)

Both `sample(::Categorical)` and `kmeanspp` pick an index with `findclosest(rand(), cdist)`. TFA's
`findclosest` returns the element *nearest* to the value, but inverse-CDF sampling needs the *first element
≥* the value. Outcome `i` is therefore chosen with probability `(p[i] + p[i+1])/2` (the first gets
`p[1] + p[2]/2`, the last gets `p[end]/2`).

| True probabilities | Observed over 200,000 draws |
|---|---|
| `[0.7, 0.1, 0.1, 0.1]` | `[0.749, 0.101, 0.100, 0.051]` |
| `[0.25, 0.0, 0.5, 0.25]` | `[0.500, 0.000, 0.374, 0.126]` |

Consequences: `sample(::GMM)` draws components with the wrong weights (the last component is always
under-sampled by half), and k-means++ does not use D² weighting. Fix: `searchsortedfirst(cdist, rand())`
(clamped to `length(cdist)`), which is also O(log n) instead of O(n). The existing `Categorical` test only
checks the stored `cdist`, never the draws.

**1.2 EM M-step computes covariances about the old means** *(reproduced)* —
[GMM.jl:353](../src/GMM.jl#L353)

`update_ML` accumulates `Σ[m]` from `x - G.μ[m]`, where `G.μ[m]` is the mean from the *previous* iteration,
not the mean just computed in the same loop. The result equals the textbook update plus
`(μ_new − μ_old)(μ_new − μ_old)'`, so covariances are inflated whenever the means move. On one iteration from
a random initialisation the covariance of two of four components differed from the ML update by 113% and 242%
(relative Frobenius error); the result matched "covariance about the old mean" exactly.

The fixed point is the same, so training still converges towards the right answer and the log-likelihood was
monotone in the run tried, but each step is not the ML update the name and docstring promise, monotonicity is
no longer guaranteed, and convergence is slower. Fix: accumulate the second moment and subtract `μ_new μ_new'`
afterwards, or compute the means in a first pass.

**1.3 `lpc` can return unstable filters and `NaN`s** *(reproduced)* —
[lpc.jl:12-20](../src/lpc.jl#L12-L20), [levinson_durbin.jl:3-18](../src/levinson_durbin.jl#L3-L18)

- *Unstable filter.* `lpc(x, p)` feeds Levinson-Durbin the autocorrelation from TFA's `acorr`, which is the
  *unbiased* estimate (each lag divided by `N − lag`). That sequence is not guaranteed positive definite. A
  40-sample two-tone frame at order 12 gave a reflection coefficient of magnitude 7.9 and a negative
  prediction error energy (−0.30), i.e. an unstable all-pole model. The biased estimate (divide every lag by
  `N`) or a tapered window guarantees `|k| < 1`. Long, noise-like frames are unaffected, which is why the
  tests pass.
- *Silent frames.* `lpc(zeros(100), 4)` returns `[1.0, NaN, NaN, NaN, NaN]` (0/0 at
  [levinson_durbin.jl:9](../src/levinson_durbin.jl#L9)). `lpc_response` on a framed all-zero signal returned
  31,680 `NaN`s. Real recordings with digital silence hit this.
- *Order 0.* `lpc(x, 0)` throws `BoundsError` instead of returning `[1.0]`.

**1.4 RAPT lag taper is off by a factor of `fs`** *(reproduced)* —
[pitch_RAPT.jl:154](../src/pitch_RAPT.jl#L154), [pitch_RAPT.jl:165](../src/pitch_RAPT.jl#L165)

The local cost is `1 − C(1 − β·L)` with `L` the candidate *lag in samples* and `β = LAG_WT/(fs/F0min)`. The
code computes `β/cands[j]`, but `cands[j]` is a frequency in Hz, so the lag is `fs/cands[j]` and the term
should be `β*fs/cands[j]`. For a 16 kHz signal the term evaluated to 4.3e-6 where 0.069 was intended, so
`LAG_WT` currently has no effect.

**1.5 Mel filterbank weights are squared before being applied to the power spectrum** *(reproduced; intent
to confirm)* — [mfcc.jl:32](../src/mfcc.jl#L32)

`melbankm` returns triangular filters that sum to exactly 1 across filters at every bin. `melfcc` then squares
them (`fbank.^2`) and multiplies by the power spectrum. The squared filters sum to between 0.5 and 1.0 across
bins, so energy midway between filter centres is under-weighted by up to half, and the filters are no longer
triangular. The conventional MFCC applies the triangular weights directly to the power spectrum. The comment
("squaring triangular mel-filters to multiple with power spectrum") suggests this was deliberate, so confirm
the intent before changing it; if it stays, the docstring should say so because it makes the coefficients
differ from other toolkits.

### Crashes on valid input

**1.6 `vad(energy_fraction(), …)` throws for small fractions** *(reproduced)* —
[vad.jl:41-42](../src/vad.jl#L41-L42)

`num_unvoiced_frames` rounds to 0 for `unvoiced_fraction = 0.0` (and for any fraction below `0.5/num_frames`),
and `sorted_energy[0]` throws `BoundsError`. Zero is a legitimate request ("mark nothing unvoiced").

**1.7 `melbankm` fails when two filter centres land on the same bin** *(reproduced)* —
[mfcc.jl:67-73](../src/mfcc.jl#L67-L73)

`range(0, stop=1, length=1)` is an `ArgumentError`. `melbankm(16000, 129; nfilt=40)` and
`melfcc(randn(8000), 8000; nfilt=40)` both throw. 40 filters at 8 kHz with 20 ms frames is an ordinary
configuration. Either build the slopes so that coincident centres are handled, or reject the configuration
with a clear message.

**1.8 `melfcc` with `ncoef > nfilt` throws an opaque `BoundsError`** *(reproduced)* —
[mfcc.jl:41](../src/mfcc.jl#L41)

The docstring states the constraint but nothing enforces it. (The docstring also says "less than"; `ncoef ==
nfilt` works.)

**1.9 RAPT candidate search crashes on silent segments and on `Float32` signals** *(reproduced)* —
[pitch_RAPT.jl:116-124](../src/pitch_RAPT.jl#L116-L124), [pitch_RAPT.jl:137](../src/pitch_RAPT.jl#L137)

- With `A_FACT = 0.0` the NACF of an all-zero window is 0/0 = `NaN`, `findpeaks_sorted` finds no peaks, and
  `mags[1]` throws `BoundsError`. `RAPT_pitch_candidates` on one second of zeros fails this way.
  `RAPT_cands_local_costs` has the same exposure at `maximum(carray[i].Φ)`
  ([line 162](../src/pitch_RAPT.jl#L162)) for a frame with no candidates.
- For a `signal{Float32}`, TFA's `nacf` returns `Float64` (the `nconst` keyword promotes it), so the
  constructor at [line 28](../src/pitch_RAPT.jl#L28) builds a `RAPT_candidates{Float64}`, which cannot be
  stored in the `Vector{RAPT_candidates{Float32}}` allocated at [line 134](../src/pitch_RAPT.jl#L134):
  `MethodError: Cannot convert`. The `Float32` test set does not cover RAPT.

**1.10 `kmeans` with more centres than points throws `BoundsError`** *(reproduced)* —
[kmeans.jl:33-45](../src/kmeans.jl#L33-L45)

`kmeanspp` runs out of points and `pdist2cdist` indexes an empty vector. An `ArgumentError` naming the
problem would be the expected behaviour. Related, by inspection: if every remaining point coincides with a
chosen centre, all distances are 0, `K = 1/0` at
[statistics_utilities.jl:201](../src/statistics_utilities.jl#L201) and the CDF becomes `NaN`.

**1.11 `findpeaks` edge cases** *(reproduced)* — [internal_utilities.jl:18-41](../src/internal_utilities.jl#L18-L41)

- A length-1 input throws `BoundsError` (`x[2]`).
- Flat-topped peaks are missed entirely: `findpeaks([0.0, 1.0, 1.0, 0.0])` returns no peaks, because the
  test is strict on both sides. Clipped or quantised signals produce such plateaus.
- The signature is `x::Vector`, so views and ranges are a `MethodError`; callers copy columns to work around
  it ([pitch_spectral_comb.jl:19](../src/pitch_spectral_comb.jl#L19)).

**1.12 `preemphasis` on an empty vector throws `BoundsError`** *(reproduced)* —
[utilities.jl:13](../src/utilities.jl#L13)

### Silent wrong output

**1.13 `closest_centre!` reads out of bounds instead of erroring** *(reproduced)* —
[kmeans.jl:64-70](../src/kmeans.jl#L64-L70)

The loop is `@inbounds` over `eachindex(ccntr)`. With `length(ccntr) = 20` and 8 data points it returned 20
"assignments", the last 12 computed from memory past the end of `data`. The docstring warns that sizes are not
checked, but an exported function that can read arbitrary memory deserves one `length`/`size` check up front;
the cost is nil next to the loop. The same applies to `mindist2cntrs`
([kmeans.jl:15-23](../src/kmeans.jl#L15-L23)).

**1.14 `kmrand` initialisation samples with replacement** *(reproduced)* —
[kmeans.jl:118](../src/kmeans.jl#L118), [GMM.jl:79](../src/GMM.jl#L79)

`rand(1:n, k)` can pick the same point twice: 57.7% of initialisations had a duplicate centre for `k = 4`,
`n = 8`. Duplicate centres give an empty cluster that `kmeans_update!` then leaves untouched for ever
([kmeans.jl:127](../src/kmeans.jl#L127)), so the caller silently gets fewer distinct clusters than asked for.
`GMMinit(init_rand(), …)` has the same draw and starts two components identical. Sampling without
replacement fixes both.

**1.15 `generate_circle_cluster` leaves the last column uninitialised for some sizes** *(reproduced)* —
[statistics_utilities.jl:30-31](../src/statistics_utilities.jl#L30-L31)

`0:Δθ:2π-Δθ` is a floating-point range whose length is one short of `npts` for 298 of the sizes 1–2000 (the
first is 21). The loop then fills `npts − 1` columns and the last keeps whatever was in memory. The sizes the
tests use (4 and 8) are unaffected. Use `range(0; step=Δθ, length=npts)` or `2π*(i-1)/npts`.

**1.16 Running-statistics defects** — [statistics_utilities.jl](../src/statistics_utilities.jl)

- *(reproduced)* `running_meancov!` ends with `C += C'; C /= 2`
  ([lines 104-105](../src/statistics_utilities.jl#L104-L105)). Both statements rebind the local name, so the
  caller's matrix is never symmetrised; the function returns a new matrix that `running_meancov` discards. The
  returned covariance is correct to rounding (it matched `cov`) but `issymmetric` is `false` (asymmetry
  ~2e-17), and it is this matrix that `GMMinit(init_kmeans(), …)` uses for every component. Write
  `C .= (C .+ C') ./ 2` or wrap in `Symmetric`.
- *(reproduced)* `running_meanvar` and `running_meancov` return `NaN` for a single column (`1/(n−1)` with
  `n = 1`, times 0).
- *(by inspection)* `k = 1/j` is `Float64`, so for `Float32` data every update is computed in `Float64` and
  converted back on store. The result type is right but the arithmetic is not in the input precision.

---

## 2. Inconsistencies

### Docstrings and docs that do not match the code

**2.1 `melfcc` docstring names keywords that do not exist** — [mfcc.jl:2-16](../src/mfcc.jl#L2-L16)

It documents `ncoeff` and `wind_dur`; the code takes `ncoef` and `win_dur`. Calling with the documented
`ncoeff=13` is a `MethodError` *(reproduced)*. `wind_dur` appears in the signature lines and `win_dur` in the
argument list of the same docstring.

**2.2 `kmeans!` and `kmeans` docstrings** — [kmeans.jl:134-143](../src/kmeans.jl#L134-L143),
[kmeans.jl:157-168](../src/kmeans.jl#L157-L168)

- `kmeans!(centres, data, number_of_centres; …)` — there is no `number_of_centres` argument.
- Both say the shift is "measured in terms of square of L2 distance". `max_centre_shift` returns the square
  *root* ([kmeans.jl:100](../src/kmeans.jl#L100)); a centre moved by 3 reports 3.0, not 9.0 *(reproduced)*.
  The comment above the function ("Maximum L2 distance") is right.

**2.3 `lpc_response` docstring** — [lpc.jl:48-54](../src/lpc.jl#L48-L54)

The default is shown as `linfreq_array(0, fs/2, length(x))`; that positional form does not exist
*(reproduced: `MethodError`)* and the code uses `linfreq_array(fmax = fs/2, nfrqs = …)`. For the `frames`
method the default is described with `length(x)` and `fs`, neither of which is an argument; it is
`frame_length` and `frames.signal.fs`. The `comp()` methods are exercised by the tests but undocumented.

**2.4 `trainML` docstring omits the number of mixtures** — [GMM.jl:367-378](../src/GMM.jl#L367-L378)

Documented as `trainML([initalise_method], data, num_iterations)`; the methods are
`trainML(init, data, nmix, niter)` and `trainML(data, nmix, niter)`.

**2.5 `vad` docstrings call the frame energy an "L2 norm"** — [vad.jl:18](../src/vad.jl#L18),
[vad.jl:35](../src/vad.jl#L35)

`frame_energy` is the sum of squares (the squared L2 norm). The second docstring also refers to
`unvoiced_fractions`; the keyword is `unvoiced_fraction`.

**2.6 `pitch` comment and docstring** — [pitch.jl:7-15](../src/pitch.jl#L7-L15)

`max_f₀ = 600.0  #Assume highest f₀ is 200Hz` — the comment and the value disagree. The docstring says "the
`vad` function is used" without mentioning that the threshold is hard-coded to 0.02 rather than `vad`'s
default of 0.05.

**2.7 Two different repository URLs** — [docs/src/index.md:21](../docs/src/index.md#L21)

The docs home page tells users to add `https://github.com/unsw-edu-au/SpeechBox.jl.git`. The README, the
`deploydocs` target in [docs/make.jl:24](../docs/make.jl#L24), the badges and the git remote all use
`vidhyasaharan/SpeechBox.jl`. The migration plan carries the same stale URL (see 2.16).

**2.8 Module docstring and docs home describe features that are not public** —
[SpeechBox.jl:4-6](../src/SpeechBox.jl#L4-L6), [docs/src/index.md:12-13](../docs/src/index.md#L12-L13)

- The module docstring advertises "Gaussian mixture modelling utilities", but nothing from `GMM.jl` is
  exported or included in a docs page (`GMM`, `trainML`, `logprob`, `sample`, `Gaussian`, `Categorical` all
  have docstrings that no page renders).
- The home page says plot recipes are provided for "pitch overlays", but `pitch_timefreq`, the only way to get
  one, is neither exported nor documented.
- [docs/src/pitch.md:4](../docs/src/pitch.md#L4) says "RAPT - Not implemented yet" while
  [pitch_RAPT.jl](../src/pitch_RAPT.jl) holds 185 lines of candidate generation, local costs and a plot
  recipe. "Partially implemented, internal" would be accurate.
- `kmeanspp` has a full docstring ([kmeans.jl:26-32](../src/kmeans.jl#L26-L32)) but is not exported and not
  in `kmeans.md`.

**2.9 Exported names with no docstring** *(reproduced via `Docs.hasdoc`)*

`energy_threshold`, `energy_fraction`, `kmpp`, `kmrand`, `spectral_comb`. These are the algorithm selectors
users must type; a one-line docstring each, listed on the relevant page, would close the gap. (`checkdocs =
:exports` does not flag them because it only checks docstrings that exist.)

### Code that disagrees with itself

**2.10 Per-frame features have different lengths for the same `framed_signal`** *(reproduced)*

For one second at 16 kHz with default framing:

| Function | Frames returned | Field used |
|---|---|---|
| `vad` | 100 | `num_frames` (includes zero-padded tail frames) |
| `melfcc` | 100 | `num_frames` |
| `pitch(spectral_comb(), …)` | 99 | `num_signal_frames` |
| `lpc_response` | 99 | `num_signal_frames` |

Features from the same frames cannot be stacked without trimming, and `pitch` internally pairs a 99-column
comb response with a 100-element VAD vector ([pitch.jl:13-21](../src/pitch.jl#L13-L21); harmless because the
shorter one drives the loop). Pick one convention, or document which each function uses.

**2.11 Two source files are never included** — [SpeechBox.jl:43-56](../src/SpeechBox.jl#L43-L56)

[pitch_spectral_comb.jl](../src/pitch_spectral_comb.jl) (`prob_voiced` and helpers) and
[distortion_measures.jl](../src/distortion_measures.jl) (Itakura / Itakura-Saito distances) are not in the
`include` list, so none of their functions exist in the module and none are tested. The migration plan lists
"distortion measures" among what SpeechBox keeps. Either include and test them or move them out of `src/`.
Knock-on dead code: `lpc_magz` and `lpc_freqz` ([lpc.jl:31-43](../src/lpc.jl#L31-L43)) are only used by the
un-included file, and `lpc_magz` duplicates `lpc_response(comp(), …)`.

**2.12 Other unused code**

- RAPT constants never referenced: `FREQ_WT`, `VTRAN_C`, `VTR_A_C`, `VTR_S_C`, `DOUBL_C`
  ([pitch_RAPT.jl:8-13](../src/pitch_RAPT.jl#L8-L13)); `RAPT_nacf`
  ([pitch_RAPT.jl:178-185](../src/pitch_RAPT.jl#L178-L185)) is never called.
- `generate_4_clusters`, `rand_allpole`, `rand_vocalfilter_resonance` are not called from `src/` or `test/`.
- `m` from `running_meancov` is discarded at [GMM.jl:69](../src/GMM.jl#L69).
- Commented-out former implementations: [vad.jl:53-83](../src/vad.jl#L53-L83),
  [lpc.jl:22-27](../src/lpc.jl#L22-L27), [mfcc.jl:18](../src/mfcc.jl#L18), [mfcc.jl:38](../src/mfcc.jl#L38),
  several in `pitch_RAPT.jl` and `spectral_comb.jl`. Git history already keeps these.

**2.13 Invalid input is handled three different ways**

- Returns `nothing`: `GMM(w, μ, Σ)` on inconsistent parameters ([GMM.jl:37-39](../src/GMM.jl#L37-L39)),
  `pitch_timefreq` on a length mismatch ([pitch_objects.jl:21-39](../src/pitch_objects.jl#L21-L39)).
- Documented as unchecked: the k-means functions.
- Throws whatever the first failing line throws: everything else.

Returning `nothing` is the worst of the three because the failure surfaces later and elsewhere. `trainML`
is exposed to it *(by inspection)*: if `update_ML` produces weights that do not sum to ≈1 (for example after a
component's responsibility underflows to zero and `k = 1/Nm` becomes `Inf`,
[GMM.jl:346](../src/GMM.jl#L346)), `GMM` returns `nothing` and the next iteration dies with a `MethodError`
on `nothing`. Throwing `ArgumentError`/`DimensionMismatch` at the point of detection is the usual Julia
convention.

**2.14 Element-type handling is uneven**

The package is advertised (and tested) as generic over `AbstractFloat`, but:

- `melbankm` always returns `Float64`, and `frq2mel(1000f0)` returns `Float64` because of the literal
  `1127.01048` *(reproduced)*. `melfcc` converts afterwards, so only direct callers notice.
- `RAPT_cands_local_costs`, `cand_tuples`, `comb_resp_peak_diff` hard-code `Float64`.
- `pitch_estimation_filter(q::T, γ::T)` requires both arguments to have the same type, so
  `generate_logfrq_pitch_comb(γ = 2)` is a `MethodError` *(reproduced)* although the keyword is typed `Real`.
- `kmeans!` requires centres and data to share an element type; mixing is a `MethodError` *(reproduced)*.
  That may be intended, but it is not stated.
- `lpc` rejects integer input while `melfcc`'s array method accepts any `Array{<:AbstractFloat}` including
  matrices ([mfcc.jl:51](../src/mfcc.jl#L51)).
- `rand_allpole(fs, num_res::Real)` passes `num_res` to `zeros`, so anything but an `Int` fails
  *(reproduced)*.

**2.15 Smaller code-level inconsistencies**

- `vad` returns `Vector{Int}` of 0/1 where a `BitVector`/`Vector{Bool}` is what the values mean;
  `pitch` then compares `v[i]==1`.
- `allpole` builds `ZeroPoleGain([0], poles, 1)` ([lpc.jl:99](../src/lpc.jl#L99)): a filter named "all-pole"
  with one zero at the origin and 2N poles. The magnitude response is unaffected, but the zero list should be
  empty (or hold 2N zeros at the origin if a causal, delay-free filter is wanted).
- `preemphasis` sets `y[1] = 0.05*x[1]` ([utilities.jl:13](../src/utilities.jl#L13)), i.e. it assumes
  `x[0] = x[1]`. `H(z) = 1 − 0.95z⁻¹` with zero initial state gives `y[1] = x[1]`. Either is defensible; the
  docstring should say which. Its docstring also writes ``z^-1`` where
  [utilities.md](../docs/src/utilities.md) correctly writes ``z^{-1}``.
- Naming styles are mixed within the stats layer: `normaliseWeights!`, `isconsistentParams`, `GMMinit`,
  `trainML` (camelCase) next to `kmeans_init`, `closest_centre`, `running_mean` (snake_case).
- Plot recipes are split: `pitch_timefreq` in [plot_recipes.jl](../src/plot_recipes.jl), `RAPT_timefreq` in
  [pitch_RAPT.jl:71-106](../src/pitch_RAPT.jl#L71-L106). The RAPT recipe also uses the local *cost* as
  marker size, so better candidates are drawn smaller.
- `GMM(means)` and both `GMMinit` methods fill `Σ` with the *same* matrix object for every component
  (`G.Σ[1] === G.Σ[2]` *(reproduced)*); a later in-place edit of one covariance changes all of them.
- `Gaussian`'s docstring allows positive *semi*-definite `Σ`, but the constructor calls `cholesky`, which
  throws on a singular matrix *(reproduced)*.
- The header comments at [statistics_utilities.jl:1](../src/statistics_utilities.jl#L1) and
  [:15](../src/statistics_utilities.jl#L15) list the centres as "[-1,1], [1,-1], [-1,1] and [1,1]"; `[-1,1]`
  appears twice and `[-1,-1]` is missing.
- [levinson_durbin.jl:2](../src/levinson_durbin.jl#L2): the comment stops mid-sentence ("to estimate LPC
  from").

### Stale material

**2.16 `dev docs/TFA-migration-plan.md` no longer describes the repository**

- Says "SpeechBox itself stays at `unsw-edu-au/SpeechBox.jl`" and gives that URL in the install steps; the
  repo has since moved (commit `d1be9cf`, "Moved to public repo").
- The status log ends on 2026-08-11 at "compat TFA 0.2". Since then: compat bumped to 0.3 then 0.4, and the
  project moved to Pkg workspaces (`85ff12e`). None of this is logged.
- "TFA currently supports 1.10" and the "verified on Julia 1.12.6" mechanics predate the workspace layout;
  SpeechBox now requires Julia 1.12.
- Local co-development example uses `~/.julia/dev/SpeechBox.jl`; the checkout is `~/.julia/dev/SpeechBox`.
- Stage 3 has no status. If the migration is finished, mark the plan closed so it reads as history.

**2.17 Typos in user-facing text**

| Where | Text |
|---|---|
| [lpc.jl:57](../src/lpc.jl#L57) | plot title "LPC/AR Model Magnitude Respose" (shown on every LPC spectrum plot) |
| [lpc.jl:30](../src/lpc.jl#L30), [:47](../src/lpc.jl#L47) | "dicrete-time" |
| [docs/src/lpc.md:6](../docs/src/lpc.md#L6) | "magnitude respone" |
| [docs/src/pitch.md:3](../docs/src/pitch.md#L3) | "identy voiced frames" |
| [docs/src/vad.md:3](../docs/src/vad.md#L3) | "generates an array 1s and 0s", "can make use different" |
| [kmeans.jl:29](../src/kmeans.jl#L29) | "Indentfies", "alogrithm" |
| [kmeans.jl:12](../src/kmeans.jl#L12), [:61](../src/kmeans.jl#L61), [:82](../src/kmeans.jl#L82) | "does not check the whether" |
| [kmeans.jl:111](../src/kmeans.jl#L111) | "can random or k-means++" |
| [GMM.jl:102](../src/GMM.jl#L102) | "log-likelyhood" |
| [GMM.jl:369](../src/GMM.jl#L369), [:376](../src/GMM.jl#L376) | "initalise_method", "poitsn" |
| [pitch_spectral_comb.jl:1](../src/pitch_spectral_comb.jl#L1) | "bifference" |

---

## 3. Recommendations

### Robustness

**3.1 Give `kmeans!` an iteration cap.** [kmeans.jl:149](../src/kmeans.jl#L149) loops until the largest
shift is ≤ `update_threshold`, which defaults to exactly 0.0. That normally terminates, but there is no
safeguard and no way for a caller to bound the run time. `kmeans!` also returns `nothing`; returning the
centres (and ideally the iteration count) is the convention for `!` functions.

**3.2 Let callers control randomness.** `kmeanspp`, `kmeans_init`, `GMMinit`, `sample`, `rand_allpole` all
use the global RNG. An optional `rng::AbstractRNG` argument would make results reproducible without seeding
global state, and would remove the need for the suite-wide `Random.seed!` in
[test/setup.jl:13](../test/setup.jl#L13).

**3.3 Guard EM against degenerate components.** *(by inspection)* `update_ML` has no floor on `Nm` or on the
covariance. A component that loses all its points yields `Inf`/`NaN` parameters, and a component that
collapses onto few points yields a singular `Σ`, which makes `inv`/`logdet` in the constructor throw or
return `-Inf`. A minimum-occupancy check and a variance floor are standard.

**3.4 Validate arguments at public entry points.** Beyond the cases in section 1: negative or > 1
`threshold`/`unvoiced_fraction`, `nfilt < 2`, `ncntrs < 1`, mismatched row counts between centres and data.
One-line checks with messages that name the argument are cheap and replace the `BoundsError`s users get now.

**3.5 Pin the TFA source.** [Project.toml:15](../Project.toml#L15) tracks `rev = "main"`. Any breaking push
to TFA's main (a 0.5 release) makes every existing SpeechBox commit, including tagged ones, fail to resolve
against `compat = "0.4"`. Pointing `rev` at a TFA tag, bumped together with the compat entry, makes old
commits reproducible. This goes away once both packages are registered.

### Performance

None of these change results.

**3.6 `melfcc` allocates several arrays per frame.** [mfcc.jl:36-42](../src/mfcc.jl#L36-L42):
`extract_frame` copies, `win.*…` allocates, `rfp*buf`, `abs2.(…)`, `fbank*…`, `log.(…)`, `dcp*…` and
`fbuf[1:ncoef]` each allocate. `view_frame`, `mul!` with preallocated outputs and in-place broadcasts would
remove them all. The buffers `buf`/`fbuf` set up before the loop suggest this was the intent; `fbuf` is in
fact rebound on the first iteration, so its preallocation only serves to plan the DCT.

**3.7 `kmeans_update!` builds two boolean masks per centre per iteration.**
[kmeans.jl:126-130](../src/kmeans.jl#L126-L130): `sum(ccntr.==i)` and `data[:,ccntr.==i]` make it O(n·k)
allocations and copies per iteration. A single pass that accumulates sums and counts per centre is O(n) with
no allocation.

**3.8 `kmeanspp` recomputes every distance each round.** [kmeans.jl:37-43](../src/kmeans.jl#L37-L43) copies
`data[:,cin]` and `data[:,din]` and recomputes the distance from every point to every chosen centre, O(n·k²)
overall. Keeping a running minimum-distance vector and updating it against only the newest centre is O(n·k).

**3.9 Smaller items.**

- `findpeaks` recomputes `Δ(ind)` in full each time it removes one peak
  ([internal_utilities.jl:36-38](../src/internal_utilities.jl#L36-L38), and again inside
  `remove_nearest_peak!`): quadratic in the number of peaks.
- `pitch` slices `comb_resp[1:mindx,i]` (a copy) per frame ([pitch.jl:17](../src/pitch.jl#L17)); `@view`
  avoids it.
- `trainML` makes a second full pass over the data each iteration just to record the log-likelihood
  ([GMM.jl:385](../src/GMM.jl#L385)); the E-step already computes `logsumexp` per point.
- `update_ML`'s `temp` is `ndim × nmix` but only one column is live at a time
  ([GMM.jl:337](../src/GMM.jl#L337)).
- `logprob(G, x::Matrix)` allocates a length-`nmix` vector per data point
  ([GMM.jl:109](../src/GMM.jl#L109)).
- The GMM constructor uses generic `inv` and `logdet`; one Cholesky factorisation per component gives both,
  faster and with a clear error for non-positive-definite input.

### Maintainability

**3.10 Move test fixtures out of `src/`.** `generate_4_clusters`, `generate_4_circle_clusters`,
`generate_circle_cluster` ([statistics_utilities.jl:1-38](../src/statistics_utilities.jl#L1-L38)) and
`generate_4mix_GMM` ([GMM.jl:287-297](../src/GMM.jl#L287-L297)) exist only for the tests. They belong in
`test/`.

**3.11 Avoid shadowing and generic module-level names.** `ndims` is used as a local variable in
[kmeans.jl:145](../src/kmeans.jl#L145) and [GMM.jl:78](../src/GMM.jl#L78), shadowing `Base.ndims`. The RAPT
constants `frame_step`, `F0min`, `F0max`, `N_CANDS` ([pitch_RAPT.jl:2-16](../src/pitch_RAPT.jl#L2-L16)) are
module-level names generic enough to collide with future code; a `RAPT_` prefix (as the types already have)
or a parameter struct would scope them. Inside the package, `Distance`, `SqL2`, `L2`, `pairwise`, `Gaussian`,
`Categorical` and `sample` mirror names from Distances.jl, Distributions.jl and StatsBase; that is harmless
while unexported, but is worth settling before any of them is exported. The exported `kmeans` already clashes
with Clustering.jl for anyone loading both.

**3.12 Simplify the consistency checks.** [GMM.jl:160-196](../src/GMM.jl#L160-L196): `if cond return true
else return false end` is `return cond`; `wμ & wΣ & μΣ` checks a relation the first two already imply; the
`flag &= true`/`flag &= false` ternaries reduce to `all(...)`. `isconsistentDimensions` also indexes `μ[1]`
before checking that `μ` is non-empty.

### Tests

**3.13 Coverage gaps.** The suite is green but does not exercise:

- any drawn sample distribution (which is how 1.1 survives);
- the EM update against a reference M-step (1.2);
- `vad(energy_fraction(), …)` at all;
- `preemphasis` values (only its element type);
- `pitch(spectral_comb(), …)` values (only its length and type; the comb response itself is well tested);
- `levinson_durbin` directly, or `lpc` on short, tonal or silent frames (1.3);
- `RAPT_cands_local_costs`, `cand_tuples`, `RAPT_timefreq`, and RAPT on `Float32` or silent input (1.4, 1.9);
- either plot recipe (TFA tests its recipes through `RecipesBase.apply_recipe` without loading Plots; the
  same approach works here);
- `kmeans!` directly, `kmrand` uniqueness, and `k > n`.

**3.14 Test hygiene.**

- [test/SA1.wav](../test/SA1.wav) (94 kB) and [test/piano2.wav](../test/piano2.wav) (1.2 MB) are tracked but
  not read by any test; only `King.wav` is used.
- `srcdir` in [test/setup.jl:16](../test/setup.jl#L16) and `fx` in
  [test/mfcc_tests.jl:15](../test/mfcc_tests.jl#L15) are unused.
- [test/lpc_tests.jl:50-51](../test/lpc_tests.jl#L50-L51) asserts exact equality of peak frequencies from an
  entropy-seeded noise signal. The setup comment says the LPC tests "only assert loose statistical
  tolerances"; this one does not, and is a candidate for an occasional CI failure.
- [test/mfcc_tests.jl:5](../test/mfcc_tests.jl#L5) and several k-means/GMM tests compare floating-point
  results with `==`. They pass today; `≈` states the intent and survives refactoring.
- The `kmrand` assertion at [test/kmeans_tests.jl:59-60](../test/kmeans_tests.jl#L59-L60) passes even when
  duplicate centres are drawn.
- Many tests reach TFA functions through `SpeechBox.` (`SpeechBox.impulse_train`, `SpeechBox.white_noise`,
  `SpeechBox.ar_process`, `SpeechBox.spectrum`). These are exported and can be called unqualified; the
  qualified form suggests they are SpeechBox internals.

### Infrastructure

**3.15 Repository and CI.**

- [TagBot.yml](../.github/workflows/TagBot.yml) only acts on registry events, so it does nothing while the
  package is unregistered, and existing tags (`v0.5.0`) cannot have come from it. Keep it for later or remove
  it, but it is currently inert.
- No coverage is collected (the codecov badge in [README.md:3](../README.md#L3) is commented out and CI has no
  coverage step). Coverage would have shown the two un-included source files and the untested paths in 3.13.
- [README.md:6](../README.md#L6) links to `/stable` docs. Documenter only publishes `stable` for tagged
  builds; confirm the link resolves, since tags are manual.
- The local `Manifest.toml` was resolved on Julia 1.13.5 while CI's floor is 1.12. It is correctly ignored;
  just note that the minimum-version job is the only thing testing 1.12.
- [.gitignore](../.gitignore) has no `.DS_Store` entry (none is tracked at present).
- [docs/src/kmeans.md:3](../docs/src/kmeans.md#L3) tells users that inputs are unchecked and "it is expected
  that users will take care to avoid mistakes". Given 1.13, either add the cheap checks and drop the warning
  or keep the warning and say plainly that mismatched sizes can read invalid memory.
