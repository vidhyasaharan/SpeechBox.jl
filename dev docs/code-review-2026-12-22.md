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

## Recommended fixes (added in revision 2)

Every item now ends with a **Recommended fix**. The rules followed:

- **Minimal.** Each fix is the smallest change that resolves the item. Nothing is renamed, moved or
  restructured unless the item is about exactly that.
- **Existing style.** Fixes use the conventions already in the file they touch: `if(…)` blocks, `∈` loops,
  `#Comment` comments, the existing variable names and spacing. Where an item could only be resolved by a
  style change, the recommendation is to leave the code alone until you approve it.
- **One new convention.** SpeechBox currently raises no errors of its own. Fixes that have to reject input
  use `error("…")` inside an `if(…)` block, the form TFA's `types.jl` uses. This is the only pattern the
  fixes introduce; say if you want a different form.

Each fix carries one of three labels:

| Label | Meaning |
|---|---|
| **Verified** | Applied to a scratch copy of the repository and tested there. Your checkout was not modified. |
| **Needs your approval** | Changes documented behaviour, the public API, numerical results beyond the defect itself, or coding style. A minimal diff is given, but it should not go in without your decision. |
| **No change recommended** | On closer inspection the smallest sensible action is to leave the code as it is. |

With all *Verified* fixes applied together, the suite passes 5153/5153 (the 5096 existing tests, one added
assertion, and the 56 new tests listed under 3.13) and the docs build with no warnings. The performance fixes
(3.6 to 3.9) produce output that is bit-identical to the current code.

**Corrections to the first revision**, found while testing the fixes:

- 1.11: a further defect was found — `findpeaks` with `min_dist > 2` can throw.
- 1.13: `mindist2cntrs` is *not* affected; only `closest_centre!` is.
- 1.16: `NaN` for a single column matches `Statistics.var`/`cov` and is not a defect.
- 2.14: `melfcc` accepting a matrix mirrors TFA's `framed_signal` and is not an inconsistency.
- 2.16: TFA does still support Julia 1.10; that statement in the migration plan is correct.
- 3.15: the README's `stable` docs link is confirmed dead.

## Summary

| Section | Items | Nature |
|---|---|---|
| 1. Errors | 16 | Wrong results, crashes on valid input, silent garbage |
| 2. Inconsistencies | 17 | Docs vs code, code vs code, stale material |
| 3. Recommendations | 15 | Robustness, performance, maintainability, tests, infrastructure |

The three that most affect results are **1.1** (categorical sampling is biased, which affects k-means++ and
GMM sampling), **1.2** (the EM covariance update is not the maximum-likelihood update) and **1.3** (LPC on
short or silent frames returns unstable filters or `NaN`).

### Decisions needed from you

These are the items whose fix is labelled *Needs your approval*, in whole or in part.

| Item | Decision |
|---|---|
| 1.3 | Switch `lpc` to the biased autocorrelation estimate. It guarantees a stable filter but changes every LPC result. |
| 1.5 | Keep the squared mel filters and document them (recommended), or switch to the conventional weighting. |
| 2.10 | Document the two frame-count conventions (recommended), or unify them. |
| 2.11 | Mark the two un-included source files as work in progress (recommended), include them, or delete them. |
| 2.12 | Delete the unused functions and constants, or keep them. |
| 2.13 | Replace `return nothing` with an error in `GMM` and `pitch_timefreq` (documented and tested behaviour). |
| 2.15 | `vad` return type; camelCase names in the stats layer; RAPT marker size. |
| 3.1 | Add a `max_iter` keyword to `kmeans!` (new API). |
| 3.2 | Add `rng` arguments (new API and a new dependency). |
| 3.3 | Add a covariance floor to EM (new behaviour). |
| 3.5 | Pin the TFA source to a tag. |
| 3.10 | Move the test fixtures out of `src/`. |
| 3.11 | Rename the RAPT constants. |
| 3.12 | Simplify the boolean returns in the GMM consistency checks (style only). |
| 3.14 | Delete two unused WAV files; drop the `SpeechBox.` qualification in tests (style only). |
| 3.15 | Add coverage reporting to CI; remove the dead `stable` badge. |

---

## 1. Errors

### Numerical / algorithmic

#### 1.1 Categorical sampling draws from the wrong distribution

*(reproduced)* — [GMM.jl:244](../src/GMM.jl#L244), [kmeans.jl:40](../src/kmeans.jl#L40)

Both `sample(::Categorical)` and `kmeanspp` pick an index with `findclosest(rand(), cdist)`. TFA's
`findclosest` returns the element *nearest* to the value, but inverse-CDF sampling needs the *first element
≥* the value. Outcome `i` is therefore chosen with probability `(p[i] + p[i+1])/2` (the first gets
`p[1] + p[2]/2`, the last gets `p[end]/2`).

| True probabilities | Observed over 200,000 draws |
|---|---|
| `[0.7, 0.1, 0.1, 0.1]` | `[0.749, 0.101, 0.100, 0.051]` |
| `[0.25, 0.0, 0.5, 0.25]` | `[0.500, 0.000, 0.374, 0.126]` |

Consequences: `sample(::GMM)` draws components with the wrong weights (the last component is always
under-sampled by half), and k-means++ does not use D² weighting. The existing `Categorical` test only checks
the stored `cdist`, never the draws.

**Recommended fix** — *Verified.* Replace the nearest-value search with a first-element-≥ search. The `min`
guards the case where the last CDF entry rounds to just below 1.

```diff
@@ src/GMM.jl:244 @@
-sample(C::Categorical) = findclosest(rand(), C.cdist)
+sample(C::Categorical) = min(searchsortedfirst(C.cdist, rand()), length(C.cdist))
@@ src/kmeans.jl:40 @@
-        ncin = findclosest(rand(),cdist)
+        ncin = min(searchsortedfirst(cdist,rand()), length(cdist))
@@ src/SpeechBox.jl:17 (findclosest is then unused) @@
-using TimeFrequencyAnalysis: findclosest, generate_ticks #unexported helpers: k-means++/categorical sampling; axis ticks for the pitch plot recipes
+using TimeFrequencyAnalysis: generate_ticks #unexported helper: axis ticks for the pitch plot recipes
```

After the fix the same two cases gave `[0.700, 0.099, 0.101, 0.100]` and `[0.250, 0.000, 0.500, 0.250]`.
Random draws change for a given seed; the suite still passes with the seed in `test/setup.jl`.

#### 1.2 EM M-step computes covariances about the old means

*(reproduced)* — [GMM.jl:353](../src/GMM.jl#L353)

`update_ML` accumulates `Σ[m]` from `x - G.μ[m]`, where `G.μ[m]` is the mean from the *previous* iteration,
not the mean just computed in the same loop. The result equals the textbook update plus
`(μ_new − μ_old)(μ_new − μ_old)'`, so covariances are inflated whenever the means move. On one iteration from
a random initialisation the covariance of two of four components differed from the ML update by 113% and 242%
(relative Frobenius error); the result matched "covariance about the old mean" exactly.

The fixed point is the same, so training still converges towards the right answer and the log-likelihood was
monotone in the run tried, but each step is not the ML update the name and docstring promise, monotonicity is
no longer guaranteed, and convergence is slower.

**Recommended fix** — *Verified.* Finish accumulating the mean before starting on the covariance, by
splitting the loop over the data into two passes.

```diff
@@ src/GMM.jl:348-360 (update_ML) @@
     for m ∈ 1:nmix
         for n ∈ axes(x,2)
             kn = γ[m,n]*k[m]
             @inbounds @simd for i ∈ 1:ndim
                 μ[m][i] += kn*x[i,n]
-                temp[i,m] = x[i,n] - G.μ[m][i]
+            end
+        end
+        for n ∈ axes(x,2) #Second pass: covariance about the updated mean
+            kn = γ[m,n]*k[m]
+            @inbounds @simd for i ∈ 1:ndim
+                temp[i,m] = x[i,n] - μ[m][i]
             end
             @inbounds for j ∈ 1:ndim
```

After the fix all four components match the textbook M-step to a relative error of about 2e-15. Training
results change (that is the point); the existing GMM tests still pass.

#### 1.3 `lpc` can return unstable filters and `NaN`s

*(reproduced)* — [lpc.jl:12-20](../src/lpc.jl#L12-L20), [levinson_durbin.jl:3-18](../src/levinson_durbin.jl#L3-L18)

- *Unstable filter.* `lpc(x, p)` feeds Levinson-Durbin the autocorrelation from TFA's `acorr`, which is the
  *unbiased* estimate (each lag divided by `N − lag`). That sequence is not guaranteed positive definite. A
  40-sample two-tone frame at order 12 gave a reflection coefficient of magnitude 7.9 and a negative
  prediction error energy (−0.30), i.e. an unstable all-pole model. Long, noise-like frames are unaffected,
  which is why the tests pass.
- *Silent frames.* `lpc(zeros(100), 4)` returns `[1.0, NaN, NaN, NaN, NaN]` (0/0 at
  [levinson_durbin.jl:9](../src/levinson_durbin.jl#L9)). `lpc_response` on a framed all-zero signal returned
  31,680 `NaN`s. Real recordings with digital silence hit this.
- *Order 0.* `lpc(x, 0)` throws `BoundsError` instead of returning `[1.0]`.

**Recommended fix, silent frames and order 0** — *Verified.* One guard covers both. It has no effect on any
other input.

```diff
@@ src/lpc.jl:17 @@
 function lpc(rxx::AbstractVector{<:AbstractFloat})
+    if((length(rxx)==1)||(rxx[1]==0)) #Order 0, or an all-zero signal (digital silence): the model is the identity filter
+        a = zeros(eltype(rxx),length(rxx))
+        a[1] = 1
+        return a
+    end
     α,_ = levinson_durbin(rxx)
```

After the fix `lpc(zeros(100), 4)` is `[1.0, 0.0, 0.0, 0.0, 0.0]`, `lpc(x, 0)` is `[1.0]`, and `lpc_response`
on a silent signal has no `NaN`s (a silent frame gives a flat response of 1).

**Recommended fix, unstable filter** — *Verified, but needs your approval.* Rescale the unbiased estimate
from `acorr` to the biased one, which is positive semi-definite and so keeps every pole inside the unit
circle.

```diff
@@ src/lpc.jl:12 @@
 function lpc(x::AbstractVector{<:AbstractFloat}, p::Int)
     rxx = acorr(x, p+1)
+    len = length(x)
+    for i ∈ eachindex(rxx)
+        rxx[i] = rxx[i]*(len-i+1)/len #Biased autocorrelation estimate (acorr returns the unbiased one): keeps the all-pole model stable
+    end
     return lpc(rxx)
 end
```

This needs your approval because it changes every LPC result, and not only slightly on frame-sized input: on
a 400-sample frame of the test recording at order 10 the leading coefficients moved from
`[1.0, −1.549, 1.739, −1.246]` to `[1.0, −1.481, 1.557, −0.987]`. With it, the two-tone example has all
poles inside the unit circle, and the existing LPC tests pass. If you prefer to keep the unbiased estimate,
the alternative is to leave the code and add one sentence to the `lpc` docstring saying the model can be
unstable for short frames. Add this sentence to the docstring if you take the fix:

> When computed from `x`, the biased autocorrelation estimate is used so that the all-pole model is stable.

#### 1.4 RAPT lag taper is off by a factor of `fs`

*(reproduced)* — [pitch_RAPT.jl:154](../src/pitch_RAPT.jl#L154), [pitch_RAPT.jl:165](../src/pitch_RAPT.jl#L165)

The local cost is `1 − C(1 − β·L)` with `L` the candidate *lag in samples* and `β = LAG_WT/(fs/F0min)`. The
code computes `β/cands[j]`, but `cands[j]` is a frequency in Hz, so the lag is `fs/cands[j]` and the term
should be `β*fs/cands[j]`. For a 16 kHz signal the term evaluated to 4.3e-6 where 0.069 was intended, so
`LAG_WT` currently has no effect.

**Recommended fix** — *Verified.* `fs` is already defined at the top of the function.

```diff
@@ src/pitch_RAPT.jl:165 @@
-            βLⱼ = β/carray[i].cands[j]
+            βLⱼ = β*fs/carray[i].cands[j]
```

After the fix a candidate at `F0min` with a NACF of 1 has a local cost of exactly `LAG_WT`, as the algorithm
defines it.

#### 1.5 Mel filterbank weights are squared before being applied to the power spectrum

*(reproduced; intent to confirm)* — [mfcc.jl:32](../src/mfcc.jl#L32)

`melbankm` returns triangular filters that sum to exactly 1 across filters at every bin. `melfcc` then squares
them (`fbank.^2`) and multiplies by the power spectrum. The squared filters sum to between 0.5 and 1.0 across
bins, so energy midway between filter centres is under-weighted by up to half, and the filters are no longer
triangular. The conventional MFCC applies the triangular weights directly to the power spectrum. The comment
("squaring triangular mel-filters to multiple with power spectrum") suggests this was deliberate.

**Recommended fix** — *Needs your approval (which of the two).* The comment reads as a deliberate choice
(the triangles are amplitude responses, so their squares weight power), so the minimal fix is to say so in
the docstring and leave the code alone. Add to the first paragraph of the `melfcc` docstring
([mfcc.jl:6](../src/mfcc.jl#L6)):

> The triangular mel filters are treated as amplitude responses, so it is their squares that weight the power spectrum.

If the squaring was *not* intended, the code change is one line, but it changes every MFCC value and should
be treated as a breaking change:

```diff
@@ src/mfcc.jl:32 @@
-    fbank = convert(Matrix{T},fbank.^2); #squaring triangular mel-filters to multiple with power spectrum
+    fbank = convert(Matrix{T},fbank); #triangular mel-filters weight the power spectrum directly
```

### Crashes on valid input

#### 1.6 `vad(energy_fraction(), …)` throws for small fractions

*(reproduced)* — [vad.jl:41-42](../src/vad.jl#L41-L42)

`num_unvoiced_frames` rounds to 0 for `unvoiced_fraction = 0.0` (and for any fraction below `0.5/num_frames`),
and `sorted_energy[0]` throws `BoundsError`. Zero is a legitimate request ("mark nothing unvoiced").

**Recommended fix** — *Verified.*

```diff
@@ src/vad.jl:41 @@
     num_unvoiced_frames = Int(round(unvoiced_fraction*sig_frames.num_frames))
+    if(num_unvoiced_frames==0) #No frame is to be marked as not voiced
+        return ones(Int,sig_frames.num_frames)
+    end
     en_thr = sorted_energy[num_unvoiced_frames]
```

#### 1.7 `melbankm` fails when two filter centres land on the same bin

*(reproduced)* — [mfcc.jl:67-73](../src/mfcc.jl#L67-L73)

`range(0, stop=1, length=1)` is an `ArgumentError`. `melbankm(16000, 129; nfilt=40)` and
`melfcc(randn(8000), 8000; nfilt=40)` both throw. 40 filters at 8 kHz with 20 ms frames is an ordinary
configuration.

**Recommended fix** — *Verified.* Coincident centres mean the DFT cannot resolve that many filters, so there
is no well-defined filterbank to return. The minimal fix is to reject the configuration with a message that
says what to change. `Δ` is the package's own first-difference helper.

```diff
@@ src/mfcc.jl:64 (melbankm) @@
     cindx = Int.(round.(fspace*(npts-1)/(fs/2)).+1) #Filter centre indices (first at 0, final at Fs/2)
+    if(minimum(Δ(cindx))<1)
+        error("$nfilt mel filters cannot be resolved with $npts DFT points (adjacent filter centres coincide): reduce nfilt or increase npts")
+    end
     fbank = zeros(nfilt,npts);
```

Making such configurations *work* (for example by using a longer DFT in `melfcc`) would be new behaviour and
is not proposed.

#### 1.8 `melfcc` with `ncoef > nfilt` throws an opaque `BoundsError`

*(reproduced)* — [mfcc.jl:41](../src/mfcc.jl#L41)

The docstring states the constraint but nothing enforces it. (The docstring also says "less than"; `ncoef ==
nfilt` works.)

**Recommended fix** — *Verified.* The docstring wording is corrected under 2.1.

```diff
@@ src/mfcc.jl:17 (melfcc) @@
 function melfcc(frames::framed_signal{T};ncoef=13,nfilt=17) where {T<:AbstractFloat}
+    if(ncoef>nfilt)
+        error("ncoef ($ncoef) must not exceed nfilt ($nfilt)")
+    end
```

#### 1.9 RAPT candidate search crashes on silent segments and on `Float32` signals

*(reproduced)* — [pitch_RAPT.jl:116-124](../src/pitch_RAPT.jl#L116-L124), [pitch_RAPT.jl:137](../src/pitch_RAPT.jl#L137)

- With `A_FACT = 0.0` the NACF of an all-zero window is 0/0 = `NaN`, `findpeaks_sorted` finds no peaks, and
  `mags[1]` throws `BoundsError`. `RAPT_pitch_candidates` on one second of zeros fails this way.
  `RAPT_cands_local_costs` has the same exposure at `maximum(carray[i].Φ)`
  ([line 162](../src/pitch_RAPT.jl#L162)) for a frame with no candidates.
- For a `signal{Float32}`, TFA's `nacf` returns `Float64` (the `nconst` keyword promotes it), so the
  constructor at [line 28](../src/pitch_RAPT.jl#L28) builds a `RAPT_candidates{Float64}`, which cannot be
  stored in the `Vector{RAPT_candidates{Float32}}` allocated at [line 134](../src/pitch_RAPT.jl#L134):
  `MethodError: Cannot convert`. The `Float32` test set does not cover RAPT.

**Recommended fix** — *Verified.* Return an empty candidate set when there are no peaks, give a frame with
no candidates an unvoiced cost of `VO_BIAS`, and convert the NACF magnitudes to the signal's precision. The
root cause of the `Float32` failure is in TFA's `nacf`; the conversion makes SpeechBox independent of it.

```diff
@@ src/pitch_RAPT.jl:117 (RAPT_pitch_candidates) @@
     inds, mags = findpeaks_sorted(cf)
+    if(isempty(mags)) #No peaks in the NACF (e.g. digital silence, where it is 0/0): no candidates
+        return RAPT_candidates(0,T[],T[],indx,indx/fs,fs)
+    end
     thr = CAND_TR*mags[1]
@@ src/pitch_RAPT.jl:124 @@
-    return RAPT_candidates(num_cands,cands,mags[1:num_cands],indx,indx/fs,fs)
+    return RAPT_candidates(num_cands,cands,convert(Vector{T},mags[1:num_cands]),indx,indx/fs,fs)
@@ src/pitch_RAPT.jl:162 (RAPT_cands_local_costs) @@
-        lcosts[1,i] = VO_BIAS + maximum(carray[i].Φ)
+        lcosts[1,i] = VO_BIAS + (carray[i].num_cands>0 ? maximum(carray[i].Φ) : 0.0)
```

After the fix one second of zeros gives 98 frames with no candidates, and a `Float32` signal gives a
`Vector{RAPT_candidates{Float32}}`. Candidates for the test recording are unchanged (identical hash).

#### 1.10 `kmeans` with more centres than points throws `BoundsError`

*(reproduced)* — [kmeans.jl:33-45](../src/kmeans.jl#L33-L45)

`kmeanspp` runs out of points and `pdist2cdist` indexes an empty vector. Related: `kmeanspp(data, 0)` returns
one centre *(reproduced)*, and, by inspection, if every remaining point coincides with a chosen centre, all
distances are 0, `K = 1/0` at [statistics_utilities.jl:201](../src/statistics_utilities.jl#L201) and the CDF
becomes `NaN`.

**Recommended fix** — *Verified.* Check the number of centres on entry, and pick the first remaining point
when every remaining point sits on a centre. (The sampling line is shown with the 1.1 fix applied. The whole
function with 1.1, 1.10 and 3.8 applied is listed under 3.8.)

```diff
@@ src/kmeans.jl:33-40 (kmeanspp) @@
 function kmeanspp(data::AbstractMatrix{T}, ncntrs::Int) where T<:AbstractFloat
+    if((ncntrs<1)||(ncntrs>size(data,2)))
+        error("Cannot pick $ncntrs centres from $(size(data,2)) data points")
+    end
     cin = [rand(1:size(data,2))]
     din = collect(1:size(data,2))
     deleteat!(din,cin)
     while(length(cin)<ncntrs)
         mindist = mindist2cntrs(data[:,cin], data[:,din])
-        cdist = pdist2cdist(mindist)
-        ncin = findclosest(rand(),cdist)
+        if(maximum(mindist)==0) #Every remaining point coincides with a chosen centre: any of them will do
+            ncin = 1
+        else
+            cdist = pdist2cdist(mindist)
+            ncin = min(searchsortedfirst(cdist,rand()), length(cdist))
+        end
```

The same check for `kmrand()` comes with the 1.14 fix.

#### 1.11 `findpeaks` edge cases

*(reproduced)* — [internal_utilities.jl:18-41](../src/internal_utilities.jl#L18-L41)

- A length-1 input throws `BoundsError` (`x[2]`).
- *(added in revision 2)* With `min_dist > 2`, when merging leaves a single peak the loop evaluates
  `minimum(Δ(ind))` on an empty vector and throws `ArgumentError`. `findpeaks([0,1,0,1,0]; min_dist = 3)`
  fails this way. The default `min_dist = 2` never enters the loop, which is why nothing has hit it.
- Flat-topped peaks are missed entirely: `findpeaks([0.0, 1.0, 1.0, 0.0])` returns no peaks, because the
  test is strict on both sides.
- The signature is `x::Vector`, so views and ranges are a `MethodError`; callers copy columns to work around
  it ([pitch_spectral_comb.jl:19](../src/pitch_spectral_comb.jl#L19)).

**Recommended fix** — *Verified* for the first, second and fourth bullets.

```diff
@@ src/internal_utilities.jl:17-20 @@
-#Find local peaks/maximas in a sequence, keeping peaks at least min_dist samples apart
-function findpeaks(x::Vector; min_dist::Int = 2)
+#Find local peaks/maximas in a sequence, keeping peaks at least min_dist samples apart.
+#Only strict local maxima are found: a flat-topped peak (two or more equal samples) is not reported.
+function findpeaks(x::AbstractVector; min_dist::Int = 2)
     ind = Int[]
     mag = eltype(x)[]
+    if(length(x)<2) #A peak needs at least one neighbour
+        return ind,mag
+    end
@@ src/internal_utilities.jl:36 @@
-        while(minimum(Δ(ind))<min_dist)
+        while((length(ind)>1)&&(minimum(Δ(ind))<min_dist))
@@ src/internal_utilities.jl:45 @@
-function findpeaks_sorted(x::Vector; min_dist::Int = 2, num_peaks::Int = 0)
+function findpeaks_sorted(x::AbstractVector; min_dist::Int = 2, num_peaks::Int = 0)
```

Flat-topped peaks — *No change recommended* beyond the comment in the diff above. `findpeaks` is internal
and is only given NACF and comb responses, where exactly equal neighbouring samples do not occur in
practice. Handling plateaus would mean rewriting the scan, which is more than a minimal fix. Peaks found for
the test recording are unchanged by the fix (identical hash).

#### 1.12 `preemphasis` on an empty vector throws `BoundsError`

*(reproduced)* — [utilities.jl:13](../src/utilities.jl#L13)

**Recommended fix** — *Verified.*

```diff
@@ src/utilities.jl:11 @@
     y = Vector{T}(undef,length(x))
+    if(isempty(x))
+        return y
+    end
     α = T(0.95)
```

### Silent wrong output

#### 1.13 `closest_centre!` reads out of bounds instead of erroring

*(reproduced)* — [kmeans.jl:64-70](../src/kmeans.jl#L64-L70)

The loop is `@inbounds` over `eachindex(ccntr)`. With `length(ccntr) = 20` and 8 data points it returned 20
"assignments", the last 12 computed from memory past the end of `data`.

*Correction to revision 1:* `mindist2cntrs` is not affected. It sizes its own output from `data`, and a
mismatch in the number of rows raises `DimensionMismatch` in both functions *(reproduced)*. The only
unguarded case is the length of `ccntr`.

**Recommended fix** — *Verified.* One check before the loop; the cost is nil next to the loop itself.

```diff
@@ src/kmeans.jl:64 (closest_centre!) @@
 function closest_centre!(ccntr::AbstractVector{Int}, cntrs::AbstractMatrix{T}, data::AbstractMatrix{T}) where T<:AbstractFloat
+    if(length(ccntr)!=size(data,2))
+        error("closest_centre must have one element per data point ($(size(data,2))), got $(length(ccntr))")
+    end
     temp = Vector{T}(undef,size(cntrs,2))
```

The docstring notes and the sentence in `kmeans.md` that describe the functions as unchecked are dealt with
under 3.15.

#### 1.14 `kmrand` initialisation samples with replacement

*(reproduced)* — [kmeans.jl:118](../src/kmeans.jl#L118), [GMM.jl:79](../src/GMM.jl#L79)

`rand(1:n, k)` can pick the same point twice: 57.7% of initialisations had a duplicate centre for `k = 4`,
`n = 8`. Duplicate centres give an empty cluster that `kmeans_update!` then leaves untouched for ever
([kmeans.jl:127](../src/kmeans.jl#L127)), so the caller silently gets fewer distinct clusters than asked for.
`GMMinit(init_rand(), …)` has the same draw and starts two components identical.

**Recommended fix** — *Verified.* A small helper that draws distinct indices, used at both sites. It uses
only Base (`randperm` would need Random back in `[deps]`, which the migration removed) and also gives the
`kmrand()` path the check that 1.10 gives `kmeanspp`.

```diff
@@ src/statistics_utilities.jl (end of file, after pdist2cdist) @@
+
+#Pick k distinct indices from 1:n at random (sampling without replacement)
+function rand_distinct(n::Int, k::Int)
+    if((k<1)||(k>n))
+        error("Cannot pick $k distinct points from $n data points")
+    end
+    return sortperm(rand(n))[1:k]
+end
@@ src/kmeans.jl:118 @@
-kmeans_init(::kmrand, data::AbstractMatrix{<:AbstractFloat}, ncntrs::Int) = data[:,rand(1:size(data,2),ncntrs)]
+kmeans_init(::kmrand, data::AbstractMatrix{<:AbstractFloat}, ncntrs::Int) = data[:,rand_distinct(size(data,2),ncntrs)]
@@ src/GMM.jl:79 @@
-    mindx = rand(1:npts,nmix)
+    mindx = rand_distinct(npts,nmix)
```

After the fix the duplicate rate in the same experiment is 0 in 1000. An empty cluster can then only arise
from duplicated *data points*; leaving such a centre where it is remains the behaviour, and re-seeding empty
clusters would be new functionality.

#### 1.15 `generate_circle_cluster` leaves the last column uninitialised for some sizes

*(reproduced)* — [statistics_utilities.jl:30-31](../src/statistics_utilities.jl#L30-L31)

`0:Δθ:2π-Δθ` is a floating-point range whose length is one short of `npts` for 298 of the sizes 1–2000 (the
first is 21). The loop then fills `npts − 1` columns and the last keeps whatever was in memory. The sizes the
tests use (4 and 8) are unaffected.

**Recommended fix** — *Verified.* State the length instead of the end point.

```diff
@@ src/statistics_utilities.jl:31 @@
-    θ = 0:Δθ:2π-Δθ
+    θ = range(0,step=Δθ,length=npts)
```

#### 1.16 Running-statistics defects

[statistics_utilities.jl](../src/statistics_utilities.jl)

- *(reproduced)* `running_meancov!` ends with `C += C'; C /= 2`
  ([lines 104-105](../src/statistics_utilities.jl#L104-L105)). Both statements rebind the local name, so the
  caller's matrix is never symmetrised; the function returns a new matrix that `running_meancov` discards. The
  returned covariance is correct to rounding (it matched `cov`) but `issymmetric` is `false` (asymmetry
  ~2e-17), and it is this matrix that `GMMinit(init_kmeans(), …)` uses for every component.
- *(reproduced)* `running_meanvar` and `running_meancov` return `NaN` for a single column.
- *(by inspection)* `k = 1/j` is `Float64`, so for `Float32` data every update is computed in `Float64` and
  converted back on store. The result type is right but the arithmetic is not in the input precision.

**Recommended fix, symmetrisation** — *Verified.* Assign in place. Broadcasting copies the aliased `C'`
first, so this is safe.

```diff
@@ src/statistics_utilities.jl:103-105 (running_meancov!) @@
     C .*= N
-    C += C'
-    C /= 2
+    C .= (C .+ C')./2
```

After the fix `issymmetric` is `true`; the mean is unchanged and the covariance changes only at rounding level.

**Recommended fix, single column** — *No change recommended.* `Statistics.var` and `cov` also return `NaN`
for one observation, so this is consistent with Base and not a defect.

**Recommended fix, precision** — *Verified.* The `k = zero(T)` declarations above these lines show `T` was
intended.

```diff
@@ src/statistics_utilities.jl:45, :65 @@
-        k = 1/j
+        k = one(T)/j
@@ src/statistics_utilities.jl:91, :118 (indented by four spaces at line 118) @@
-        k = 1/n
+        k = one(T)/n
@@ src/statistics_utilities.jl:72, :102 @@
-    N = 1/(size(x,2)-1)
+    N = one(T)/(size(x,2)-1)
```

`Float64` results are unchanged (identical hashes for `running_mean` and `running_meanvar`).

---

## 2. Inconsistencies

### Docstrings and docs that do not match the code

#### 2.1 `melfcc` docstring names keywords that do not exist

[mfcc.jl:2-16](../src/mfcc.jl#L2-L16)

It documents `ncoeff` and `wind_dur`; the code takes `ncoef` and `win_dur`. Calling with the documented
`ncoeff=13` is a `MethodError` *(reproduced)*. `wind_dur` appears in the signature lines and `win_dur` in the
argument list of the same docstring.

**Recommended fix** — *Verified.* Correct the docstring to match the code; renaming the keywords would break
callers.

```diff
@@ src/mfcc.jl:2-4 @@
-    melfcc(frames; nfilt=17, ncoeff=13)
-    melfcc(signal; nfilt=17, ncoeff=13, wind_dur=0.02, win_shift=0.01)
-    melfcc(x, fs; nfilt=17, ncoeff=13, wind_dur=0.02, win_shift=0.01)
+    melfcc(frames; nfilt=17, ncoef=13)
+    melfcc(signal; nfilt=17, ncoef=13, win_dur=0.02, win_shift=0.01)
+    melfcc(x, fs; nfilt=17, ncoef=13, win_dur=0.02, win_shift=0.01)
@@ src/mfcc.jl:13 @@
-- `ncoeff`: number of desired MFCC coefficients (must be less than `nfilt`) including C₀ [default=13]
+- `ncoef`: number of desired MFCC coefficients (must not exceed `nfilt`) including C₀ [default=13]
```

#### 2.2 `kmeans!` and `kmeans` docstrings

[kmeans.jl:134-143](../src/kmeans.jl#L134-L143), [kmeans.jl:157-168](../src/kmeans.jl#L157-L168)

- `kmeans!(centres, data, number_of_centres; …)` — there is no `number_of_centres` argument.
- Both say the shift is "measured in terms of square of L2 distance". `max_centre_shift` returns the square
  *root* ([kmeans.jl:100](../src/kmeans.jl#L100)); a centre moved by 3 reports 3.0, not 9.0 *(reproduced)*.
  The comment above the function ("Maximum L2 distance") is right.

**Recommended fix** — *Verified.* Correct the docstrings; the code is consistent with its own comment.

```diff
@@ src/kmeans.jl:135 @@
-    kmeans!(centres, data, number_of_centres; [update_threshold = 0.0])
+    kmeans!(centres, data; [update_threshold = 0.0])
@@ src/kmeans.jl:139 and :163 @@
-measured in terms of square of L2 distance, falls below `update_threshold`.
+measured in terms of L2 distance, falls below `update_threshold`.
```

#### 2.3 `lpc_response` docstring

[lpc.jl:48-54](../src/lpc.jl#L48-L54)

The default is shown as `linfreq_array(0, fs/2, length(x))`; that positional form does not exist
*(reproduced: `MethodError`)* and the code uses `linfreq_array(fmax = fs/2, nfrqs = …)`. For the `frames`
method the default is described with `length(x)` and `fs`, neither of which is an argument; it is
`frame_length` and `frames.signal.fs`. The `comp()` methods are exercised by the tests but undocumented.

**Recommended fix** — *Verified.*

```diff
@@ src/lpc.jl:49-53 @@
-    lpc_response(x, fs[, N = round(fs/1000)+2 ]; frqs = linfreq_array(0, fs/2, length(x)))
-    lpc_response(frames[, N = round(fs/1000)+2 ]; frqs = linfreq_array(0, fs/2, length(x)))
+    lpc_response(x, fs[, N = round(fs/1000)+2 ]; frqs = linfreq_array(fmax = fs/2, nfrqs = length(x)))
+    lpc_response(frames[, N = round(fs/1000)+2 ]; frqs = linfreq_array(fmax = fs/2, nfrqs = frame_length))
+    lpc_response(comp(), x, fs[, N]; frqs)
+    lpc_response(comp(), frames[, N]; frqs)
 
 Compute the magnitude response of the Linear Predictive Coding (LPC) / Autoregressive (AR) filter model (of order `N`) of signal in array `x` with sampling rate `fs` at frequencies specified in `frqs`.
-When the input is a framed signal `frames`, the magnitude response of the LPC/AR filter model in each frame is computed and concatenated to form an LPC spectrogram.
+When the input is a framed signal `frames`, the magnitude response of the LPC/AR filter model in each frame is computed and concatenated to form an LPC spectrogram, with one column for each of the `num_signal_frames` frames that lie entirely within the signal (`fs` and `frame_length` are then those of `frames`).
+With `comp()` as the first argument only the array of magnitudes is returned, without the `spectrum`/`timefreq` object around it.
```

#### 2.4 `trainML` docstring omits the number of mixtures

[GMM.jl:367-378](../src/GMM.jl#L367-L378)

Documented as `trainML([initalise_method], data, num_iterations)`; the methods are
`trainML(init, data, nmix, niter)` and `trainML(data, nmix, niter)`.

**Recommended fix** — *Verified.*

```diff
@@ src/GMM.jl:369 @@
-    trainML([initalise_method], data, num_iterations)
+    trainML([initialise_method], data, num_mixtures, num_iterations)
@@ src/GMM.jl:373 @@
-parameters may be obtained from a GMM object `G` or estimated from `data` using a suitable initialisation method:
+parameters may be obtained from a GMM object `G` or estimated from `data`, for a model with `num_mixtures` components, using a suitable initialisation method:
```

#### 2.5 `vad` docstrings call the frame energy an "L2 norm"

[vad.jl:18](../src/vad.jl#L18), [vad.jl:35](../src/vad.jl#L35)

`frame_energy` is the sum of squares (the squared L2 norm). The second docstring also refers to
`unvoiced_fractions`; the keyword is `unvoiced_fraction`.

**Recommended fix** — *Verified.*

```diff
@@ src/vad.jl:18 and :35 (the same phrase in both) @@
-(L2 norm computed using the `frame_energy` function)
+(sum of squared samples, computed using the `frame_energy` function)
@@ src/vad.jl:35 @@
-(specified by `unvoiced_fractions`)
+(specified by `unvoiced_fraction`)
```

#### 2.6 `pitch` comment and docstring

[pitch.jl:7-15](../src/pitch.jl#L7-L15)

`max_f₀ = 600.0  #Assume highest f₀ is 200Hz` — the comment and the value disagree. The docstring says "the
`vad` function is used" without mentioning that the threshold is hard-coded to 0.02 rather than `vad`'s
default of 0.05.

**Recommended fix** — *Verified.* Make the comment and docstring describe what the code does. (If 200 Hz was
the intended limit, changing the value instead is a behaviour change and your call.)

```diff
@@ src/pitch.jl:10 @@
-    max_f₀ = 600.0  #Assume highest f₀ is 200Hz
+    max_f₀ = 600.0  #Assume highest f₀ is 600Hz
@@ src/pitch.jl:7 @@
-The `vad` function is used to determine voicing in each frame and `NaN` is returned for unvoiced frames.
+The `vad` function (energy threshold algorithm with `threshold = 0.02`) is used to determine voicing in each frame and `NaN` is returned for unvoiced frames.
```

(The docstring is one long line; only its last sentence is shown.)

#### 2.7 Two different repository URLs

[docs/src/index.md:21](../docs/src/index.md#L21)

The docs home page tells users to add `https://github.com/unsw-edu-au/SpeechBox.jl.git`. The README, the
`deploydocs` target in [docs/make.jl:24](../docs/make.jl#L24), the badges and the git remote all use
`vidhyasaharan/SpeechBox.jl`. The migration plan carries the same stale URL (see 2.16).

**Recommended fix** — *Verified.*

```diff
@@ docs/src/index.md:21 @@
-pkg> add https://github.com/unsw-edu-au/SpeechBox.jl.git
+pkg> add https://github.com/vidhyasaharan/SpeechBox.jl.git
```

#### 2.8 Module docstring and docs home describe features that are not public

[SpeechBox.jl:4-6](../src/SpeechBox.jl#L4-L6), [docs/src/index.md:12-13](../docs/src/index.md#L12-L13)

- The module docstring advertises "Gaussian mixture modelling utilities", but nothing from `GMM.jl` is
  exported or included in a docs page (`GMM`, `trainML`, `logprob`, `sample`, `Gaussian`, `Categorical` all
  have docstrings that no page renders).
- The home page says plot recipes are provided for "pitch overlays", but `pitch_timefreq`, the only way to get
  one, is neither exported nor documented.
- [docs/src/pitch.md:4](../docs/src/pitch.md#L4) says "RAPT - Not implemented yet" while
  [pitch_RAPT.jl](../src/pitch_RAPT.jl) holds 185 lines of candidate generation, local costs and a plot
  recipe.
- `kmeanspp` has a full docstring ([kmeans.jl:26-32](../src/kmeans.jl#L26-L32)) but is not exported and not
  in `kmeans.md`.

**Recommended fix** — *Verified.* Reword the three descriptions so they match what is public. Exporting the
GMM or pitch-overlay API instead would be a design decision and is not proposed.

```diff
@@ src/SpeechBox.jl:4-6 @@
 Basic speech processing and analysis routines: framing-based feature extraction (MFCCs),
-voice activity detection, LPC analyses, pitch estimation, and clustering / Gaussian mixture
-modelling utilities.
+voice activity detection, LPC analyses, pitch estimation, and k-means clustering. (Gaussian
+mixture modelling code is included but is not yet part of the exported API.)
@@ docs/src/index.md:12-13 @@
-`speech_waveform` is kept as an alias for the `signal` container. Plot recipes are
-provided for signals, magnitude spectra, spectrograms and pitch overlays.
+`speech_waveform` is kept as an alias for the `signal` container. Plot recipes are
+provided for signals, magnitude spectra and spectrograms; a recipe for pitch overlays exists
+for the internal (not exported) `SpeechBox.pitch_timefreq` object.
@@ docs/src/pitch.md:4 @@
-- *RAPT* - Not implemented yet
+- *RAPT* - Partially implemented (candidate generation only) and internal; not yet available through `pitch`
```

`kmeanspp` — *No change recommended.* A docstring on an internal helper is in line with the migration plan's
quality bar; only its typos need fixing (2.17).

#### 2.9 Exported names with no docstring

*(reproduced via `Docs.hasdoc`)*

`energy_threshold`, `energy_fraction`, `kmpp`, `kmrand`, `spectral_comb`. These are the algorithm selectors
users must type. (`checkdocs = :exports` does not flag them because it only checks docstrings that exist.)

**Recommended fix** — *Verified.* One docstring each, and each name added to the `@docs` block of its page.
The second part is required: with the docstrings added but not listed, `makedocs` stops with a
`:missing_docs` error *(reproduced)*.

````diff
@@ src/vad.jl:1-3 @@
+"""
+    energy_threshold()
+
+Algorithm selector for [`vad`](@ref): frames with energy above a fraction of the maximum frame energy are voiced.
+"""
 struct energy_threshold end
 
+"""
+    energy_fraction()
+
+Algorithm selector for [`vad`](@ref): a set fraction of the frames, those with the lowest energy, are not voiced.
+"""
 struct energy_fraction end
@@ src/pitch.jl:1 @@
+"""
+    spectral_comb()
+
+Algorithm selector for [`pitch`](@ref): f₀ is estimated from the position of the peak of the response to a spectral comb.
+"""
 struct spectral_comb end
@@ src/kmeans.jl:104-106 @@
 abstract type KMinit end
+
+"""
+    kmpp()
+
+Initialisation method selector for [`kmeans`](@ref) and [`kmeans_init`](@ref): k-means++.
+"""
 struct kmpp <: KMinit end
+
+"""
+    kmrand()
+
+Initialisation method selector for [`kmeans`](@ref) and [`kmeans_init`](@ref): points picked at random from the data.
+"""
 struct kmrand <: KMinit end
@@ docs/src/vad.md:11-13 @@
 ```@docs
 vad
+energy_threshold
+energy_fraction
 ```
@@ docs/src/pitch.md:6-8 @@
 ```@docs
 pitch
+spectral_comb
 ```
@@ docs/src/kmeans.md:16-17 @@
 ```@docs
 kmeans_init
+kmpp
+kmrand
````

### Code that disagrees with itself

#### 2.10 Per-frame features have different lengths for the same `framed_signal`

*(reproduced)*

For one second at 16 kHz with default framing:

| Function | Frames returned | Field used |
|---|---|---|
| `vad` | 100 | `num_frames` (includes zero-padded tail frames) |
| `melfcc` | 100 | `num_frames` |
| `pitch(spectral_comb(), …)` | 99 | `num_signal_frames` |
| `lpc_response` | 99 | `num_signal_frames` |

Features from the same frames cannot be stacked without trimming, and `pitch` internally pairs a 99-column
comb response with a 100-element VAD vector ([pitch.jl:13-21](../src/pitch.jl#L13-L21); harmless because the
shorter one drives the loop).

**Recommended fix** — *Verified (documentation); unifying needs your approval.* TFA has the same split
(`frame_energy` and `enframe` cover `num_frames`; `specgram` and `periodogram` cover `num_signal_frames`), so
SpeechBox is mirroring its core. Changing any function's output length is a behaviour change. The minimal fix
is one sentence in each docstring saying which count it returns:

| Docstring | Sentence to add |
|---|---|
| `vad` ([vad.jl:9](../src/vad.jl#L9)) | The result has one element for each of the `num_frames` frames (the trailing zero padded ones included). |
| `melfcc` ([mfcc.jl:6](../src/mfcc.jl#L6)) | The result has one column for each of the `num_frames` frames (the trailing zero padded ones included). |
| `pitch` ([pitch.jl:7](../src/pitch.jl#L7)) | One value is returned for each of the `num_signal_frames` frames that lie entirely within the signal. |
| `lpc_response` | Already in the 2.3 diff. |

#### 2.11 Two source files are never included

[SpeechBox.jl:43-56](../src/SpeechBox.jl#L43-L56)

[pitch_spectral_comb.jl](../src/pitch_spectral_comb.jl) (`prob_voiced` and helpers) and
[distortion_measures.jl](../src/distortion_measures.jl) (Itakura / Itakura-Saito distances) are not in the
`include` list, so none of their functions exist in the module and none are tested. The migration plan lists
"distortion measures" among what SpeechBox keeps. Knock-on dead code: `lpc_magz` and `lpc_freqz`
([lpc.jl:31-43](../src/lpc.jl#L31-L43)) are only used by the un-included file, and `lpc_magz` duplicates
`lpc_response(comp(), …)`.

**Recommended fix** — *Needs your approval (which option).* Including the files would bring in untested
functions, which is outside this review; deleting them is your call. The minimal option, recommended, is to
make the omission visibly deliberate:

```diff
@@ src/SpeechBox.jl:56 @@
 include("GMM.jl")
 
+#Not included (work in progress, untested): pitch_spectral_comb.jl, distortion_measures.jl
+
 end # module
```

If you would rather delete them (git history keeps them), remove `lpc_magz` and `lpc_freqz` in the same
change.

#### 2.12 Other unused code

- RAPT constants never referenced: `FREQ_WT`, `VTRAN_C`, `VTR_A_C`, `VTR_S_C`, `DOUBL_C`
  ([pitch_RAPT.jl:8-13](../src/pitch_RAPT.jl#L8-L13)); `RAPT_nacf`
  ([pitch_RAPT.jl:178-185](../src/pitch_RAPT.jl#L178-L185)) is never called.
- `generate_4_clusters`, `rand_allpole`, `rand_vocalfilter_resonance` are not called from `src/` or `test/`.
- `m` from `running_meancov` is discarded at [GMM.jl:69](../src/GMM.jl#L69).
- Commented-out former implementations: [vad.jl:53-83](../src/vad.jl#L53-L83),
  [lpc.jl:22-27](../src/lpc.jl#L22-L27), [mfcc.jl:18](../src/mfcc.jl#L18), [mfcc.jl:38](../src/mfcc.jl#L38),
  several in `pitch_RAPT.jl` and `spectral_comb.jl`.

**Recommended fix** — *Verified* for the three edits below; deleting unused functions *needs your approval*.

```diff
@@ src/GMM.jl:69 (the form levinson_durbin's caller already uses) @@
-    m,C = running_meancov(data)
+    _,C = running_meancov(data)
@@ src/pitch_RAPT.jl:1-2 @@
 #RAPT algorithm parameters from Talkin, D., & Kleijn, W. B. (1995). A robust algorithm for pitch tracking (RAPT). Speech coding and synthesis, 495, 518.
+#(FREQ_WT, VTRAN_C, VTR_A_C, VTR_S_C and DOUBL_C belong to the dynamic programming stage, which is not implemented yet)
 const F0min = 50.0
```

Delete the commented-out implementations that git history already keeps: `vad.jl` lines 53-83,
`lpc.jl` lines 22-27 and line 95 (`# println(r)`), `mfcc.jl` lines 18 and 38. The suite and docs are
unaffected.

The unused functions (`generate_4_clusters`, `rand_allpole`, `rand_vocalfilter_resonance`, `RAPT_nacf`) and
the unused constants are left in place: they may be in use in your own scripts, and the constants are the
published RAPT parameters.

#### 2.13 Invalid input is handled three different ways

- Returns `nothing`: `GMM(w, μ, Σ)` on inconsistent parameters ([GMM.jl:37-39](../src/GMM.jl#L37-L39)),
  `pitch_timefreq` on a length mismatch ([pitch_objects.jl:21-39](../src/pitch_objects.jl#L21-L39)).
- Documented as unchecked: the k-means functions.
- Throws whatever the first failing line throws: everything else.

Returning `nothing` is the worst of the three because the failure surfaces later and elsewhere. `trainML`
is exposed to it *(by inspection)*: if `update_ML` produces weights that do not sum to ≈1, `GMM` returns
`nothing` and the next iteration dies with a `MethodError` on `nothing`.

**Recommended fix** — *Needs your approval.* `pitch_timefreq` returning `nothing` is documented in its
docstring and asserted by a test, so this is a deliberate convention and changing it is your decision. If you
approve, the minimal form keeps the existing `if` and adds an `else` branch (checked in isolation; not part
of the verified set):

```diff
@@ src/GMM.jl:37-39 @@
     else
-        return nothing
+        error("Inconsistent GMM parameters: w, μ and Σ need one entry per component, the weights must sum to 1, and all means and covariances must have the same dimension")
     end
@@ src/pitch_objects.jl:30-31 @@
         return pitch_timefreq(convert(Vector{T},pitch), pindex, msp)
+    else
+        error("pitch must have one value per frame ($(size(msp.components,2))), got $(length(pitch))")
     end
@@ src/pitch_objects.jl:37-38 @@
         return pitch_timefreq(pitch, amp2db(msp))
+    else
+        error("pitch must have one value per frame ($(frames.num_signal_frames)), got $(length(pitch))")
     end
@@ src/pitch_objects.jl:13 (docstring) @@
-Returns `nothing` if the length of `pitch` does not match the number of frames.
+Raises an error if the length of `pitch` does not match the number of frames.
@@ test/pitch_objects_tests.jl:25 @@
-    @test SpeechBox.pitch_timefreq(p[1:end-1], frames) === nothing
+    @test_throws ErrorException SpeechBox.pitch_timefreq(p[1:end-1], frames)
```

#### 2.14 Element-type handling is uneven

The package is advertised (and tested) as generic over `AbstractFloat`, but:

- `melbankm` always returns `Float64`, and `frq2mel(1000f0)` returns `Float64` because of the literal
  `1127.01048` *(reproduced)*. `melfcc` converts afterwards, so only direct callers notice.
- `RAPT_cands_local_costs`, `cand_tuples`, `comb_resp_peak_diff` hard-code `Float64`.
- `pitch_estimation_filter(q::T, γ::T)` requires both arguments to have the same type, so
  `generate_logfrq_pitch_comb(γ = 2)` is a `MethodError` *(reproduced)* although the keyword is typed `Real`.
- `kmeans!` requires centres and data to share an element type; mixing is a `MethodError` *(reproduced)*.
- `lpc` rejects integer input while `melfcc`'s array method accepts any `Array{<:AbstractFloat}` including
  matrices ([mfcc.jl:51](../src/mfcc.jl#L51)).
- `rand_allpole(fs, num_res::Real)` passes `num_res` to `zeros`, so anything but an `Int` fails
  *(reproduced)*.

**Recommended fix** — *Verified* for the two code changes and two docstring sentences; *No change
recommended* for the rest.

```diff
@@ src/spectral_comb.jl:2 @@
-pitch_estimation_filter(q::T, γ::T) where {T} =  1/(γ - cos(2π*exp(q)))
+pitch_estimation_filter(q::Real, γ::Real) =  1/(γ - cos(2π*exp(q)))
@@ src/lpc.jl:112 @@
-function rand_allpole(fs::Real = 8000, num_res::Real = 10)
+function rand_allpole(fs::Real = 8000, num_res::Int = 10)
@@ src/mfcc.jl:59 (melbankm docstring, end of the sentence) @@
-and optionally the number of equally spaced mel filters `nfilt`
+and optionally the number of equally spaced mel filters `nfilt`. The matrix is always `Float64`, whatever the type of `fs`.
@@ src/kmeans.jl:140 (kmeans! docstring) @@
-* `centres` must be a matrix of floats with each column representing a cluster centre
+* `centres` must be a matrix of floats with each column representing a cluster centre, of the same element type as `data`
```

Left alone: making `melbankm`/`frq2mel` generic would touch every line of them for no change in `melfcc`'s
output; the `Float64` in the RAPT cost code is internal and correct; and `melfcc` accepting a matrix mirrors
TFA's `framed_signal(x::Array{<:AbstractFloat}, …)`, so it is consistent with the core (a correction to
revision 1).

#### 2.15 Smaller code-level inconsistencies

Each bullet is followed by its fix.

- **`vad` returns `Vector{Int}` of 0/1** where a `BitVector`/`Vector{Bool}` is what the values mean; `pitch`
  then compares `v[i]==1`.
  **Fix** — *No change recommended.* The 0/1 array is documented in `vad.md` and asserted by the tests;
  changing the return type is an API change that would need your approval.
- **`allpole` builds `ZeroPoleGain([0], poles, 1)`** ([lpc.jl:99](../src/lpc.jl#L99)): a filter named
  "all-pole" with one zero at the origin and 2N poles.
  **Fix** — *Verified.* Give it the 2N zeros at the origin that `1/A(z)` has. The magnitude response is
  unchanged; the output is no longer delayed by 2N−1 samples. The suite passes.

  ```diff
  @@ src/lpc.jl:99 @@
  -    return DSP.Filters.ZeroPoleGain([0],poles,1)
  +    return DSP.Filters.ZeroPoleGain(zeros(Int,2*num_poles),poles,1)
  ```
- **`preemphasis` sets `y[1] = 0.05*x[1]`** ([utilities.jl:13](../src/utilities.jl#L13)), i.e. it assumes
  `x[0] = x[1]`, where zero initial state would give `y[1] = x[1]`. Its docstring also writes ``z^-1`` where
  [utilities.md](../docs/src/utilities.md) correctly writes ``z^{-1}``.
  **Fix** — *Verified.* Keep the behaviour and document it.

  ```diff
  @@ src/utilities.jl:8 (end of the docstring sentence) @@
  -using high pass filter: ``H(z) = 1 - 0.95z^-1``
  +using high pass filter: ``H(z) = 1 - 0.95z^{-1}``. The sample before the start of the signal is taken to be equal to `x[1]`, so the first output sample is `0.05*x[1]`.
  ```
- **Naming styles are mixed within the stats layer**: `normaliseWeights!`, `isconsistentParams`, `GMMinit`,
  `trainML` (camelCase) next to `kmeans_init`, `closest_centre`, `running_mean` (snake_case).
  **Fix** — *No change recommended.* Renaming is a coding-style change and is not proposed without your
  approval.
- **Plot recipes are split**: `pitch_timefreq` in [plot_recipes.jl](../src/plot_recipes.jl), `RAPT_timefreq`
  in [pitch_RAPT.jl:71-106](../src/pitch_RAPT.jl#L71-L106). The RAPT recipe also uses the local *cost* as
  marker size, so better candidates are drawn smaller.
  **Fix** — *No change recommended* for the location (moving it is reorganisation, not a defect). The marker
  size *needs your approval*, because the intended appearance is not stated anywhere. If "larger means
  better" is the intent, the change is `util[i] = 1 - lc[j+1,indx]` at
  [pitch_RAPT.jl:62](../src/pitch_RAPT.jl#L62); this was not checked visually.
- **`GMM(means)` and both `GMMinit` methods fill `Σ` with the same matrix object** for every component
  (`G.Σ[1] === G.Σ[2]` *(reproduced)*); a later in-place edit of one covariance changes all of them.
  **Fix** — *Verified.*

  ```diff
  @@ src/GMM.jl:55 @@
  -    Σ = [Ī for i ∈ 1:ncomp]
  +    Σ = [copy(Ī) for i ∈ 1:ncomp]
  @@ src/GMM.jl:73 @@
  -    Σ = [C for i ∈ 1:nmix]
  +    Σ = [copy(C) for i ∈ 1:nmix]
  @@ src/GMM.jl:85 @@
  -    Σ = [II for i ∈ 1:nmix]
  +    Σ = [copy(II) for i ∈ 1:nmix]
  ```
- **`Gaussian`'s docstring allows positive *semi*-definite `Σ`**, but the constructor calls `cholesky`, which
  throws on a singular matrix *(reproduced)*. The `GMM` docstring says the same, and its constructor calls
  `inv`.
  **Fix** — *Verified.* Correct both docstrings.

  ```diff
  @@ src/GMM.jl:22 @@
  -(symmetric and positive semi-definite)
  +(symmetric and positive definite)
  @@ src/GMM.jl:261 @@
  -    `Σ` must be a symmetric, positive semi-definite matrix. This is NOT checked.
  +    `Σ` must be a symmetric, positive definite matrix. This is NOT checked.
  ```
- **The header comments** at [statistics_utilities.jl:1](../src/statistics_utilities.jl#L1) and
  [:15](../src/statistics_utilities.jl#L15) list the centres as "[-1,1], [1,-1], [-1,1] and [1,1]"; `[-1,1]`
  appears twice and `[-1,-1]` is missing.
  **Fix** — *Verified.* Write "[1,1], [1,-1], [-1,1] and [-1,-1]" in both, the order of the columns of `c`.
- **[levinson_durbin.jl:2](../src/levinson_durbin.jl#L2)**: the comment stops mid-sentence ("to estimate LPC
  from").
  **Fix** — *Verified.* `#Levinson-Durbin Recursion to estimate LPC from an autocorrelation sequence`

### Stale material

#### 2.16 `dev docs/TFA-migration-plan.md` no longer describes the repository

- Gives `unsw-edu-au/SpeechBox.jl` in the install steps; the repo has since moved (commit `d1be9cf`, "Moved to
  public repo").
- The status log ends on 2026-08-11 at "compat TFA 0.2". Since then: compat bumped to 0.3 then 0.4, and the
  project moved to Pkg workspaces (`85ff12e`). None of this is logged.
- The local co-development example uses `~/.julia/dev/SpeechBox.jl`; the checkout is `~/.julia/dev/SpeechBox`.
- Stage 3 has no status.
- The package-boundaries table lists "distortion measures" as something SpeechBox keeps; the file is not
  included in the module (2.11).

*Correction to revision 1:* the plan's statement that TFA supports Julia 1.10 is still true (`julia = "1.10"`
in TFA's `Project.toml`). It is SpeechBox that now requires 1.12.

**Recommended fix** — *Not applied to the scratch copy (text only).* Leave the existing log rows as the
history they are and make these edits:

| Where | Change |
|---|---|
| Line 113 | `unsw-edu-au/SpeechBox.jl.git` → `vidhyasaharan/SpeechBox.jl.git` |
| Line 122 | `~/.julia/dev/SpeechBox.jl` → `~/.julia/dev/SpeechBox` |
| Line 27 | After "distortion measures" add "(file present, not yet included in the module)" |
| Line 93 | Add the current state to the Stage 3 heading, e.g. "— not started" |
| Line 104 | Add: "These predate the move to Pkg workspaces (2026-12-22); re-verify before relying on them." |

and append these rows to the status log (dates and commits from `git log`):

```markdown
| 2026-08-11 | Post-stage 2 | **SpeechBox repo moved** to github.com/vidhyasaharan/SpeechBox.jl (`d1be9cf`). |
| 2026-08-17 | Maintenance | TFA compat → 0.3 (`657ffc5`). |
| 2026-08-18 | Maintenance | TFA compat → 0.4 (`46b7058`). |
| 2026-12-22 | Maintenance | Moved to Pkg workspaces (`85ff12e`): `test/` and `docs/` are workspace projects; SpeechBox now requires Julia 1.12. |
```

#### 2.17 Typos in user-facing text

**Recommended fix** — *Verified* (all but the last row, which is in a file that is not included). The right
column is the corrected text. Two more instances found while applying the fixes are included
(`intialise_method`).

| Where | Text | Corrected |
|---|---|---|
| [lpc.jl:57](../src/lpc.jl#L57) | plot title "LPC/AR Model Magnitude Respose" (shown on every LPC spectrum plot) | "LPC/AR Model Magnitude Response" |
| [lpc.jl:30](../src/lpc.jl#L30), [:47](../src/lpc.jl#L47) | "dicrete-time" | "discrete-time" |
| [docs/src/lpc.md:6](../docs/src/lpc.md#L6) | "magnitude respone" | "magnitude response" |
| [docs/src/pitch.md:3](../docs/src/pitch.md#L3) | "identy voiced frames" | "identify voiced frames" |
| [docs/src/vad.md:3](../docs/src/vad.md#L3) | "generates an array 1s and 0s" | "generates an array of 1s and 0s" |
| [docs/src/vad.md:3](../docs/src/vad.md#L3) | "can make use different" | "can make use of different" |
| [kmeans.jl:29](../src/kmeans.jl#L29) | "Indentfies", "alogrithm" | "Identifies", "algorithm" |
| [kmeans.jl:12](../src/kmeans.jl#L12), [:61](../src/kmeans.jl#L61), [:82](../src/kmeans.jl#L82) | "does not check the whether" | "does not check whether" |
| [kmeans.jl:111](../src/kmeans.jl#L111) | "can random or k-means++" | "can be random or k-means++" |
| [kmeans.jl:114](../src/kmeans.jl#L114), [:167](../src/kmeans.jl#L167) | "`intialise_method`" | "`initialise_method`" |
| [GMM.jl:102](../src/GMM.jl#L102) | "log-likelyhood" | "log-likelihood" |
| [GMM.jl:369](../src/GMM.jl#L369) | "initalise_method" | "initialise_method" |
| [GMM.jl:376](../src/GMM.jl#L376) | "poitsn" | "points" |
| [pitch_spectral_comb.jl:1](../src/pitch_spectral_comb.jl#L1) | "bifference" | "difference" |

---

## 3. Recommendations

### Robustness

#### 3.1 Give `kmeans!` an iteration cap

[kmeans.jl:149](../src/kmeans.jl#L149) loops until the largest shift is ≤ `update_threshold`, which defaults
to exactly 0.0. That normally terminates, but there is no safeguard and no way for a caller to bound the run
time. `kmeans!` also returns `nothing`; returning the centres is the convention for `!` functions.

**Recommended fix, return value** — *Verified.*

```diff
@@ src/kmeans.jl:153-154 @@
         max_shift = max_centre_shift(cntrs, old_cntrs)
     end
+    return cntrs
 end
```

**Recommended fix, iteration cap** — *Needs your approval* (it adds a keyword, i.e. new API). With the
default below, behaviour is unchanged unless a caller sets it. Checked in isolation: `max_iter = 1` gives
exactly one `kmeans_update!`.

```diff
@@ src/kmeans.jl:144-153 @@
-function kmeans!(cntrs::AbstractMatrix{T}, data::AbstractMatrix{T}; update_threshold::Real = 0.0) where T<:AbstractFloat
+function kmeans!(cntrs::AbstractMatrix{T}, data::AbstractMatrix{T}; update_threshold::Real = 0.0, max_iter::Int = typemax(Int)) where T<:AbstractFloat
     …
     max_shift::T = typemax(T)
-    while(max_shift > update_threshold)
+    iter = 0
+    while((max_shift > update_threshold)&&(iter < max_iter))
         copy!(old_cntrs,cntrs)
         kmeans_update!(ccntr, cntrs, data)
         max_shift = max_centre_shift(cntrs, old_cntrs)
+        iter += 1
     end
```

`kmeans` would need the same keyword passed through for it to be reachable from there.

#### 3.2 Let callers control randomness

`kmeanspp`, `kmeans_init`, `GMMinit`, `sample`, `rand_allpole` all use the global RNG, which is why the suite
needs `Random.seed!` in [test/setup.jl:13](../test/setup.jl#L13).

**Recommended fix** — *No change recommended within this review.* An `rng` argument is new API on five
functions and needs `Random` back in `[deps]` for `AbstractRNG`, which the migration removed. It is listed
for a later decision rather than as a fix.

#### 3.3 Guard EM against degenerate components

*(by inspection)* `update_ML` has no floor on `Nm` or on the covariance. A component that loses all its
points yields `Inf`/`NaN` parameters, and a component that collapses onto few points yields a singular `Σ`.

**Recommended fix** — *Verified* for the zero-occupancy case: stop with a message that names the component
instead of producing `NaN`s that surface an iteration later.

```diff
@@ src/GMM.jl:344-345 (update_ML) @@
     for i ∈ eachindex(w,Nm)
+        if(Nm[i]==0)
+            error("Mixture component $i has no data assigned to it (its responsibilities sum to zero)")
+        end
         w[i] = Nm[i]/N
```

A variance floor *needs your approval*: it is new behaviour with a parameter to choose, so it is not
proposed here.

#### 3.4 Validate arguments at public entry points

Beyond the cases in section 1: `unvoiced_fraction` outside [0, 1], `nfilt < 2`, `ncntrs < 1`.

**Recommended fix** — *Verified.* Limited to the cases that currently give a wrong result or an opaque
`BoundsError`/`ArgumentError` *(each reproduced)*. `ncntrs < 1` is covered by the 1.10 and 1.14 checks. A
`threshold` outside [0, 1] and mismatched row counts need nothing: the first gives all or no frames voiced,
the second already raises `DimensionMismatch`.

```diff
@@ src/vad.jl:37 @@
 function vad(::energy_fraction, sig_frames::framed_signal; unvoiced_fraction::Real = 0.2)
+    if((unvoiced_fraction<0)||(unvoiced_fraction>1))
+        error("unvoiced_fraction must lie between 0 and 1, got $unvoiced_fraction")
+    end
@@ src/mfcc.jl:61 @@
 function melbankm(fs,npts;nfilt=17)
+    if(nfilt<2)
+        error("At least 2 mel filters are needed, got nfilt = $nfilt")
+    end
```

#### 3.5 Pin the TFA source

[Project.toml:15](../Project.toml#L15) tracks `rev = "main"`. Any breaking push to TFA's main (a 0.5 release)
makes every existing SpeechBox commit, including tagged ones, fail to resolve against `compat = "0.4"`.

**Recommended fix** — *Needs your approval* (it changes your release workflow: each TFA release then needs a
one-line bump here, alongside the compat bump you already do by hand).

```diff
@@ Project.toml:15 @@
-TimeFrequencyAnalysis = {rev = "main", url = "https://github.com/vidhyasaharan/TimeFrequencyAnalysis.jl.git"}
+TimeFrequencyAnalysis = {rev = "v0.4.2", url = "https://github.com/vidhyasaharan/TimeFrequencyAnalysis.jl.git"}
```

The local TFA tag `v0.4.2` has the same tree hash as the TFA recorded in the current manifest, so this pins
exactly what the suite was run against. Whether that tag is pushed was not checked. This item goes away once
both packages are registered.

### Performance

None of these change results; each was checked to give bit-identical output on the test recording or on
seeded synthetic data.

#### 3.6 `melfcc` allocates several arrays per frame

[mfcc.jl:36-42](../src/mfcc.jl#L36-L42): `extract_frame` copies, `win.*…` allocates, `rfp*buf`, `abs2.(…)`,
`fbank*…`, `log.(…)`, `dcp*…` and `fbuf[1:ncoef]` each allocate. The buffers `buf`/`fbuf` set up before the
loop suggest avoiding this was the intent; `fbuf` is in fact rebound on the first iteration, so its
preallocation only serves to plan the DCT.

**Recommended fix** — *Verified.* Two one-line changes remove the frame copy, the windowed-frame temporary
and the coefficient slice. Allocation for the test recording fell from 2.80 MB to 1.35 MB.

```diff
@@ src/mfcc.jl:37 @@
-        buf[1:1:flen] = win.*extract_frame(frames,i);
+        buf[1:1:flen] .= win.*view_frame(frames,i);
@@ src/mfcc.jl:41 @@
-        mfcc[:,i] = fbuf[1:ncoef];
+        @views mfcc[:,i] = fbuf[1:ncoef];
```

Removing the rest needs `mul!` into preallocated spectrum and filterbank buffers, which rewrites the loop
body. That is more than a minimal fix and is not proposed.

#### 3.7 `kmeans_update!` builds two boolean masks per centre per iteration

[kmeans.jl:126-130](../src/kmeans.jl#L126-L130): `sum(ccntr.==i)` and `data[:,ccntr.==i]` build the mask
twice and copy the selected columns.

**Recommended fix** — *Verified.* Build the index list once (the `findall(… .== …)` form `vad.jl` uses) and
take a view. Allocation per call fell from 146 kB to 49 kB for 5000 points and 4 centres.

```diff
@@ src/kmeans.jl:126-130 @@
-    for i ∈ axes(cntrs,2)
-        if(sum(ccntr.==i)>0)
-            cntrs[:,i] = running_mean(data[:,ccntr.==i])
+    @views for i ∈ axes(cntrs,2)
+        indx = findall(ccntr.==i)
+        if(!isempty(indx))
+            cntrs[:,i] = running_mean(data[:,indx])
         end
     end
```

A single pass that accumulates sums and counts would be O(n) with no allocation, but it changes the order of
the floating-point operations and so the last bits of the centres, which an existing test compares with `==`.
It is not proposed.

#### 3.8 `kmeanspp` recomputes every distance each round

[kmeans.jl:37-43](../src/kmeans.jl#L37-L43) copies `data[:,cin]` and `data[:,din]` and recomputes the
distance from every point to every chosen centre, O(n·k²) overall.

**Recommended fix** — *Verified.* Keep the minimum-distance vector between rounds and update it against the
newest centre only. For 20,000 points and 64 centres the time fell from about 0.07 s to under 0.01 s. Against a copy of
the current algorithm with only the 1.1 sampling line corrected, it picked identical centres in 300 of 300
seeded trials.

```diff
@@ src/kmeans.jl:36-43 (on top of 1.1 and 1.10) @@
     deleteat!(din,cin)
+    @views mindist = mindist2cntrs(data[:,cin], data[:,din])
     while(length(cin)<ncntrs)
-        mindist = mindist2cntrs(data[:,cin], data[:,din])
         if(maximum(mindist)==0) #Every remaining point coincides with a chosen centre: any of them will do
             …
         push!(cin, din[ncin])
         deleteat!(din,ncin)
+        deleteat!(mindist,ncin)
+        @views for i ∈ eachindex(din) #Only the newest centre can bring a point closer
+            mindist[i] = min(mindist[i], dist(SqL2(), data[:,din[i]], data[:,cin[end]]))
+        end
     end
```

`kmeanspp` with 1.1, 1.10 and 3.8 applied, as tested:

```julia
function kmeanspp(data::AbstractMatrix{T}, ncntrs::Int) where T<:AbstractFloat
    if((ncntrs<1)||(ncntrs>size(data,2)))
        error("Cannot pick $ncntrs centres from $(size(data,2)) data points")
    end
    cin = [rand(1:size(data,2))]
    din = collect(1:size(data,2))
    deleteat!(din,cin)
    @views mindist = mindist2cntrs(data[:,cin], data[:,din])
    while(length(cin)<ncntrs)
        if(maximum(mindist)==0) #Every remaining point coincides with a chosen centre: any of them will do
            ncin = 1
        else
            cdist = pdist2cdist(mindist)
            ncin = min(searchsortedfirst(cdist,rand()), length(cdist))
        end
        push!(cin, din[ncin])
        deleteat!(din,ncin)
        deleteat!(mindist,ncin)
        @views for i ∈ eachindex(din) #Only the newest centre can bring a point closer
            mindist[i] = min(mindist[i], dist(SqL2(), data[:,din[i]], data[:,cin[end]]))
        end
    end
    return cin
end
```

#### 3.9 Smaller performance items

Each bullet is followed by its fix.

- **`findpeaks` recomputes `Δ(ind)` in full each time it removes one peak**
  ([internal_utilities.jl:36-38](../src/internal_utilities.jl#L36-L38)): quadratic in the number of peaks.
  **Fix** — *No change recommended.* The loop only runs for `min_dist > 2` and peak counts are in the tens;
  removing the recomputation means restructuring the loop.
- **`pitch` slices `comb_resp[1:mindx,i]` (a copy) per frame** ([pitch.jl:17](../src/pitch.jl#L17)).
  **Fix** — *Verified.*

  ```diff
  @@ src/pitch.jl:16 @@
  -    for i ∈ axes(comb_resp,2)
  +    @views for i ∈ axes(comb_resp,2)
  ```
- **`trainML` makes a second full pass over the data each iteration** to record the log-likelihood
  ([GMM.jl:385](../src/GMM.jl#L385)).
  **Fix** — *No change recommended.* Reusing the E-step's values would record the likelihood of the model
  *before* each update instead of after it, shifting the returned `LL` by one iteration.
- **`update_ML`'s `temp` is `ndim × nmix`** but only one column is live at a time
  ([GMM.jl:337](../src/GMM.jl#L337)).
  **Fix** — *Verified.* Make it a vector and drop the `,m` index where it is used (shown on top of 1.2).

  ```diff
  @@ src/GMM.jl:337 @@
  -    temp = Matrix{T}(undef,ndim,nmix)
  +    temp = Vector{T}(undef,ndim)
  @@ src/GMM.jl (update_ML, second pass) @@
  -                temp[i,m] = x[i,n] - μ[m][i]
  +                temp[i] = x[i,n] - μ[m][i]
  …
  -                    Σ[m][i,j] += kn*temp[i,m]*temp[j,m]
  +                    Σ[m][i,j] += kn*temp[i]*temp[j]
  ```
- **`logprob(G, x::Matrix)` allocates a length-`nmix` vector per data point**
  ([GMM.jl:109](../src/GMM.jl#L109)).
  **Fix** — *Verified.* Allocate it once. For 3000 points allocation fell from 288 kB to 112 bytes.

  ```diff
  @@ src/GMM.jl:114-120 @@
       LL = zero(T)
  +    lprobs = Vector{T}(undef,length(G.w))
       @views for i ∈ axes(x,2)
  -        LL += logprob(G,x[:,i])
  +        logmixprob!(lprobs,G,x[:,i])
  +        LL += logsumexp(lprobs)
       end
  ```
- **The GMM constructor uses generic `inv` and `logdet`** where one Cholesky factorisation per component
  gives both.
  **Fix** — *No change recommended.* It changes the last bits of `P` and `Z`, and an existing test asserts
  `G.P[i] == inv(Σ[i])` exactly.

### Maintainability

#### 3.10 Move test fixtures out of `src/`

`generate_4_clusters`, `generate_4_circle_clusters`, `generate_circle_cluster`
([statistics_utilities.jl:1-38](../src/statistics_utilities.jl#L1-L38)) and `generate_4mix_GMM`
([GMM.jl:287-297](../src/GMM.jl#L287-L297)) exist only for the tests.

**Recommended fix** — *Needs your approval* (they are reachable as `SpeechBox.generate_…` and may be used in
your own scripts). If approved it is a pure move: cut the four functions into `test/setup.jl`, write
`SpeechBox.GMM` in `generate_4mix_GMM`, and drop the `SpeechBox.` prefix from the 7 calls in
`kmeans_tests.jl` and `GMM_tests.jl`. Not applied to the scratch copy.

#### 3.11 Avoid shadowing and generic module-level names

`ndims` is used as a local variable in [kmeans.jl:145](../src/kmeans.jl#L145) and
[GMM.jl:78](../src/GMM.jl#L78), shadowing `Base.ndims`. The RAPT constants `frame_step`, `F0min`, `F0max`,
`N_CANDS` ([pitch_RAPT.jl:2-16](../src/pitch_RAPT.jl#L2-L16)) are module-level names generic enough to
collide with future code. Inside the package, `Distance`, `SqL2`, `L2`, `pairwise`, `Gaussian`, `Categorical`
and `sample` mirror names from Distances.jl, Distributions.jl and StatsBase. The exported `kmeans` already
clashes with Clustering.jl for anyone loading both.

**Recommended fix, `ndims`** — *Verified.* Use `ndim`, the name `GMM.jl` already uses for the same quantity.

```diff
@@ src/kmeans.jl:145-146 @@
-    ndims,ncntrs = size(cntrs)
-    old_cntrs = Matrix{T}(undef,ndims,ncntrs)
+    ndim,ncntrs = size(cntrs)
+    old_cntrs = Matrix{T}(undef,ndim,ncntrs)
@@ src/GMM.jl:78 @@
-    ndims,npts = size(data)
+    ndim,npts = size(data)
@@ src/GMM.jl:81 @@
-    II = convert(Matrix{T},collect(I(ndims)))
+    II = convert(Matrix{T},collect(I(ndim)))
```

**Recommended fix, the rest** — *No change recommended.* Renaming the RAPT constants is a naming-convention
change that also touches the tests, so it needs your approval. The mirrored names are harmless while
unexported, and renaming the exported `kmeans` would break callers.

#### 3.12 Simplify the consistency checks

[GMM.jl:160-196](../src/GMM.jl#L160-L196): `if cond return true else return false end` is `return cond`;
`wμ & wΣ & μΣ` checks a relation the first two already imply; the `flag &= true`/`flag &= false` ternaries
reduce to `all(...)`. `isconsistentDimensions` also indexes `μ[1]` before checking that `μ` is non-empty.

**Recommended fix** — *No change recommended.* The rewrites are coding-style changes and are not proposed
without your approval. The one functional point does not need a fix: `isconsistentParams` checks the
component counts and the weights first, so an empty `μ` never reaches `isconsistentDimensions` through it.

### Tests

#### 3.13 Coverage gaps

The suite is green but does not exercise:

- any drawn sample distribution (which is how 1.1 survives);
- the EM update against a reference M-step (1.2);
- `vad(energy_fraction(), …)` at all;
- `preemphasis` values (only its element type);
- `pitch(spectral_comb(), …)` values (only its length and type; the comb response itself is well tested);
- `levinson_durbin` directly, or `lpc` on short, tonal or silent frames (1.3);
- `RAPT_cands_local_costs`, `cand_tuples`, `RAPT_timefreq`, and RAPT on `Float32` or silent input (1.4, 1.9);
- either plot recipe;
- `kmeans!` directly, `kmrand` uniqueness, and `k > n`.

**Recommended fix** — *Verified.* The tests below, written in the style of the existing files, cover every
gap above. All 56 pass with the *Verified* fixes applied. Run against the current code, every test set that
targets a section-1 defect fails. They are shown as one file (`test/regression_tests.jl`, included from `runtests.jl`); they can
equally be distributed among the existing test files.

The recipe tests follow TFA's approach, which needs RecipesBase as a test dependency:

```diff
@@ test/Project.toml [deps] @@
 Random = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
+RecipesBase = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
@@ test/Project.toml [compat] @@
 Random = "1"
+RecipesBase = "1"
@@ test/setup.jl:7 @@
 using Random
+using RecipesBase
+
+#RecipesBase declares is_key_supported but leaves it to the plotting package (Plots defines
+#it); provide it here so the plot recipes can be applied without loading Plots
+RecipesBase.is_key_supported(::Symbol) = true
@@ test/runtests.jl:33-35 @@
     @testset "Float32" begin
         include("float32_tests.jl")
     end
+    @testset "regressions" begin
+        include("regression_tests.jl")
+    end
```

```julia
@testset "categorical sampling" begin
    p = [0.7, 0.1, 0.1, 0.1]
    c = SpeechBox.Categorical(p)
    n = 100000
    counts = zeros(Int,length(p))
    for i ∈ 1:n
        counts[SpeechBox.sample(c)] += 1
    end
    for i ∈ eachindex(p)
        @test abs(counts[i]/n - p[i]) < 0.01
    end
    #An outcome with zero probability is never drawn
    c = SpeechBox.Categorical([0.25, 0.0, 0.5, 0.25])
    @test all(SpeechBox.sample(c) != 2 for i ∈ 1:10000)
end

@testset "EM M-step" begin
    G = SpeechBox.generate_4mix_GMM()
    x = SpeechBox.sample(G,2000)
    G₀ = SpeechBox.GMMinit(SpeechBox.init_rand(),4,x)
    γ = SpeechBox.mixture_posterior(G₀,x)
    G₁ = SpeechBox.update_ML(G₀,γ,x)
    for m ∈ 1:4
        Nm = sum(γ[m,:])
        μ = (x*γ[m,:])/Nm
        x̄ = x .- μ
        Σ = ((x̄.*γ[m,:]')*x̄')/Nm
        @test G₁.w[m] ≈ Nm/size(x,2)
        @test G₁.μ[m] ≈ μ
        @test G₁.Σ[m] ≈ Σ
    end
end

@testset "lpc edge cases" begin
    #Short tonal frame: every pole of the model must lie inside the unit circle
    x = sin.(2π*0.11 .* (0:39)) .+ 0.5 .* sin.(2π*0.31 .* (0:39))
    a = lpc(x,12)
    companion = [-a[2:end]'; Matrix(1.0I,11,12)]
    @test maximum(abs.(eigvals(companion))) < 1

    @test lpc(zeros(100),4) == [1.0, 0.0, 0.0, 0.0, 0.0]
    @test lpc(randn(100),0) == [1.0]
    silence = framed_signal(speech_waveform(zeros(8000),8000))
    @test all(isfinite, lpc_response(silence).components)
end

@testset "vad energy_fraction" begin
    frames = framed_signal(randn(16000),16000)
    @test vad(energy_fraction(), frames; unvoiced_fraction = 0.0) == ones(Int,frames.num_frames)
    v = vad(energy_fraction(), frames; unvoiced_fraction = 0.2)
    @test sum(v.==0) == Int(round(0.2*frames.num_frames))
    @test_throws ErrorException vad(energy_fraction(), frames; unvoiced_fraction = 1.5)
end

@testset "mel filterbank limits" begin
    @test_throws ErrorException melbankm(16000,129;nfilt = 40)
    @test_throws ErrorException melfcc(randn(8000),8000;nfilt = 10,ncoef = 13)
end

@testset "RAPT edge cases" begin
    silence = speech_waveform(zeros(16000),16000)
    cands = SpeechBox.RAPT_pitch_candidates(silence)
    @test SpeechBox.RAPT_maxcands(cands) == 0
    @test size(SpeechBox.RAPT_cands_local_costs(cands),1) == 1

    s32 = speech_waveform(randn(Float32,16000),16000)
    @test SpeechBox.RAPT_pitch_candidates(s32) isa Vector{SpeechBox.RAPT_candidates{Float32}}

    #Lag taper: a candidate at F0min with a NACF of 1 has a local cost of LAG_WT
    c = SpeechBox.RAPT_candidates(1,[SpeechBox.F0min],[1.0],1,0.0,16000.0)
    @test SpeechBox.RAPT_cands_local_costs([c])[2,1] ≈ SpeechBox.LAG_WT
end

@testset "kmeans limits" begin
    x = SpeechBox.generate_4_circle_clusters(2)
    @test_throws ErrorException kmeans(x,9)
    @test_throws ErrorException kmeans(x,9,kmrand())
    @test size(kmeans(x,8),2) == 8
    cc = zeros(Int,size(x,2)+1)
    @test_throws ErrorException closest_centre!(cc,x[:,1:2],x)
end

@testset "peak finding edge cases" begin
    ind,mag = SpeechBox.findpeaks([1.0])
    @test isempty(ind) && isempty(mag)
    ind,mag = SpeechBox.findpeaks([0,1,0,1,0]; min_dist = 3)
    @test length(ind) == 1
    ind,mag = SpeechBox.findpeaks(view([0.0,1.0,0.0],1:3))
    @test ind == [2]
end

@testset "utilities edge cases" begin
    @test isempty(preemphasis(Float64[]))
    for npts ∈ (21, 25, 34, 41)
        c = SpeechBox.generate_circle_cluster(npts)
        @test all(sum(abs2,c,dims=1) .≈ 1)
    end
    _,C = SpeechBox.running_meancov(randn(6,1000))
    @test issymmetric(C)
end

@testset "preemphasis values" begin
    @test preemphasis([1.0, 2.0, 4.0]) ≈ [0.05, 1.05, 2.1]
end

@testset "levinson_durbin" begin
    #Autocorrelation of a first order AR process with coefficient 0.5
    α,E,k = SpeechBox.levinson_durbin([1.0, 0.5, 0.25])
    @test k ≈ [0.5, 0.0]
    @test E ≈ 0.75
    @test lpc([1.0, 0.5, 0.25]) ≈ [1.0, -0.5, 0.0]
end

@testset "pitch values" begin
    fs = 16000
    f₀ = 150
    ar = SpeechBox.allpole([1000, 5000],[200, 500];fs)
    x = filt(ar, impulse_train(f₀, 1.0, fs))
    p = pitch(spectral_comb(), framed_signal(x, fs, 0.10, 0.01))
    voiced = p[.!isnan.(p)]
    @test !isempty(voiced)
    @test all(abs.(voiced .- f₀)./f₀ .< 0.02)
end

@testset "kmeans! in place" begin
    x = SpeechBox.generate_4_circle_clusters(8; r = 0.25)
    c = kmeans_init(x,4)
    @test kmeans!(c,x) === c
    @test sort(c[1,:]) ≈ [-1, -1, 1, 1]
end

@testset "RAPT objects and plot recipes" begin
    s = speech_waveform(sig.x[1:8000], sig.fs)
    rtf = SpeechBox.RAPT_timefreq(s)
    @test length(rtf.candarray) == size(rtf.pd.components,2)
    ptuples,util = SpeechBox.cand_tuples(rtf)
    @test length(ptuples) == sum(c.num_cands for c ∈ rtf.candarray)
    @test length(util) == length(ptuples)

    #Recipes are exercised through RecipesBase, without loading Plots
    @test length(RecipesBase.apply_recipe(Dict{Symbol,Any}(), rtf)) == 2
    frames = framed_signal(s, 0.02, 0.01)
    ptf = SpeechBox.pitch_timefreq(pitch(spectral_comb(), frames), frames)
    @test length(RecipesBase.apply_recipe(Dict{Symbol,Any}(), ptf)) == 2
end
```

#### 3.14 Test hygiene

Each bullet is followed by its fix.

- **[test/SA1.wav](../test/SA1.wav) (94 kB) and [test/piano2.wav](../test/piano2.wav) (1.2 MB) are tracked
  but not read by any test**; only `King.wav` is used.
  **Fix** — *Needs your approval* (deleting your files): `git rm test/SA1.wav test/piano2.wav`.
- **`srcdir` in [test/setup.jl:16](../test/setup.jl#L16) and `fx` in
  [test/mfcc_tests.jl:15](../test/mfcc_tests.jl#L15) are unused.**
  **Fix** — *Verified.* Delete both lines.
- **[test/lpc_tests.jl:50-51](../test/lpc_tests.jl#L50-L51) asserts exact equality of peak frequencies** from
  an entropy-seeded noise signal, although the setup comment says the LPC tests "only assert loose
  statistical tolerances".
  **Fix** — *Verified.* Allow one step of the 100 Hz frequency grid.

  ```diff
  @@ test/lpc_tests.jl:50-51 @@
  -    @test lsp.frqs[i[1]] == f[1]
  -    @test lsp.frqs[i[2]] == f[2]
  +    @test abs(lsp.frqs[i[1]] - f[1]) <= 100 #within one step of the frequency grid
  +    @test abs(lsp.frqs[i[2]] - f[2]) <= 100
  ```
- **[test/mfcc_tests.jl:5](../test/mfcc_tests.jl#L5) and several k-means/GMM tests compare floating-point
  results with `==`.**
  **Fix** — *Verified* for the one assertion that compares a computed sum of non-integers; the others compare
  values that are exact by construction and are left alone.

  ```diff
  @@ test/mfcc_tests.jl:5 @@
  -    @test sum(mb,dims=1) == ones(1,Int(ceil(0.02*fs)))
  +    @test sum(mb,dims=1) ≈ ones(1,Int(ceil(0.02*fs)))
  ```
- **The `kmrand` assertion at [test/kmeans_tests.jl:59-60](../test/kmeans_tests.jl#L59-L60) passes even when
  duplicate centres are drawn.**
  **Fix** — *Verified* (without the 1.14 fix it fails in about one run in three).

  ```diff
  @@ test/kmeans_tests.jl:57 @@
       @test size(cntrs,2) == 4
  +    @test size(unique(cntrs,dims=2),2) == 4
       @test eltype(cntrs) == eltype(x)
  ```
- **Many tests reach TFA functions through `SpeechBox.`** (`SpeechBox.impulse_train`, `SpeechBox.white_noise`,
  `SpeechBox.ar_process`, `SpeechBox.spectrum`), though they are exported.
  **Fix** — *No change recommended.* It is a style choice in the tests and is not proposed without your
  approval.

### Infrastructure

#### 3.15 Repository and CI

Each bullet is followed by its fix.

- **[TagBot.yml](../.github/workflows/TagBot.yml) only acts on registry events**, so it does nothing while
  the package is unregistered, and existing tags (`v0.5.0`) cannot have come from it.
  **Fix** — *No change recommended.* It is inert now and needed as soon as the package is registered.
- **No coverage is collected** (the codecov badge in [README.md:3](../README.md#L3) is commented out and CI
  has no coverage step).
  **Fix** — *Needs your approval* (it adds an external service and a repository secret). If approved, two
  steps after the test step in `CI.yml`, and the README badge uncommented. Not run.

  ```diff
  @@ .github/workflows/CI.yml:45 @@
         - uses: julia-actions/julia-runtest@v1
  +      - uses: julia-actions/julia-processcoverage@v1
  +      - uses: codecov/codecov-action@v5
  +        with:
  +          files: lcov.info
  +          token: ${{ secrets.CODECOV_TOKEN }}
  ```
- **[README.md:6](../README.md#L6) links to `/stable` docs.**
  *Confirmed in revision 2:* the local copy of `origin/gh-pages` holds only `dev` (its `versions.js` lists
  `"dev"` alone), so the `stable` badge leads nowhere as of the last fetch.
  **Fix** — *Needs your approval (which option).* Either remove the `stable` badge line until a tagged docs
  build exists, or re-run the Documentation workflow on the `v0.5.0` tag so that Documenter publishes
  `stable`. The first is a one-line deletion.
- **The local `Manifest.toml` was resolved on Julia 1.13.5** while CI's floor is 1.12. It is correctly
  ignored.
  **Fix** — *No change recommended.* Noted only so that it is clear the minimum-version CI job is the one
  thing testing 1.12.
- **[.gitignore](../.gitignore) has no `.DS_Store` entry** (none is tracked at present).
  **Fix** — add a line `.DS_Store`. One line; not applied to the scratch copy.
- **[docs/src/kmeans.md:3](../docs/src/kmeans.md#L3) tells users that inputs are unchecked** and "it is
  expected that users will take care to avoid mistakes".
  **Fix** — *Verified*, to go in with 1.13. After that fix the statement is too strong: a wrong `ccntr`
  length raises an error and a row mismatch already raises `DimensionMismatch`.

  ```diff
  @@ docs/src/kmeans.md:3 (one sentence of the paragraph) @@
  -The methods also do not check dimensions of inputs or bounds in for loops - *it is expected that users will take care to avoid mistakes*.
  +The methods make only minimal checks on the dimensions of their inputs - *it is expected that users will take care to avoid mistakes*.
  ```
