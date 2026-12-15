# AutoSpectralRcpp 2.0.0 (in development)

## New features

- `unmix.per.cell.af.fast()` / `unmix_per_cell_af_cpp()`: an AF library of
several profiles, as AutoSpectral and Honeychrome combine them: one mean row
per profile (`mean_rows`) and three rows of the variance of the negative per
profile; each cell is judged at the mean row with the smallest residual, and
the variance returned for M2pg is the first profile's. With one profile the
results are unchanged.
- `fix_envelope_source_rcpp()`: the per-target work of AutoSpectral's
Spectral Correction pair slopes for one source (anchored Huber slopes,
coverage, span and the binned quantiles), reading the events in place, with
the same numbers as the R code. `fix_anchored_batch_rcpp()` shares its
per-target code (unchanged results).
- `fix_lasso_path_rcpp()`: the coordinate-descent lasso path of
`correct.spectra.glasso()`, with the same numbers as the R code.
- `fix_lasso_gap_path_rcpp()`: the lasso path of Spectral Correction's joint
lasso cross-check, solved to a duality gap (scikit-learn's objective and
stopping rule), with the same numbers as the R code.
- `fix_glasso_targets_rcpp()`: Spectral Correction's joint lasso for every
target in one call, for the events' fixed random order with the share of the
fits: every fit of a target is made from one pass over its subsample (sums
and cross-products of the two halves). The same numbers as the R code to
about 1e-13 with the path solved tightly, and Honeychrome's kernel's to the
last digit.
- `fix_pair_checks_rcpp()`: the proportion check and hypernegative weight of
every candidate coefficient of Spectral Correction's phase one, reading the
events in place, with the same numbers as the R code.
- Joint pipeline (`unmix.autospectral.rcpp( pipeline = "joint" )`), same
results to rounding:
  - a candidate variant swap is solved from the cell's inverse normal matrix
  by the rank-2 Woodbury identity (O(F^2)) instead of a new Cholesky solve,
  and an accepted swap updates that inverse the same way;
  - variant banks that cannot pass the residual gate are skipped (exact
  Cauchy-Schwarz bound; without cell weighting);
  - candidates are ranked without `pow()` or square roots;
  - the first-pass AF choice works on blocks of 128 cells, one matrix product
  per projection.
  About 2.3 times faster with variants and 2 times faster with AF only (one
  thread, synthetic 31-colour panel); 1.4 times with `cell.weight = TRUE`.
- `writeFCS()` writes the data offsets in full: a data segment ending on a round
byte count (such as 120000000) was written as `1.2e+08` and the write stopped
with "FCS header is 59 bytes".
- `fcs.append.data()`: appends events (as float32) and optionally the footer
to an FCS file whose header is already written, so that
`AutoSpectral::unmix.fcs()` can write a file one chunk at a time.
- `unmix.per.cell.af.fast()` and `unmix.m2pg.fast()` read each block of events
straight from R's column-major matrices and M2pg returns its result in R's
layout: no transposed copies of the events, start, ridge or shape variances
(about 20% less peak memory), the same results bit for bit.
- `unmix.m2pg.fast()` solves 8 events at once (`lanes`; 4, or 0 for one at a
time): their normal matrices are stored interleaved, so every step of the
Cholesky, the triangular solves and the inverse diagonal is one vector
operation over the events, as in Honeychrome's M2pg kernel. Shape terms (the
AF shape bend, variant terms) change only the packed lower triangle of
S W S', as La rank-one updates from one forward solve. Same results to
rounding; about 2 times faster on one thread, 2.4 times with variant terms.
- `knn.fast()`: exact k nearest neighbours by brute force, with the dot
products as matrix products on tiles of rows; the same neighbours as
`FNN::get.knnx()`, about 20 times faster on spectra. Used by
`AutoSpectral::get.af.spectra()` for its refinement.
- `som_train_batch_cpp()` finds each event's nearest code from one matrix
product per block of 128 events for Euclidean and cosine distance; the same
codes, 7 to 9 times faster.
- `unmix.per.cell.af.fast()` works on blocks of 128 events (one matrix product
each for the OLS unmix, the AF numerators, the fitted signal, the spread term
and the fluorophore cross-terms), reuses the AF numerators for the residual
cross-terms (each AF residual direction is orthogonal to the spectra), and
ranks the positivity-weighted score without logs. The same AF choices and
values to rounding. `return.variance = TRUE` also returns the variance of the
negative at the mean AF, which M2pg needs.
- `unmix.per.cell.af.fast()`: compiled per-cell AF unmixing for the
AutoSpectral 2.0.0 `"noise"` pipeline, called by `AutoSpectral::unmix.per.cell.af(
use.rcpp = TRUE )`. The joint L2 or positivity-weighted AF choice, the clamped
or noise-aware AF abundance and the AF removal, in one OpenMP loop over
events; equal to the R code to rounding.
- `unmix.m2pg.fast()`: compiled penalised GLS rounds of M2pg for
`AutoSpectral::unmix.m2pg( use.rcpp = TRUE )`: noise-model weights, the
positivity ridge removed from each reported fluorophore, the AF solved or
fixed, and shape terms integrated out (Woodbury); equal to the R code to
rounding.
- `af.bend.fluorophores.fast()`: compiled AF shape bend of per-cell AF for
`AutoSpectral::unmix.per.cell.af( use.rcpp = TRUE )` with a bend from
`AutoSpectral::set.model.af.bend()`; equal to the R code to rounding.
- `unmix.m2pg.fast()` and `af.bend.fluorophores.fast()` work on blocks of 128
events: the products every event needs (the fitted signal, S W S' through the
packed outer products of the spectra, S W y, and for the bend S W E', E W E'
and E W d) are one matrix product per block, and the bend finishes early an
event whose robust reweighting leaves its weights unchanged. Same results to
rounding.
- The compiled code uses a fast BLAS when one is found at install: Apple's
Accelerate framework on macOS (`configure` checks that a test program using it
compiles and runs) and the static OpenBLAS shipped with Rtools on Windows,
linked into the package's own library. It is linked before R's BLAS and LAPACK,
so it serves the blocked kernels and every Armadillo matrix operation in the
package, the 1.9.x pipelines included; R's own matrix operations keep R's BLAS.
OpenBLAS runs each call on the calling thread (set when the package loads),
since the kernels run cells in parallel with OpenMP. `kernel.blas()` reports
which BLAS is in use; install with `AUTOSPECTRALRCPP_R_BLAS=1` to use R's BLAS
instead.


# AutoSpectralRcpp 1.3.6 (2026-11-26)

## Bug fixes

- `writeFCS()`: the TEXT delimiter is chosen per file as a character that
appears in no keyword or value, so nothing needs escaping and
`flowCore::read.FCS()` reads the files with its default `emptyValue = TRUE`.
Escaping by doubling is kept as a fallback and now covers keyword names too.
- `writeFCS()`: writes the required `$MODE` keyword, and sets `$PnB` to 32 and
`$PnE` to `0,0` for every parameter, as FCS 3.1 requires for floating-point
data. Matches AutoSpectral 1.9.0, which no longer copies `$MODE` from the raw
file.


# AutoSpectralRcpp 1.3.5 (2026-11-23)

## Bug fixes

- `readFCS()` and `writeFCS()`: FCS files with padding after the final TEXT
delimiter, or with empty keyword values (e.g. NovoCyte files), no longer have
their keyword/value pairs shifted. A doubled delimiter is read as an escaped
literal inside a value (FCS 3.1), and on writing, keywords with a blank name or
value are dropped and delimiters inside values are escaped. Matches
AutoSpectral 1.8.9.


# AutoSpectralRcpp 1.3.4 (2026-10-30)

## New features

- `fix_anchored_batch_rcpp()`: compiled, multithreaded kernel for the
`estimator = "anchored"` pair slopes in AutoSpectral's `fix.my.unmix()` (one
source against every target, warm-started, with iterative target-negativity
masking). AutoSpectral falls back to its R implementation if this is not
available.

## Improvements

- AF candidate scoring in `unmix_autospectral_joint_cpp()` uses a weighted-L2
fluorophore-leakage term in place of weighted-L1, computed for all candidates
at once by a rank-1 update rather than a per-cell pass over every candidate.
Faster, and matches the R pipeline in `unmix.autospectral.joint()`; AF
assignment can differ slightly from 1.3.3.


# AutoSpectralRcpp 1.3.3 (2026-09-22)

## Bug fixes

- A previous attempt to clamp AF candidate spectra that would produce bad results
for residual projection wasn't quite right, and produced hypernegative results
for some fluorophores when AF spectral profiles were nearly collinear with the
fluorophore and thus almost entirely in-span (not on the residual). This is now
guarded properly and matches the R pipeline in `unmix.autospectra.joint()`.


# AutoSpectralRcpp 1.3.1 (2026-09-03)

## Improvements

- More memory management improvements to the C++ pipeline to speed up processing.
Thread-local buffers, fewer heap allocations.

## Bug fixes

- Patched a bug wherein residual scoring for AF candidate selection would inflate
massively due to improperly normalized AF spectra.
- Safe solve to prevent crashes if singular values obtained.
- Reproducible random number generation for `fix.my.unmix()`.


# AutoSpectralRcpp 1.3.0 (2026-08-26)

## New features

- Hand-rolled Huber slope robust linear modelling to support adaptive unmixing.

## Improvements

- Faster FCS reading with reduced memory usage thanks to tips from Paul Heisig.
- Faster unmixing with reduced memory usage thanks to tips from Paul Heisig.
- Set "-O3" flag for C++ compiler to speed up processing.

## Bug fixes

- Fixed issue causing divergence in some events when running `unmix.poisson.fast()`.
Briefly, the weights could collapse to infinity, and are now clamped to the
approximate noise floor. Additional issues with tracking convergence and fallback
are fixed.


# AutoSpectralRcpp 1.2.1 (2026-08-04)

## Bug fixes

- Fix issues causing C++ crash when reading or writing large FCS files


# AutoSpectralRcpp 1.0.5 (2026-02-24)

## New features

- Fast kernel density estimation for gating and plotting in AutoSpectral.


# AutoSpectralRcpp 1.0.0 (2026-02-10)

## New features

- Parallelized C++ assignment and unmixing of per-cell autofluorescence

## Improvements

- Faster (~10x) per-cell optimization using residual-alignment pre-screening.
- Import functions from AutoSpectral rather than duplicating.


# AutoSpectralRcpp 0.2.0 (2025-12-07)

## New features

- Added fast Poisson–IRLS unmixing with incremental updates.
- Added OpenMP support with optimized C++ kernels.
- Implemented new SSM calculation pipeline.

## Improvements

- Faster Poisson–IRLS unmixing with fast QR decomposition
- Better handling of convergence with step halving, deviance monitoring
- Allow early exit if convergence reached
- unmix.wls updated to match AutoSpectral, ensuring non-negative weighting and
a more numerically stable solve.
- Hopefully faster compiler flags.


## Bug fixes

- Initial estimates for IRLS are no longer clamped to non-negative values
- Indentation error in optimize_unmix_rcpp_woodbury

---
