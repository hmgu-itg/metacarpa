# Code review of metacarpa: statistical issues first, then inefficiencies

Review of `src/metacarpa.cpp` plus a skim of the test scripts. Findings come from reading the code, not from building or running it.

## Statistical issues

**1. The pseudo-counts bias every correlation estimate downward** (`metacarpa.cpp:407`)
- `count_data()` starts with `n00(0), n01(1), n10(1), n11(0)`. That adds 1 only to the discordant cells.
- It inflates the denominator of α = n00·n11 / (n01·n10) but not the numerator. It is not symmetric smoothing like Haldane–Anscombe, which adds 0.5 to all four cells.
- The bias is small with many variants. It is real for rare masks, such as a study subset that few variants share. There the correlation is underestimated, and the p-values come out anti-conservative.
- Fix: start all four cells at 0.5, or use 0 and guard against zero cells.

**2. Negative correlations are clamped to zero, which biases ρ upward near zero** (`metacarpa.cpp:630`)
- Clamping `max(ρ̂, 0)` makes the estimator biased upward for truly independent studies. That is conservative and acceptable.
- The CHANGELOG says this stops `zse < 1`. That is true, but the matrix is still not guaranteed positive semi-definite. Each pair is estimated separately, so the 3×3-and-larger submatrices can be indefinite.
- `lu_factorize` only fails on exact singularity (`metacarpa.cpp:40`). A nearly singular or indefinite matrix gives wild GLS weights, including large negative ones, and a `betase` that isn't meaningful. There is no condition-number or PSD check, and no eigenvalue clipping or nearest-PSD projection.

**3. Z-scores lose precision between about p=1e-19 and p=1e-5** (`metacarpa.cpp:345`)
- `quantile(N, 1 - p/2)` computes `1 - p/2` in `long double`, which has about 1e-19 resolution. For p ≲ 1e-15 the tail probability is quantised, so z is wrong in the 3rd to 5th digit.
- The arbitrary-precision fallback only triggers when `1 - p/2` rounds exactly to 1 and the quantile call throws.
- Fix: use `quantile(complement(N, p/2))`. It is exact down to about 1e-4900 in `long double`, and it removes both the exception path and the 200-digit fallback.
- If the input is `p == 0`, the fallback computes `log(0)` and returns NaN, with no guard.

**4. A zero beta gets two different signs** (`metacarpa.cpp:271`, `metacarpa.cpp:759`, `metacarpa.cpp:343`)
- `sign_beta` treats `β ≥ 0` as positive, and so does `z_transform`.
- The `effects` column uses `β > 0`, so `β = 0` prints `-`.
- Each of these is harmless alone, but the two rules disagree.

**5. The p-value fallback can silently give wrong values** (`metacarpa.cpp:837-841`)
- When `p_corrected` underflows to 0, `p_stouffer` and `p_wald` are also overwritten with the asymptotic series, even if they are not extreme.
- The asymptotic series is invalid for small z. At z≈2 the error is around 10%.
- This can happen when the p-value and beta/se columns disagree, which is common with float-rounded input.
- Fix: guard each p-value separately, with a lower bound of about z>8 for using the series.
- If both tiers throw, the `catch` at line 847 only logs. `p_*` stay at 0 and are printed as real values, with no NaN or NA.

**6. The first-pass data is order-dependent for sub-masks** (`metacarpa.cpp:468`)
- `add_mask` runs only when a mask is first seen. A sub-mask first seen at variant 50,000 never receives counts from earlier variants that had a superset mask.
- So the counts for a pair of studies depend on the variant order in the files, and they undercount for rare masks.
- Fix: update every sub-mask of each seen mask, or initialise all 2^k−1 masks up front.

**7. The matrix file is written at 6 significant digits** (`metacarpa.cpp:524`)
- `ofs << m(i,j)` uses the default stream precision. A matrix produced with `-x` and then reused with `-m` differs from the in-memory one.
- That makes the results differ between a one-step and a two-step run. The output `beta`, `se` and `z` columns have the same issue.
- Fix: set `std::setprecision(std::numeric_limits<long double>::max_digits10)`.

**8. Allele harmonisation only compares against the first file, and the second pass can't handle multi-allelic sites well** (`metacarpa.cpp:1356`)
- If file 1 has A/G, file 2 has C/T and file 3 has T/C, file 3 is not flipped to match file 2. They become two separate variants, and each one is analysed at a mask lacking the others.
- In the first pass, mismatched alleles aren't flipped or excluded. They still contribute a beta sign to the correlation count. Strand-flipped or mismatched variants then contribute spurious sign agreement or disagreement. This biases ρ, probably upward, since a random sign flip adds discordance.

**9. Smaller points**
- `int sum_ss = somme(working_weights)` truncates a `long double` to `int` (`metacarpa.cpp:767`). Fractional sample sizes lose precision, and an overflow is possible. The reported `n` is the sum of all study sizes. With overlap this overstates the effective sample size.
- AF is computed in `float` (`global_allele_frequency`, line 244). That is a 24-bit mantissa, and the `somme(vector<int>)` overload returns `float` too.
- The single-study rows (`metacarpa.cpp:858`) use `-1` sentinels, and `p_wald` is the uncorrected input p. Downstream code has to filter these. NA would be safer.
- Mixing estimators: `p_corrected` uses sample-size-weighted Stouffer, while `beta`/`se`/`p_wald` use GLS weights. They can disagree, and the output doesn't say that. This is documented, but it is a trap for users.

## Test and simulation scripts

- `test_data/run_null_sim.R` calls `--use-beta-sign`. The CHANGELOG says that flag was removed in v1.2.0, so `program_options` will reject it.
- The same script evaluates calibration on `p_wald`, not `p_corrected`. `p_corrected` is the stated primary result.
- It only simulates 2 studies with fixed AF=0.3. That never exercises the 3+ study matrix, the sub-masks, the flips, or finding 6.
- The simulation is null-only, so it measures type-I error but not power.

## Inefficiencies

1. **`meta_analyse` takes `studies_correlation correlations` by value** (`metacarpa.cpp:712`).
   - This copies both `correlations` and `count_matrix` (maps of ublas matrices of `count_data`) for every variant.
   - Both are populated after the matrix is read.
   - It is probably the biggest cost in the second pass. Take it by `const&`.
   - The other arguments (about 10 vectors of strings and doubles) are also copied by value. Use `const&` for those too.
2. **`getmat` returns by value, and `operator[]` can insert into the map** (`metacarpa.cpp:637`). Return a `const&`, and use `find`.
3. **`update_mask` iterates all masks for every variant** (`metacarpa.cpp:555`).
   - That is O(#masks × k²).
   - It looks up `count_matrix[msk.first](i,j)` through the map inside the inner loop.
   - It also tests `VERBOSE` on each cell update. Hoist the matrix reference out of the loops.
4. **`compute_correlations` copies each count matrix** (`metacarpa.cpp:619`). Use `const auto&`.
5. **`cmp_rsid` re-parses the chr:pos strings with `stoi`/`stol` on every comparison** (`metacarpa.cpp:665`).
   - `min_element` calls it about k times per variant.
   - It also throws on chromosome X, Y or MT, since `stoi("X:")` is uncaught. The sentinel `"30:1"` is a hack.
   - Parse each file's position into `(int chr, long pos)` once per line and compare the ints.
6. **Parsing uses a `stringstream` per line** (`parse_tab`) plus `stold` and `stof` on each field. Each line gets re-parsed in both passes. A manual tokenizer or `strtod` would be several times faster.
7. **The z-transform runs in 200-digit arithmetic**.
   - `zs` is a `vector<cpp_dec_float_1000>` even on the fast path.
   - `produit(zs, working_weights)` multiplies in 200 digits, and the sum is too.
   - Doing those in `long double` and switching to multiprecision only when |z| is large would be much faster.
8. **LU inversion is used where a solve would do**.
   - `InvertMatrix` builds the full inverse only to take its column sums.
   - Solving `Σw = 1` is cheaper, and the result `betase = 1/√(1ᵀΣ⁻¹1)` is simpler than the manual variance sum.
9. **Smaller costs**
   - `pow(2, j)` is used for bit masks. Use `1u << j`.
   - Masks are `unsigned short`, so more than 16 studies silently overflows. Add a check.
   - The `catastrophe` loops are O(n²) in the number of duplicates.
   - Several `catch(exception e)` blocks catch by value and slice the exception.
   - The Makefile target is named `metacapa`.

## Suggested order of fixes

1. Fix findings 1 and 6, the pseudo-counts and sub-mask accumulation, since they bias ρ directly.
2. Fix finding 3, the complement quantile, which is a one-line change.
3. Fix finding 5, the p-value fallback guards.
4. Apply the pass-by-reference changes (efficiency 1 and 2) for the biggest speed-up.
5. Fix the broken simulation script.
