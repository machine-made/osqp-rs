# Status

Version 0.0.1. The solver is ported: setup, the solve with the direct linear
system solver, infeasibility certificates, polishing, and the update, warm
start and cold start calls. The crate is not published on crates.io, and its
API can still change. This is an independent port, not a product of the OSQP
project. The C reference is frozen at OSQP 1.0.0 with QDLDL 0.1.8.

## Checked

- The reference has 395 cases and 790 output files from two gcc builds
  (`-O0` and `-O2`). The hash and repeat-run checks pass. All measured output
  fields have zero spread between the builds.
- The solver matches both builds on 724 solve comparisons (362 cases at two levels)
  and 66 setup rejections (33 cases at two levels), with 0 mismatches
  and a worst deviation of 0 ULP. The report compares 37,048 values.
- The cases reach statuses 1, 2, 3, 4, 5, 6, 7 and 9.
  Of the 26 cases with polishing on, 18 end in polish status 1,
  4 in 2, 2 in -1 and 2 in 0.
- The analytic case gives `x = 1.0000` and `y = -2.0000`. The analytic q update
  gives `x = 1.0000` and `y = -4.0000`.
- The first 260 cases and their 520 goldens keep their exact bytes.
- 48 vector and sparse kernels match on 1,576 cases. 5 QDLDL routines match on
  303 to 346 cases each. 13 CSC and KKT routines match on 336 cases each.
  9 AMD routines match on 702 to 742 cases each, with 6 typed input
  rejections. All have zero mismatches and zero ULP deviation. NaNs compare as
  a class.
- The AMD routines match the original solver run on all 398 orderings. A and its
  transpose do not always give the same C permutation. Rust matches C in both
  orientations, so the AMD properties do not claim transpose invariance.
- The QDLDL linear-system wrapper matches both builds on 486 cases and replays
  24,585 recorded calls from the original problems.
- Kernel, QDLDL, KKT, AMD and linear-system checks include corruption
  self-tests: a changed golden byte or a missing case makes the check fail.
  The coverage self-test fails when a reason is missing.
- C source coverage is 2,801 of 3,799 lines and 180 of 255 functions. The
  75 uncalled functions have reasons in `reference/coverage_gcov.json`.
- `docs/PARITY.md` lists the groups, the counts and the commands.

## Different from C on purpose

- An iterate with a NaN or an infinity is never reported as solved. C can do that.
- A repeated solve does not repeat the status of the solve before it. C can do that.

`docs/PARITY.md` gives the exact conditions.

## Not proven

- The 395 saved cases are generated problems of up to 300 variables. On 105
  problems of the public Maros-Meszaros set, 314 of 315 runs match bit for bit;
  in the last one both programs stop with error code 4. Larger problems of that
  set were not run.
- Statuses 8 and 10, the polish linear-system error, the derivative and code
  generation paths, the indirect solver and GPU algebra are outside the frozen
  build.
- Setup does not check convexity. Convergence is not proven for any problem.
- On 246 timed pairs, the median Rust / C -O2 ratios are 1.243 for setup and
  1.220 for solve. The solver has changed since that run. Peak memory after the
  change that shares the matrix patterns is at most 1.2 times the C peak on the
  315 real runs, with one reading each on another machine. See `docs/PERFORMANCE.md` for
  the method, ranges, and limits. The tests run on Linux only, and the C reference is built
  with gcc only.
