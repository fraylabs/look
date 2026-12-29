# STEP import timing study

The starting point is `205d7e5`. The goal is a median below 150 ms for the STEP tessellation stage of a fresh import of a multi-turn mechanical part, with identical geometry. The source model and detailed local evidence are private. These measurements apply to one Apple M4 Pro on AC power running macOS 27.2.1 with Metal and Rust 1.100.1. They do not estimate frame rates, cached loads or other platforms.

## Method

Build each revision with `cargo build --release --locked`. For each comparison, alternate launch order across 12 pairs after one unmeasured conditioning run per input and binary. Use a fresh process and a separate empty cache per launch, with normal OS filesystem caching. Record `timings_ms.step_tessellate` and elapsed wall time through PNG output separately. The render command for each sample is

```sh
LOOK_CACHE_DIR="$(mktemp -d)" "$binary" "$model" --view iso --up-axis z --resolution 1200x1200 --output "$out" --json
```

Compare medians and interquartile ranges. Accept an improvement with disjoint quartile ranges, or at least ten paired wins and a median reduction of at least 5%. Require identical position, normal and index bytes on the target. Check the integrated release on the full model plus bracket, washer, winding ribbon and ruled strip fixtures. Budget up to three rounds of three candidates, stopping at the target or after two rounds without a win.

## Round one

The initial baseline measured 569.0 ms (561.4–573.3 ms between quartiles). Each candidate started at the same revision. All figures in the table are milliseconds.

| Approach | Commit | Paired baseline median | Candidate median | Candidate Q1–Q3 | Fresh render median |
| --- | --- | ---: | ---: | ---: | ---: |
| Screen | badcf54 | 571.6 | 267.2 | 265.3–273.5 | 291.0 |
| Batch | 86a067e | 573.8 | 285.1 | 280.5–287.8 | 308.0 |
| Grid | 743bac7 | 571.1 | 149.2 | 147.5–150.5 | 172.7 |

* Screen uses local projection to skip attempts to move an endpoint already within source uncertainty. It reduced the number of root searches, but changes when the reconciliation path runs.
* Batch evaluates proposals on a parallel snapshot and revalidates edits in source order. It needs dependency tracking and additional temporary storage.
* Grid reuses exact spline evaluations across endpoint checks, source traversal and resampling. It keeps the kernel's original tests for uniqueness, residuals and shared incidence. A miss falls back to the evaluator. It costs extra memory. A separate `/usr/bin/time -l` render recorded about 115 MiB maximum resident size compared with 71 MiB on the baseline. The cache has a process-wide limit of 16 grids of approximately 3 MiB each.

The first two alternatives preserved the test mesh but were slower than Grid. The first Grid build needed a correction to the indexed Rayon range and slice lookup before testing. No failed build contributed a timing.

## Integrated result

The campaign fast-forwarded to Grid alone. On the representative workload the median dropped from **578.8 to 148.1 ms** (74.4% less time, 3.91× speedup). It was faster in all 12 pairs. Eight of the 12 optimized runs were below 150 ms, with a range of 145.7–155.2 ms. The target was a median. Individual runs can exceed it. The campaign stopped after one round.

| STEP input | Baseline median (Q1–Q3) | Integrated median (Q1–Q3) | Fresh render median before → after |
| --- | ---: | ---: | ---: |
| Mechanical part | 578.76 (573.09–585.74) | 148.05 (146.87–150.15) | 601.08 → 170.88 |
| Bracket | 3.07 (3.01–3.11) | 3.06 (2.97–3.13) | 27.34 → 27.39 |
| Washer | 321.80 (320.64–322.98) | 321.25 (318.93–324.86) | 340.74 → 339.43 |
| Ribbon | 5.76 (5.58–5.80) | 5.73 (5.66–5.85) | 26.48 → 26.54 |
| Strip | 34.03 (33.88–34.15) | 19.70 (19.31–19.91) | 52.18 → 37.82 |

The whole-shell retry remains in place. Reusing evaluations in both passes met the objective without introducing a second implementation of shared-edge selection or changing the tessellation tolerances. A kernel change to the scan resolution could reduce reuse. When all cache slots are occupied, additional curves take the original path and timing may vary.

## Correctness checks

The test harness used `parse_step` and `compile_scene` with Z up and compared the serialized positions, normals and indices against the baseline. The integrated release and an isolated Burr 0.40.5 viewer emitted identical bytes. All four timed controls and a styled bracket also matched their baseline buffers. Headless FreeCAD and CGAL confirmed one closed, consistently oriented component without self-intersections. The original section and continuity tests passed.

Each revision ran the repository checks below. The optional external corpus census was unavailable. The GPU smoke tests ran separately in release mode.

```sh
cargo fmt --all -- --check
cargo check --locked --all-targets
cargo test --locked --all-targets
cargo test --release --test gpu_smoke -- --ignored --nocapture --test-threads=1
cargo test --locked -p truck-meshalgo --lib -- periodic seam cylinder helical helix
```

The cache tests exercise a valid grid point, misses one representable step from it, extrapolation, ordinary endpoints and agreement with the uncached junction decision. No proprietary fixture or raw benchmark artifact is included.

The integrated run passed 271 standard tests, both release GPU tests and 38 targeted kernel tests. The initial baseline passed 269 standard tests and each alternative passed 270. Commit `743bac7` contains the performance change and its tests. The remaining campaign commits record measurements and branch state.
