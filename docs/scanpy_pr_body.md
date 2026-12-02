Scrublet currently explicitly centers its sparse observed/simulated count matrices before converting both to dense arrays for PCA. This materializes cells-by-genes matrices and intermediate copies even though sklearn's ARPACK PCA supports sparse input and implicit centering.

This patch keeps variance-scaled counts sparse and delegates centering to PCA. On three experimentally annotated datasets, the modified embedding stage was 2.58–6.69× faster and full-workflow peak RSS fell 21–37%. End-to-end gains were smaller (1.12–1.54×), because neighbor search is unchanged.

- [x] Tests included: existing Scrublet tests plus dense-reference and no-densification regression tests.
- [ ] Release notes not necessary: a performance release fragment is included.
- [x] LLM or coding agent used: OpenAI Codex (GPT-6), for implementation, tests and benchmark analysis.
- [ ] If one was used, I, a human, have reviewed, understood and tested every changed line.

## Design

1. In the centered pipeline, apply the existing sparse sample-variance scaling without materializing the mean-subtracted matrix.
2. Pass sparse observed and simulated matrices directly to `PCA(svd_solver="arpack")`.
3. Fit only on observed cells and transform both groups with that fit, preserving the observed mean and scale. sklearn projects sparse simulated counts directly into the low-dimensional space.
4. Retain the dense fallback for the other private PCA solver options. The uncentered TruncatedSVD path remains unchanged.

For observed mean μ and standard deviation σ, explicit `(X - μ) / σ` followed by PCA centering and implicit centering of `X / σ` are mathematically equivalent. Floating-point reduction order can differ.

No new public parameter, compiled extension, private sklearn helper, custom eigensolver or package dependency is introduced. This uses Scanpy's existing sklearn dependency (minimum 1.6).

## Controlled performance comparison

Baseline: [b9628ff](https://github.com/scverse/scanpy/commit/b9628ffdfc3b0cfb0eb80933dc00b4fcfce73ff6). The baseline and candidate differ in exactly two runtime files; the runner verifies all 126 Scanpy Python source files. Filtering, HVGs, simulation, total normalization, RNG, neighbors, scoring and thresholding use Scanpy's implementation in both cases. Standalone Scrublet, its C kernels and Annoy are **not used**.

Each dataset uses seeds 0/1/2, two fresh-process repeats per seed and variant, with alternating AB/BA order: 36 runs / 18 matched pairs. Both variants use the same Python 3.13.16 environment on a Ryzen 7 8845H, with BLAS/OpenMP/Numba and Scanpy neighbor jobs fixed to one. Count-dtype-matched warmups exercise both neighbor backends. Imports, loading, warmup and validation are outside the measured call.

Settings: simulation ratio 2, expected doublet rate 0.1, 30 PCs, centered/unit-variance PCA, `use_approx_neighbors=None`, otherwise matching Scanpy defaults. The small dataset selects sklearn; both PBMC datasets select PyNNDescent. Every pair has identical genes, cell ordering, normalized observed/simulated input hashes, simulated parents, actual backend and PCA/neighbor RNG state transitions.

Times are seconds; RSS is process MiB sampled every 5 ms. Each cell below is the median of six runs per variant. "Embedding" includes scaling/centering, PCA fit and both projections.

| Dataset (observed cells) | Embedding: baseline → patch | Full workflow: baseline → patch | Peak RSS MiB: baseline → patch |
| --- | ---: | ---: | ---: |
| J293t-dm | 0.211 → 0.082 (2.58×) | 0.370 → 0.240 (1.54×) | 705.5 → 555.1 |
| pbmc-1A-dm | 0.844 → 0.139 (6.08×) | 2.158 → 1.489 (1.45×) | 983.8 → 621.7 |
| pbmc-ch | 1.492 → 0.223 (6.69×) | 14.099 → 12.625 (1.12×) | 1408.3 → 1078.7 |

Cell counts are 500, 3,298 and 15,272 respectively. The unchanged neighbor/scoring stage still takes approximately 12 seconds on the largest input. The embedding speedup must not be presented as an end-to-end speedup.

## Numerical and experimental-label checks

All 18 matched pairs have identical assessable automatic classifications and thresholds. Both PBMC datasets also have bitwise-identical observed/simulated scores and neighbor indices across every tested seed and repeat.

For J293t-dm, seed 0 changes 2/500 observed scores, seed 1 changes 1/500, seed 2 changes none; maximum absolute score change is 0.0090144. Neighbor-set overlap is at least 99.99375%. Changed neighbor choices have at most 1.46e-13 distance difference on the baseline manifold, consistent with floating-point changes in distance ties. Classification is unchanged. The largest AUROC/AP changes are +0.000129965/+0.000002147; no ranking decrease was observed.

Accuracy relative to the published labels is unchanged: mean 92.07%, 96.44%, 86.19%. Recall is likewise unchanged: 11.11%, 2.50%, 35.51%. These figures also expose the original thresholding limitations; they do not establish universal biological validity or improved detection accuracy. Seeds/repeats are not independent biological replicates.

Public inputs are genotype-demultiplexing / Cell Hashing cohorts from [Zenodo 4062232](https://zenodo.org/records/4062232). The manifest pins ZIP member checksums and label alignment. Labels are only used after fitting/scoring; expected rate and parameters were not tuned to labels.

## Validation and reproduction

- `tests/test_scrublet.py`: **34 passed**.
- New dense-reference/no-`.toarray()` tests cover float32/float64, variance scaling on/off and modern/legacy RNG interfaces.
- ASV embedding benchmark setup, execution and output-shape smoke check passed.
- Ruff and `git diff --check` passed. Full repository / cross-platform CI remains for upstream CI.

[Detailed report and reproduction commands](https://github.com/sleepinlava/scrublet/blob/compare-scanpy-controlled/docs/scanpy_comparison.md), [per-run records, controls and differences](https://github.com/sleepinlava/scrublet/blob/compare-scanpy-controlled/docs/scanpy_comparison_results.json), [benchmark runner](https://github.com/sleepinlava/scrublet/blob/compare-scanpy-controlled/validation/compare_scanpy.py), and [pinned environment](https://github.com/sleepinlava/scrublet/blob/compare-scanpy-controlled/validation/scanpy_benchmark_requirements.txt).

The supplied ASV benchmark isolates PCA fit/projection; existing full-workflow Scrublet benchmarks continue to cover the public operation.

