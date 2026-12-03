# Survey: base-R kernels with speed left on the table

Machine: Apple Silicon Mac, R 4.5.2 (Homebrew), OpenBLAS 0.3.31. Script:
`survey.R`; raw data `survey-1.csv`, `survey-default.csv`. Prototypes are
throwaway R rewrites (BLAS / FFT) to size the opportunity, not the final code.
"Hostile" = large column offsets (1e6) or near-duplicate rows.

| kernel | data | base (1 thr) | speedup 1 thr | speedup default | max err | hostile err |
|---|---|---:|---:|---:|---:|---:|
| cov | 20000 x 500 | 3.43 s | 18.3x | 11.6x | 1e-14 | 2e-10 (rel, near-zero entries) |
| cor | 20000 x 500 | 3.64 s | 14.9x | 10.5x | 3e-16 | 4e-16 |
| cor(x, y) | 20000 x 500/200 | 2.78 s | 14.6x | 16.9x | 3e-16 | 3e-16 |
| cor pairwise.complete | 5000 x 300, 5% NA | 0.73 s | 8.8x | 5.2x | 3e-16 | 4e-16 |
| cor spearman | 20000 x 200 | 1.01 s | 2.1x | 2.1x | 7e-18 | 7e-18 |
| dist (euclidean) | 3000 x 500 | 3.24 s | 12.6x | 17.8x | 5e-14 | **39 (broken)** |
| acf (FFT) | n = 1e6, 1000 lags | 1.31 s | 8.3x | 7.5x | 4e-14 | 4e-12 |
| filter convolution (FFT) | n = 1e6, k = 501 | 0.70 s | 5.4x | 6.6x | 1e-15 | 1e-15 |
| scale | 20000 x 500 | 0.31 s | 5.0x | 4.5x | 0 | 0 |
| cancor (qr -> bqr) | 20000 x 300/150 | 1.55 s | 1.1x | 1.7x | 3e-16 | 3e-16 |
| mahalanobis (control) | 20000 x 500 | 0.32 s | 1.1x | 1.1x | 0 | 0 |
| rowsum (control) | 20000 x 500 | 0.01 s | 0.1x | 0.2x | 1e-13 | 0 |

## Takeaways

1. **cov/cor family** is the clear first target: 10-18x, accurate even on
   hostile data (two-pass centering), and one blocked C kernel serves
   cov, cor, cor(x, y), pairwise-complete and spearman (ranks + pearson).
2. **dist** has 12-18x available but the Gram-matrix trick is unusable
   (catastrophic cancellation on near-duplicate rows). Needs a direct,
   cache-blocked, threaded difference kernel; real speedup still unknown.
3. **acf / filter** via FFT: 5-8x for long series/filters; small accuracy
   change vs base's direct sums, so needs a size cutoff like bqr's.
4. **scale**: 5x with bitwise-identical results; cheap R-level win.
5. cancor's time is mostly `qr.qy` on an n x n identity, not the QR; low priority.

## Status (2026-12-02)

All takeaways implemented: `bcor`/`bcov`/`bvar`, `bdist` (direct Gram path
with exact recomputation, plus bit-packed binary), `bacf` (FFT), `bscale`
(bit-identical), `bfilter` (direct vectorized kernel: the FFT was rejected
because it loses accuracy next to large values). Final numbers in
`RESULTS.md`.
