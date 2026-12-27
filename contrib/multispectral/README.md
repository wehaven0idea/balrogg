# Multispectral lossless compression experiment

Research prototype, not part of the balrogg build. `bandx.cpp` codes the bands
of a satellite image one after another and predicts each from the bands already
coded, as the FLAC model does with stereo channels.

- Regressors: 10 causal neighbours in the current band, the co-located sample
  of up to 7 coded bands, and the full 3x3 ring of the 3 most correlated ones.
  Those bands are complete, so the ring includes samples right of and below the
  current one.
- Least squares solved at every sample, with statistics decaying in both image
  directions. Six window/regressor choices, one set per local context, and a
  least-squares stack of all of them.
- Entropy coding: 24 candidate distributions mixed per binary decision.

## Results (bits per sample, lower is better)

Centre 1024x1024 crops of Landsat 8 L1TP (8 bands) and Sentinel-2 L1C (4 bands
at 10 m, 6 at 20 m). Settings were chosen on Toulouse and Amazon only; the other
three sites are held out. All bandx archives were decoded and compared.

| stack | JPEG 2000 | JPEG XL e9 | JPEG-LS | CCSDS-123 | bandx | vs CCSDS |
| --- | --- | --- | --- | --- | --- | --- |
| l8_alps | 10.673 | 10.403 | 10.356 | 9.316 | 8.771 | 5.9% |
| l8_amazon | 7.471 | 7.342 | 7.305 | 7.162 | 6.563 | 8.4% |
| l8_iowa | 9.448 | 9.099 | 8.973 | 8.488 | 7.982 | 6.0% |
| l8_sahara | 9.295 | 9.152 | 9.093 | 7.838 | 7.517 | 4.1% |
| l8_toulouse | 10.534 | 10.216 | 10.141 | 9.191 | 8.810 | 4.2% |
| s2_alps10 | 8.014 | 7.915 | 7.860 | 7.599 | 7.115 | 6.4% |
| s2_alps20 | 9.676 | 9.472 | 9.428 | 8.508 | 8.082 | 5.0% |
| s2_amazon10 | 6.967 | 6.873 | 6.824 | 6.733 | 6.301 | 6.4% |
| s2_amazon20 | 8.095 | 7.897 | 7.872 | 7.474 | 6.771 | 9.4% |
| s2_iowa10 | 9.242 | 9.010 | 8.927 | 8.490 | 8.048 | 5.2% |
| s2_iowa20 | 9.050 | 8.754 | 8.714 | 8.283 | 7.700 | 7.0% |
| s2_sahara10 | 8.381 | 8.173 | 8.118 | 7.407 | 7.003 | 5.4% |
| s2_sahara20 | 9.598 | 9.320 | 9.310 | 8.225 | 7.758 | 5.7% |
| s2_toulouse10 | 7.836 | 7.605 | 7.565 | 7.350 | 6.879 | 6.4% |
| s2_toulouse20 | 9.003 | 8.733 | 8.698 | 8.018 | 7.587 | 5.4% |
| tuning | 8.318 | 8.111 | 8.067 | 7.655 | 7.152 | 6.6% |
| HELD-OUT | 9.264 | 9.033 | 8.975 | 8.239 | 7.775 | 5.6% |
| all | 8.886 | 8.664 | 8.612 | 8.006 | 7.526 | 6.0% |

Ablation, held-out sites, 384x384 crops: full 7.843; one predictor only 7.943;
no neighbours from other bands 7.925; no other bands at all 8.781.

## Check against published rates

Bui and Le (Zenodo 10.5281/zenodo.25037743, December 2026) publish lossless
CCSDS-123 rates for 55 Sentinel-2 L2A windows from 9 regions. We fetched the same
pixels from AWS and ran bandx with the settings frozen beforehand. Means in bits
per sample:

| bands | published, adaptive arithmetic | published, standard coder | our CCSDS-123, tuned | bandx |
| --- | --- | --- | --- | --- |
| 10 m, 512x512x4 | 7.675 | 7.688 | 7.648 | 7.257 |
| 20 m, 256x256x6 | 8.166 | 8.133 | 8.104 | 7.631 |

bandx is smaller than the best CCSDS-123 figure in all 110 cases (1.4% to 11.5%),
and every one decodes exactly. At the authors' settings our CCSDS-123 differs
from their standard-coder rate by a median of 0.00015 bit; the largest
difference is 0.006.
`pubfetch.py` and `pubcmp.py` hold the procedure; they expect the unpacked archive
and the binaries in a working directory.

## Second round: information outside the image

These use the present `bandx.cpp`; everything above was measured with the version
at commit 16bcc4e. Tuned on two blocks (Nile Delta June, Tram Chim); the figures
below are for the others.

**Hidden value grid.** Sentinel-2 L2A 10 m bands use some values far more than
their neighbours (up to 98% even numbers in one band), the mark of a coarser
rounding inside the L2A processor. L1C and the 20 m bands show little or none.
Experts that learn which exact values occur bring the published 10 m benchmark to
6.873 bits per sample, against 7.562 for the best CCSDS-123 (9.1% less), over the
47 windows outside the tuning scenes. The 20 m bands reach 7.525 against 8.010
(6.1%).

**L2A from L1C.** L2A is computed from L1C. With L1C and the water-vapour and
aerosol maps already decoded, L2A needs a fraction of its own bits. Five blocks
from five scenes, 10 m and 20 m bands together, bits per sample:

| data | CCSDS-123 | bandx alone | + other resolution | + earlier dates | + L1C |
| --- | --- | --- | --- | --- | --- |
| L1C | 7.051 | 6.748 | 6.663 | 6.309 | |
| L2A | 7.723 | 7.236 | 7.153 | 6.802 | 2.483 |

Storing both products, maps included, takes 40.1% less than CCSDS-123 on each
(28% to 48% by scene), against 5.9% when bandx codes them separately.

- "Other resolution" predicts the 20 m bands from the 10 m bands.
- "Earlier dates" uses up to four earlier clear L2A images of the same place, so
  decoding needs those images first.
- Crops are 512x512 at 10 m and 256x256 at 20 m; every archive was decoded and
  compared. `bigfetch.py`, `auxfetch.py`, `scenarios.py` and `scensum.py` hold the
  procedure.
- Tried without benefit: explicit moving averages of L1C for the adjacency effect.

## Caveats

- CCSDS-123 is our own implementation of the predictor and sample-adaptive
  coder. It counts bits and has no decoder; it was checked only against the
  published rates above. The first table's column is the best of 16 settings and two band orders per stack.
- The image codecs work band by band. No learned codec was run, and the CCSDS
  test corpus was not tested.
- These are resampled Level-1 products, not raw instrument data.
- The present version is roughly 1.3 to 1.6 times slower than the one timed here.
- About 12 us per sample per core, for encoding and decoding alike.
- Floating point: an archive decodes only with the same binary on a like CPU.
- `bandx` reports sizes and checks the round trip in memory; it writes no file.

## Running

```sh
g++ -Ofast -march=native bandx.cpp -o bandx
g++ -O3 -march=native ccsds123.cpp -o ccsds123
mkdir -p work/data work/dl && python3 fetch.py work    # numpy tifffile imagecodecs
CHECK=1 ./bandx work/data/l8_iowa_8x1024x1024.raw 8x1024x1024 l8_iowa
REORD=1 ./ccsds123 work/data/l8_iowa_8x1024x1024.raw 8x1024x1024 l8_iowa
python3 base.py work/data/l8_iowa_8x1024x1024.raw
```
