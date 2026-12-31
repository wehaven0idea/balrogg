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

## Raw sensor frames, for on-board use (`rawx.cpp`)

Raw push-broom frames differ from products in two ways: bands see the same
ground up to hundreds of lines apart, and every detector has its own response,
which leaves vertical stripes. Without alignment, CCSDS-123 gets almost nothing
from the other bands.

`rawx` codes samples with integer arithmetic:

- Bands are matched by a constant whole-pixel offset, read through line buffers.
- A running estimate of the step between adjacent detectors, per band, removes
  stripes from the neighbours used in the prediction.
- 38 inputs at most: 5 neighbours, and from each of 3 coded bands 6 samples and
  5 prediction errors, including samples ahead of the current position.
- Weights are solved by the encoder per 320x64 tile and sent (12 bits each,
  0.013-0.020 bit per sample in total). No sample-to-sample weight feedback.
  `MODE=2` is the alternative with two backward-adaptive NLMS filters.
- One range coder with a logistic or Gaussian table chosen by context.

Bits per sample. `*` marks scenes used for tuning. CCSDS is the best of 30
settings per scene. "aligned" gives CCSDS the same band offsets on the common
area. "Golomb" replaces the range coder with a Golomb-Rice size estimate (no
bitstream written). All rawx streams were decoded and compared, in both modes.

| frame | CCSDS-123 | rawx | rawx Golomb | rawx adaptive | CCSDS aligned | rawx aligned |
| --- | --- | --- | --- | --- | --- | --- |
| phi_1402* | 5.676 | 5.360 (-5.6%) | 5.553 (-2.2%) | 5.364 | 5.649 | 5.359 (-5.1%) |
| phi_1420 | 5.598 | 5.284 (-5.6%) | 5.399 (-3.6%) | 5.295 | 5.579 | 5.282 (-5.3%) |
| phi_1437 | 4.449 | 4.172 (-6.2%) | 4.323 (-2.8%) | 4.136 | 4.449 | 4.172 (-6.2%) |
| phi_1466 | 5.441 | 5.145 (-5.4%) | 5.342 (-1.8%) | 5.138 | 5.460 | 5.145 (-5.8%) |
| phi_1489 | 6.492 | 5.913 (-8.9%) | 6.084 (-6.3%) | 5.941 | 6.405 | 5.909 (-7.8%) |
| s2_14_10_10* | 5.138 | 4.678 (-8.9%) | 4.819 (-6.2%) | 4.747 | 5.027 | 4.646 (-7.6%) |
| s2_14_10_20* | 6.341 | 5.396 (-14.9%) | 5.535 (-12.7%) | 5.433 | 5.905 | 5.341 (-9.6%) |
| s2_5_20_10 | 3.562 | 3.349 (-6.0%) | 3.532 (-0.8%) | 3.370 | 3.383 | 3.208 (-5.2%) |
| s2_5_20_20 | 4.039 | 3.507 (-13.2%) | 3.680 (-8.9%) | 3.546 | 3.986 | 3.559 (-10.7%) |
| s2_9_30_10 | 4.624 | 4.143 (-10.4%) | 4.276 (-7.5%) | 4.195 | 4.482 | 4.131 (-7.8%) |
| s2_9_30_20 | 4.025 | 3.341 (-17.0%) | 3.514 (-12.7%) | 3.363 | 3.565 | 3.272 (-8.2%) |
| venus_142 | 3.799 | 3.048 (-19.8%) | 3.199 (-15.8%) | 3.145 | 3.461 | 3.016 (-12.9%) |
| venus_227 | 3.779 | 3.052 (-19.2%) | 3.200 (-15.3%) | 3.198 | 3.512 | 3.033 (-13.6%) |
| venus_56* | 3.545 | 2.851 (-19.6%) | 3.005 (-15.2%) | 2.932 | 3.261 | 2.832 (-13.1%) |

Means over the ten held-out frames, and cost of removing one part (`K=0`: no other
bands, `NOSH`: no alignment, `CO=0`: no stripe removal, `RS=0`: no errors of other bands):

```
HELD-OUT phi 4 ccsds 5.495 tile 5.129 -6.7% golomb -3.8% adaptive -6.7% | aligned ccsds 5.473 tile 5.127 -6.3% golomb -3.4% {'K=0': '+1.2%', 'NOSH=1': '+1.4%', 'CO=0': '+1.8%', 'RS=0': '+0.2%'}
HELD-OUT s2 4 ccsds 4.063 tile 3.585 -11.8% golomb -7.7% adaptive -10.9% | aligned ccsds 3.854 tile 3.543 -8.1% golomb -3.7% {'K=0': '+8.1%', 'NOSH=1': '+8.9%', 'CO=0': '+0.3%', 'RS=0': '+0.8%'}
HELD-OUT venus 2 ccsds 3.789 tile 3.050 -19.5% golomb -15.6% adaptive -16.3% | aligned ccsds 3.487 tile 3.025 -13.3% golomb -8.9% {'K=0': '+7.4%', 'NOSH=1': '+8.5%', 'CO=0': '+3.4%', 'RS=0': '+0.2%'}
HELD-OUT all 10 ccsds 4.581 tile 4.095 -10.6% golomb -7.1% adaptive -9.8% | aligned ccsds 4.428 tile 4.073 -8.0% golomb -4.4% {'K=0': '+4.5%', 'NOSH=1': '+5.1%', 'CO=0': '+1.5%', 'RS=0': '+0.4%'}
```

Sources (Zenodo): PhiSat-2 L0 18746355, Sentinel-2 raw (THRawS) 8367083, VENuS L0
14174195. `raw_fetch*.py`, `raw_prep.py` (crops, offsets), `raw_align.py`.

Caveats:

- Sentinel-2 raw frames were already lossy-compressed on board, then decoded, so
  they are not what a compressor on that satellite would see.
- Offsets are estimated offline by phase correlation. On board they would come
  from the instrument geometry.
- One core of a cloud CPU: about 0.7 us per sample to encode (0.26 with `SUB=8`,
  0.4% larger on one frame) and 0.07 to decode. No FPGA design was made.
- The probability tables are generated with libm at start-up; they need to be
  fixed constants before streams are exchanged between machines. There is no
  container format, and no protection against lost packets.

## CCSDS 122.0-B: open-source coders and improvements (`idcx.cpp`)

| implementation | licence | state |
| --- | --- | --- |
| [BPE.MOD](https://github.com/sptheoharis/BPE.MOD) (Univ. of Nebraska, updated by Alma Technologies) | own licence | encoder and decoder, used as baseline |
| [xbarin02/ccsds](https://github.com/xbarin02/ccsds) | MIT | its README says stages after 1 are missing |
| [ccsds122x0b2_impl](https://github.com/maxim-komlik/ccsds122x0b2_impl) | MIT | lossless only, not built here |
| [Skooogi/ccsds-122.0-B-2](https://github.com/Skooogi/ccsds-122.0-B-2) | none stated | C encoder, sizes within 0.3% of BPE.MOD on 3 bands |

BPE.MOD decoded the Skooogi stream for two of those three bands; the mismatch on
the third was not investigated. No third-party code is copied here.

`idcx` keeps the integer 9/7 wavelet and adds, all optional:

1. Stripe removal: one whole-number offset per detector and 512 lines (`DS`).
2. Band prediction in the wavelet domain: every subband from the aligned, decoded
   earlier bands (`K`, `NEI`), least-squares weights sent per 640x64 tile.
3. `ENT=1`: context-adaptive binary arithmetic coding of the bit planes instead of
   the standard's Rice and variable-length codes.
4. Lossy mode (`STOP` = lowest plane kept) with 3 extra fraction bits (`PS`), which
   avoids the rounding noise of the integer wavelet.

With `ENT=0`, steps 1-2 only produce an ordinary signed 16-bit image, because the
integer wavelet is reversible. An unmodified CCSDS 122 coder compresses it.

### Lossless, full raw frames, bits per sample

`*` = used for tuning. Percentages are against CCSDS 122 (BPE.MOD, segments of 1024
blocks; other sizes changed one test band by 0.1%). Both idcx variants were decoded and
compared on all 14 frames, the first through the unmodified BPE.MOD decoder.

| frame | CCSDS 122 | JPEG 2000 | preprocessing + CCSDS 122 | new coder, no preprocessing | both | CCSDS 123 | rawx |
| --- | --- | --- | --- | --- | --- | --- | --- |
| phi_1402* | 5.877 | 5.781 | 5.701 (-3.0%) | 5.572 (-5.2%) | 5.419 (-7.8%) | 5.676 | 5.360 |
| phi_1420 | 5.934 | 5.839 | 5.701 (-3.9%) | 5.620 (-5.3%) | 5.402 (-9.0%) | 5.598 | 5.284 |
| phi_1437 | 4.735 | 4.478 | 4.522 (-4.5%) | 4.339 (-8.4%) | 4.175 (-11.8%) | 4.449 | 4.172 |
| phi_1466 | 5.551 | 5.445 | 5.393 (-2.8%) | 5.269 (-5.1%) | 5.137 (-7.4%) | 5.441 | 5.145 |
| phi_1489 | 6.362 | 6.349 | 6.192 (-2.7%) | 6.073 (-4.5%) | 5.936 (-6.7%) | 6.492 | 5.913 |
| s2_14_10_10* | 5.293 | 5.239 | 5.105 (-3.6%) | 5.044 (-4.7%) | 4.857 (-8.2%) | 5.138 | 4.678 |
| s2_14_10_20* | 6.464 | 6.487 | 5.920 (-8.4%) | 6.218 (-3.8%) | 5.688 (-12.0%) | 6.341 | 5.396 |
| s2_5_20_10 | 3.797 | 3.607 | 3.770 (-0.7%) | 3.490 (-8.1%) | 3.471 (-8.6%) | 3.562 | 3.349 |
| s2_5_20_20 | 4.141 | 4.005 | 4.021 (-2.9%) | 3.866 (-6.6%) | 3.750 (-9.4%) | 4.039 | 3.507 |
| s2_9_30_10 | 4.931 | 4.798 | 4.661 (-5.5%) | 4.620 (-6.3%) | 4.369 (-11.4%) | 4.624 | 4.143 |
| s2_9_30_20 | 4.272 | 4.107 | 3.851 (-9.8%) | 3.951 (-7.5%) | 3.549 (-16.9%) | 4.025 | 3.341 |
| venus_142 | 3.759 | 3.552 | 3.587 (-4.6%) | 3.423 (-8.9%) | 3.291 (-12.4%) | 3.799 | 3.048 |
| venus_227 | 3.797 | 3.559 | 3.609 (-4.9%) | 3.457 (-8.9%) | 3.310 (-12.8%) | 3.779 | 3.052 |
| venus_56* | 3.570 | 3.350 | 3.412 (-4.4%) | 3.229 (-9.5%) | 3.109 (-12.9%) | 3.545 | 2.851 |
| held-out phi (4) | 5.645 | 5.528 | 5.452 (-3.4%) | 5.325 (-5.7%) | 5.162 (-8.6%) | 5.495 | 5.129 |
| held-out s2 (4) | 4.285 | 4.129 | 4.076 (-4.9%) | 3.982 (-7.1%) | 3.785 (-11.7%) | 4.063 | 3.585 |
| held-out venus (2) | 3.778 | 3.556 | 3.598 (-4.8%) | 3.440 (-8.9%) | 3.300 (-12.6%) | 3.789 | 3.050 |
| held-out all (10) | 4.728 | 4.574 | 4.531 (-4.2%) | 4.411 (-6.7%) | 4.239 (-10.3%) | 4.581 | 4.095 |

### Lossy, 640x832 crops of four held-out frames

Size at equal root-mean-square error, against the better of the standard's two
wavelets (`ccsds122_lossy.py`; standard curve interpolated):

| crop | RMSE, change | RMSE, change | RMSE, change |
| --- | --- | --- | --- |
| phi_1489 | 0.83, -9.8% | 1.76, -15.1% | 3.90, -19.1% |
| s2_5_20_20 | 0.94, -12.6% | 1.56, -21.5% | 2.67, -28.6% |
| s2_9_30_10 | 0.97, -17.1% | 2.01, -25.5% | 3.60, -34.6% |
| venus_227 | 0.94, -19.0% | 1.30, -42.6% | 1.60, -70.0% |

The entropy coder alone gives 10-14% on the first three; below about 0.3 bit per
sample the standard's fixed overhead inflates the gains.

Caveats: quality is fixed, there is no rate control, and streams cannot be cut or
lose a packet, because coder state runs through each band. Predicting from decoded bands also ties the bands together. The new coder takes
about 0.6 us per sample on one core, BPE.MOD 0.2. Preprocessing in front of a
standard coder was only tested lossless.

## Lighter and faster than CCSDS 122 (`rawl.cpp`)

Lossless only. Same frames and tuning split as above. 42 of 42 runs (14 frames, three
settings) decoded exactly; AVX-512, AVX2 and scalar builds share one stream format.

- 5 inputs from the band itself and, by default, 6 from one other band; weights are
  solved per 320x64 tile and sent. `rawx` uses up to 38 inputs from three bands.
- The encoder never waits for its own output, so prediction runs in SIMD.
- Table-driven rANS, 16 interleaved lanes, 128 contexts; tables chosen per 64 lines.
- Streaming setting: weights and tables come from the previous strip, 16-line blocks.

Bits per sample, change against CCSDS 122 (BPE.MOD):

| frame | CCSDS 122 | rawx | rawl | rawl, bands alone | rawl, streaming |
| --- | --- | --- | --- | --- | --- |
| phi_1402* | 5.877 | 5.360 | 5.434 (-7.5%) | 5.454 (-7.2%) | 5.476 (-6.8%) |
| phi_1420 | 5.934 | 5.284 | 5.329 (-10.2%) | 5.361 (-9.7%) | 5.375 (-9.4%) |
| phi_1437 | 4.735 | 4.172 | 4.162 (-12.1%) | 4.150 (-12.3%) | 4.165 (-12.0%) |
| phi_1466 | 5.551 | 5.145 | 5.120 (-7.8%) | 5.116 (-7.8%) | 5.135 (-7.5%) |
| phi_1489 | 6.362 | 5.913 | 6.034 (-5.2%) | 6.068 (-4.6%) | 6.107 (-4.0%) |
| s2_14_10_10* | 5.293 | 4.678 | 4.775 (-9.8%) | 4.979 (-5.9%) | 4.999 (-5.5%) |
| s2_14_10_20* | 6.464 | 5.396 | 5.479 (-15.2%) | 6.165 (-4.6%) | 6.200 (-4.1%) |
| s2_5_20_10 | 3.797 | 3.349 | 3.374 (-11.1%) | 3.404 (-10.3%) | 3.423 (-9.8%) |
| s2_5_20_20 | 4.141 | 3.507 | 3.542 (-14.5%) | 3.758 (-9.3%) | 3.795 (-8.4%) |
| s2_9_30_10 | 4.931 | 4.143 | 4.206 (-14.7%) | 4.510 (-8.5%) | 4.532 (-8.1%) |
| s2_9_30_20 | 4.272 | 3.341 | 3.398 (-20.5%) | 3.860 (-9.6%) | 3.899 (-8.7%) |
| venus_142 | 3.759 | 3.048 | 3.284 (-12.6%) | 3.295 (-12.3%) | 3.327 (-11.5%) |
| venus_227 | 3.797 | 3.052 | 3.278 (-13.7%) | 3.293 (-13.3%) | 3.316 (-12.7%) |
| venus_56* | 3.570 | 2.851 | 3.056 (-14.4%) | 3.067 (-14.1%) | 3.094 (-13.3%) |
| held-out phi | 5.646 | 5.128 | 5.161 (-8.6%) | 5.174 (-8.4%) | 5.196 (-8.0%) |
| held-out s2 | 4.285 | 3.585 | 3.630 (-15.3%) | 3.883 (-9.4%) | 3.912 (-8.7%) |
| held-out venus | 3.778 | 3.050 | 3.281 (-13.1%) | 3.294 (-12.8%) | 3.321 (-12.1%) |
| held-out all | 4.728 | 4.095 | 4.173 (-11.7%) | 4.281 (-9.4%) | 4.307 (-8.9%) |
| held-out without phi_1489, venus_227 | 4.640 | 3.999 | 4.052 (-12.7%) | 4.182 (-9.9%) | 4.206 (-9.3%) |

`phi_1489` and `venus_227` are not clean held-out frames for `rawl`: they were looked
at while fixing how large errors are coded and adding one input. The last row leaves
them out.

Speed, one 2.1 GHz Xeon core, CPU time of the whole process, best of 3, million
samples/s (encode / decode). CCSDS 122 is timed on every third band:

| build | Sentinel-2, 4 bands | VENuS, 12 bands |
| --- | --- | --- |
| BPE.MOD, -O2, no vectorizing | 6.5 / 7.3 | 7.3 / 8.1 |
| BPE.MOD, -O3 -march=native | 7.2 / 7.2 | 9.0 / 9.1 |
| rawl scalar, -O2, no vectorizing | 34.9 / 29.1 | 30.8 / 31.0 |
| rawl AVX2 | 44.2 / 32.0 | 50.2 / 34.6 |
| rawl AVX-512 | 80.4 / 34.8 | 66.0 / 31.7 |
| rawl AVX-512, bands alone | 94.7 / 34.2 | 103.4 / 41.4 |

Instructions per sample to encode (callgrind, scalar builds, one small Sentinel-2
crop): BPE.MOD 1000, `rawl` 407, bands alone 289.

Caveats:

- BPE.MOD is a reference-style program, not a tuned one. A vectorized CCSDS 122
  encoder (maxim-komlik's) exists and was not built or timed.
- On an FPGA, "lighter" is not shown. CCSDS 122 needs almost no multiplications; `rawl`
  needs about 11 per sample to predict, plus the sampled weight fit, which uses floating
  point in the encoder.
- The prototype holds whole frames in memory. Calculated need for a line-buffered
  version: 4-8 MB with band prediction, roughly 0.2 MB per band when streaming.
- No packet-loss protection, no lossy mode, no rate control.

## FPGA core for the Zynq-7020 (`rawz/`)

`rawl` reworked for hardware: every band on its own, integer pixel path, one sample
per clock, lossless. Verilog core, bit-exact C++ model with decoder, simulation
testbench. The ARM side solves the prediction weights (`rawz_fit.h`).

- Prediction: 5 weights per 512x64 tile, detector steps tracked per column.
- Code: fixed Huffman-style tables (16 scales x 4 phases), scale chosen from the
  neighbouring errors. This replaces rANS, which needs large reversal buffers.
- Statistics: one in 37 samples, one multiplier. Strip k sets the weights of strip k+2,
  so software has a whole strip (64 lines) to answer; the core waits if it is late.
- Each 64-line strip is a packet carrying its own parameters. Detector steps restart
  every 16 strips, so a lost packet costs at most the rest of that group (1024 lines).
  Restarting every strip costs 0 to 1.5% on the tuning crops. The software decoder has
  no loss recovery yet.

Verification (Verilator): output identical to the model, and decoded exactly, on all 14
full frames (each at one sample per clock) and on 8 synthetic cases (noise, extremes,
constant, 1 line, 33 to 4096 samples wide), also with random stalls and three frames in
a row. The testbench runs the real software side in the loop.

Open tools (yosys, nextpnr-xilinx), XC7Z020-1:

| | up to 4 bands, 16K samples per line group | up to 16 bands, 32K |
| --- | --- | --- |
| LUTs, estimated from cells, including LUT memory | about 2,200 (4%) | about 2,500 (5%) |
| flip-flops | 2,030 (2%) | 2,050 (2%) |
| DSP48 | 6 (3%) | 6 (3%) |
| 36 Kb block RAM | 28 (20%) | 58 (41%) |
| clock, multipliers built from LUTs | 110-130 MHz | not run |
| clock, multipliers left out | 148-161 MHz | 161 MHz |

A line group is one line of every band: bands x width must fit in 16K or 32K samples.

| frame | CCSDS 122 | rawl streaming | rawz |
| --- | --- | --- | --- |
| phi_1402* | 5.877 | 5.476 (-6.8%) | 5.533 (-5.8%) |
| phi_1420 | 5.934 | 5.375 (-9.4%) | 5.435 (-8.4%) |
| phi_1437 | 4.735 | 4.165 (-12.0%) | 4.212 (-11.1%) |
| phi_1466 | 5.551 | 5.135 (-7.5%) | 5.301 (-4.5%) |
| phi_1489 | 6.362 | 6.107 (-4.0%) | 6.207 (-2.4%) |
| s2_14_10_10* | 5.293 | 4.999 (-5.6%) | 5.057 (-4.5%) |
| s2_14_10_20* | 6.464 | 6.200 (-4.1%) | 6.274 (-2.9%) |
| s2_5_20_10 | 3.797 | 3.423 (-9.8%) | 3.485 (-8.2%) |
| s2_5_20_20 | 4.141 | 3.795 (-8.4%) | 3.857 (-6.8%) |
| s2_9_30_10 | 4.931 | 4.532 (-8.1%) | 4.578 (-7.2%) |
| s2_9_30_20 | 4.272 | 3.899 (-8.7%) | 3.932 (-8.0%) |
| venus_142 | 3.759 | 3.327 (-11.5%) | 3.419 (-9.1%) |
| venus_227 | 3.797 | 3.316 (-12.7%) | 3.416 (-10.0%) |
| venus_56* | 3.570 | 3.094 (-13.3%) | 3.189 (-10.7%) |
| held-out phi | 5.646 | 5.196 (-8.0%) | 5.289 (-6.3%) |
| held-out s2 | 4.285 | 3.912 (-8.7%) | 3.963 (-7.5%) |
| held-out venus | 3.778 | 3.321 (-12.1%) | 3.417 (-9.6%) |
| held-out all | 4.728 | 4.307 (-8.9%) | 4.384 (-7.3%) |

`*` = tuning frame; `phi_1489` and `venus_227` are not clean, see `rawl` above.

Caveats:

- Never run on a board. nextpnr-xilinx cannot place registered DSP48 blocks, so the
  complete design with DSPs has no timing result; the two clock rows bracket it only
  loosely, vary by seed, and that tool's timing data is unofficial. Vivado is needed.
- The testbench runs the ARM code on a PC; its time on a Zynq is not measured. AXI
  wrappers and DMA are not included.
- No upset protection: no ECC on the line memory, no scrubbing.
- No power figure. No lossy mode or rate control.

`rawz/build.sh` has the model, simulation, synthesis and place-and-route commands.

## Against general-purpose codecs (`general_codecs.py`)

Ten frames not used for tuning, central 960-1024 lines, all bands, bits per sample. JPEG XL and JPEG-LS
come from the `imagecodecs` package and code each band alone. Everything decoded exactly
except CCSDS 122, whose output was not decoded in this run.

| codec | phi (4) | s2 (4) | venus (2) | all | encode, Msamples/s, one core |
| --- | --- | --- | --- | --- | --- |
| rawx | 5.135 | 3.565 | 3.097 | 4.099 | 3 |
| rawl | 5.164 | 3.601 | 3.269 | 4.160 | 66-80 (AVX-512) |
| rawl, bands alone | 5.176 | 3.834 | 3.284 | 4.261 | 95-103 (AVX-512) |
| rawz | 5.312 | 3.921 | 3.395 | 4.372 | FPGA core |
| JPEG XL, effort 7 | 5.441 | 3.898 | 3.283 | 4.392 | 2-3 |
| JPEG XL, effort 3 | 5.437 | 3.942 | 3.370 | 4.425 | 14-17 |
| JPEG-LS | 5.441 | 4.089 | 3.638 | 4.540 | 37-51 |
| CCSDS 122 (BPE.MOD) | 5.637 | 4.244 | 3.753 | 4.703 | 7-9 |

JPEG speeds were measured with four processes running at once, the others alone, so
they are only roughly comparable. JPEG XL effort 9 was tried on the four small tuning
crops: 0.8% smaller than effort 7 on one, 0.3 to 1.2% larger on three.

## Rounding to the sensor noise (`nearq.py`): not lossless

Is there hidden structure left in the lossless residual? A check of five frames (unused or
uneven codes, periodic patterns, correlation between bands read at the same instant) found
no sizeable structure common to them. On phi, lossless `rawl` needs 5.16 bits per sample and the
estimated noise alone needs 4.50, so at most about 13% is left there without loss.

`nearq.py` rounds counts before an unchanged `rawl` or `rawz`. The step follows the noise:
`s1` = one noise standard deviation, `s2` = two, `m1` = flat error of at most 1 count.
Held-out frames, bits per sample (JPEG-LS uses its own near-lossless mode for `m1`):

| | phi (4) | s2 (4) | venus (2) | all | added noise phi / s2 / venus |
| --- | --- | --- | --- | --- | --- |
| rawl lossless | 5.161 | 3.630 | 3.281 | 4.173 | 0 |
| rawl `s1` | 2.857 | 3.365 | 3.077 | 3.104 | 3.8 / 1.8 / 1.1% |
| rawl `s2` | 1.973 | 2.516 | 2.452 | 2.286 | 14.7 / 13.8 / 11.9% |
| rawl `m1` | 3.634 | 2.190 | 1.971 | 2.724 | 1.4 / 25.8 / 45.1% |
| rawz lossless | 5.289 | 3.963 | 3.417 | 4.384 | 0 |
| rawz `s1` | 3.003 | 3.691 | 3.210 | 3.320 | as rawl |
| rawz `s2` | 2.145 | 2.840 | 2.589 | 2.512 | as rawl |
| JPEG-LS `m1` | 3.955 | 2.635 | 2.161 | 3.068 | |
| JPEG-LS after `s1` | 3.241 | 3.872 | 3.458 | 3.537 | as rawl |

All 14 frames were rounded, coded, decoded exactly and restored within the expected error.
Tables cost at most 0.016 bits per sample, not included above.

Caveats:

- The noise model (variance proportional to signal) is estimated from the images, taking the
  lowest value over all frames of a sensor, held-out ones included. No dark or flat-field data
  was available. If it is too high, the real added noise is larger than shown.
- `m1` is unsafe on dim bands. On VENuS the error is as large as the noise and does not average
  out: the mean of 16x16 blocks is off by 3 to 4 times its own noise. `s2` there is off by
  about 1.2 times, `s1` by 0.2.
- Effect on real products (indices, classification, calibration) was not tested.
- The rounding stage is Python and not in the Verilog core.

## Radiometric effect on Sentinel-2 (`s2_radiometry.py`, `s2_radiometry_frames.py`)

First layer only, noise steps taken from ESA's measured SNR instead of the images. SNR at
Lref, simulated exactly for Gaussian noise and a 12-bit converter:

| band | required | measured noise, lossless | step 1 sigma | step 2 sigma |
| --- | --- | --- | --- | --- |
| B1 | 129 | 1185 | 1185 | 1185 |
| B2 | 154 | 204 | 193 | 187 |
| B3 | 168 | 233 | 224 | 200 |
| B4 | 142 | 216 | 206 | 178 |
| B5 | 117 | 239 | 233 | 199 |
| B6 | 89 | 217 | 208 | 190 |
| B7 | 105 | 222 | 214 | 210 |
| B8 | 174 | 220 | 212 | 186 |
| B8A | 72 | 158 | 154 | 135 |
| B9 | 114 | 153 | 153 | 153 |
| B10 | 50 | 369 | 369 | 323 |
| B11 | 100 | 151 | 151 | 150 |
| B12 | 100 | 202 | 202 | 226 |

Lossless values are below ESA's figures where rounding to whole counts matters (B1, B9).
At 1 sigma, B1, B9 and B12 are not rounded at Lref: their noise is under one count.

On the six raw frames (B2-B8A), step 1 sigma: added noise at most 3.6%, means of 100x100
pixel blocks off by at most 0.023% (99th percentile), detector columns by at most 0.024%,
error at most 1.5 counts. `rawl` average 3.830 bits per sample against 4.129 lossless (-7%);
step 2 sigma gives 2.945 (-29%) with 13-15% more noise and block means within 0.09%.

Caveats: ESA values were read from search extracts, not the reports. The metadata noise model
(ALPHA, BETA) implies B2 SNR near 100, below the requirement, so it was not used. A noise
model two times too high turns step 1 sigma into step 2 sigma. L1C, L2A, SWIR frames and
products were not tested.

## Noise-scaled rounding against fixed-rate CCSDS 122 (`lossy_vs_ccsds122.py`)

Sentinel-2 uses MRCPB, a lossy wavelet and bit-plane coder at about 4 to 5 bits per sample.
Fixed-rate CCSDS 122 (BPE.MOD, 9/7 float wavelet, detector columns evened out first) is the
nearest open stand-in, not the same coder. Central 1024 lines of the four held-out phi frames.
Error is RMS error over sensor noise.

| frame | rawl step 1 sigma: bits, error, added noise | CCSDS 122 at 4 bits: bits, error, added noise | CCSDS 122 bits for the rawl error |
| --- | --- | --- | --- |
| phi_1420 | 3.037, 0.286, 4.0% | 4.000, 0.242, 2.9% | 3.75 |
| phi_1437 | 2.392, 0.277, 3.8% | 4.000, 0.143, 1.0% | 2.95 |
| phi_1466 (one band dead) | 2.721, 0.268, 3.5% | 3.524, 0.204, 2.1% | 3.19 |
| phi_1489 | 3.316, 0.277, 3.8% | 4.000, 0.286, 4.0% | just over 4 |

- At equal error `rawl` is 15 to 19% smaller (three frames; the fourth is out of range, about 17%).
  At step 2 sigma it is 13 to 23% smaller.
- Largest error: 0.5 sigma for `rawl` by design, 0.8 to 2.6 sigma for CCSDS 122 at 4 bits.
- Means of 100x100 blocks: both within 0.01%, CCSDS 122 at 4 bits slightly closer on three frames.
- The integer 9/7 wavelet and skipping the column step were both worse.
- Fixed rate gives a predictable size; `rawl` varies by frame.
- BPE.MOD built with -O3 -march=native crashed on decode here; its normal build was used.

`wavelet_trace.py` compares diagonal with axial high-frequency noise in smooth blocks. phi and
venus are mostly 0.8 to 1.0, the Sentinel-2 frames 0.2 to 0.9: consistent with earlier lossy
wavelet coding on Sentinel-2 and no sign of it on phi. It is an indication, not proof.
