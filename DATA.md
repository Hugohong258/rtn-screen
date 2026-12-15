# Provenance and scope

## Measurements

Semih Ramazanoglu and Alicja Michalowska-Forsyth (2025), *Measurement Data - Statistical Analysis of Total Ionizing Dose Effects on Random Telegraph Noise in 40 nm CMOS Ring Oscillators*, TU Graz Repository, version 1. [Record and downloads](https://repository.tugraz.at/records/92dkj-78y77) · [DOI](https://doi.org/10.3217/92dkj-78y77) · [Metadata PDF](https://repository.tugraz.at/api/records/92dkj-78y77/files/Metadata.pdf/content) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The experiment and its recording protocol are described by S. Ramazanoglu, M. Apro and A. Michalowska-Forsyth in [IEEE Transactions on Nuclear Science](https://doi.org/10.1109/TNS.2025.3597682). The article describes five observations per measurement condition. This analysis treats A0 through A4 as repeat slots within a deposited folder. A suffix alone does not establish independence, absolute elapsed time between acquisitions or the identity of a trap.

The data files under `data/`, measurement-derived tables and measured waveform plots are adaptations of the TU Graz data. They retain attribution under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes by YiXiang Hong include record indexing, quality flags, deduplication, equal-time aggregation, float32 storage, screening, normalization of plotted traces and summary statistics. The original authors did not supply the algorithm's labels. Cite them when you reuse these materials. This notice concerns the data and derived measurement content. It does not grant a separate software license.

## What is included

The five deposited CHIP4 archives contain 2,895 A-series cycle-frequency CSV members in 580 folders. The analysis includes every matching A0 through A4 member, including rejected entries in the ledger. S-series files are outside this cohort. A folder key consists of a treatment, a supply voltage in mV and the oscillator directory name. The five treatment codes are `pre`, `10mrad`, `50mrad`, `100mrad` and `ann24`. The lowercase token `mrad` in keys denotes **Mrad** in the source archive names. It never means millirad here. The voltages range from 600 to 800 mV in 50 mV steps.

| Original ZIP | Bytes | MD5 listed by the repository |
|---|---:|---|
| CHIP4_0_0Mrad.zip | 2,125,342,324 | `4be94bae77f22c2655d681bab8c12cd3` |
| CHIP4_5_10Mrad.zip | 2,006,801,934 | `9a6ec5a8ac3a65258e369e7aeb531677` |
| CHIP4_6_50Mrad.zip | 2,020,492,432 | `6b1875311b9583fc1969ed4dbfb38403` |
| CHIP4_7_100Mrad.zip | 1,911,502,453 | `438ed453dcf4f3945878370a6c7e7ac2` |
| CHIP4_ANN24.zip | 1,917,666,372 | `f7b346378935f0c4df691cef6dc160f2` |

Range reads cover individual ZIP members. The listed archive MD5 values are provenance metadata. The checks performed here are member-header checks, CRC-32, uncompressed size, SHA-256 of each extracted CSV and SHA-256 of every stored little-endian float32 bin vector. We did not claim an independent whole-archive MD5 check.

- `data/sources.csv` holds the key, ZIP name and member path, local-header offset (`start`), compressed size (`deflated`), original byte count (`size`), ZIP compression method, CRC, raw SHA-256, parse status, duplicate source, number of cycles, bin duration in seconds, suspect-period count, masked-bin count, maximum residual among consistent periods and vector SHA-256. A status of `ok` here means a parseable, unique capture. Subsequent waveform eligibility is recorded in `results/screens.csv`.
- `data/A0.npz` through `data/A4.npz` store 2,887 unique vectors of 2,048 frequency bins in Hz. They represent 677,818,823 original periods. NaN marks a gap. Each capture spans its own timestamps. The median span is approximately 2.62 ms, and durations vary widely. Fixed bin counts do not imply a fixed physical bandwidth.
- Four exports at `100mrad_650_64` are empty. The sole A-series export in `100mrad_600_39` has an instrument nonfinite marker. At `pre_600_74`, A1, A2 and A3 have the exact file hash of A0. Counting these copies as repeat evidence would be misleading. One unique copy is retained.
- The deposit has 27 numeric directory IDs. Of these, 24 occur in multiple conditions and 0, 1 and 2 occur only at `pre_600`. The illustrative ID list in Metadata.pdf and the observed IDs differ. We do not silently rename directories or infer a mapping to the article's figures. [Oscillator inventory](results/oscillators.csv) reports both lists. [Sensitivity checks](results/replication.csv) use only listed IDs, only recurring IDs, and leave one observed ID out at a time.

The screened files represent a preselected chip subset. Repeated traces, oscillator IDs and voltage/dose combinations are dependent. This archive cannot identify population prevalence, a causal dose response, trap counts or error rates against human labels.

## Verify the conversion

```sh
python -m rtnscreen.dataset
python -m rtnscreen.dataset --fetch pre_600_2_A0 pre_600_2_A4 pre_600_74_A3
```

The first command is offline. The second fetches only the requested public ZIP ranges, validates the original bytes and repeats the conversion. Use `--fetch-all` only if you want to read approximately 10 GB over the network. Re-running previous results does not require any of these downloads.

## External simulation panel

Anirudh Varanasi, Robin Degraeve, Philippe Roussel and Clement Merckling (2025), [RTNinja datasets on Zenodo](https://doi.org/10.5281/zenodo.16750729), [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). See the [associated article](https://doi.org/10.1063/5.0295457). Only aggregate evaluation counts and errors appear here. No source workbook, raw waveform, per-record model output or adapted RTNinja dataset is distributed.

The optional command below retrieves the 200 original single-source workbooks from `noise30_1source.zip` (roughly 330 MB of range reads). Review the original license before downloading. The downloader validates each member against the original ZIP index. Interrupted downloads can be resumed by reusing the cache.

```sh
python -m rtnscreen.external --download --cache .external --out run
```

Each workbook contributes exactly one observation. Single-source simulations do not supply a set of confirmed negative chip measurements. The panel cannot test physical specificity.
