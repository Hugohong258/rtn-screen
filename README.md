# RTN Screen

**Find recurring two-level changes in ring-oscillator frequency traces.** The tool converts cycle timestamps to equal-time bins, masks suspect periods, estimates two levels and returns four example transitions for inspection. It runs locally on a CPU. Every packaged capture has a source hash and a recorded outcome.

[Method and scope](METHODS.md) · [Download provenance](DATA.md) · [Per-capture decisions](results/screens.csv) · [Replication checks](results/replication.csv) · [Tests](tests/)

![Two captures per oscillator, showing a recurring case and a sparse case](figures/captures.png)

The practical question is which captures merit a closer look. A repeated two-level waveform can have several physical causes. These results do not identify a trap or estimate a chip-level false-positive rate.

## Try it

The repository includes the binned public measurements. The source CSV files stay at TU Graz. Use Python 3.12 in a fresh virtual environment, run from the repository root, and install the tested dependency versions.

```sh
python -m pip install -r requirements.txt
python -m rtnscreen --example pre_600_2_A0 --plot trace.png
python -m rtnscreen --example pre_600_2_A0 --strict
python -m unittest discover -s tests
```

For this example the default result is `review`, with cuts at bins **424, 1425, 1839 and 1859**. These are four supporting locations. There may be other switches in the trace.

For your own data use a semicolon-delimited file with timestamp in seconds and instantaneous frequency in Hz, no header, one row per cycle. Alternatively provide exactly 2,048 uniformly spaced values, one per line, with `nan` for gaps.

```sh
python -m rtnscreen --cycles capture.csv --plot trace.png
python -m rtnscreen --binned equal_time.txt
```

| Output | How to use it |
|---|---|
| `review` | Inspect the fitted levels and the alternating transitions. |
| `below` | The recurrence evidence did not clear the cutoff. A large isolated change can appear separately in `separate_review_bin`. |
| `regular` | The strongest spectral line was too concentrated for the primary screen. |
| `abstain` | Input quality or coverage was insufficient. Check the reported status. |
| `rhythm_warning` | A reviewed trace has elevated spectral concentration. Check for a repeating interferer. This flag does not change the primary decision. |

## What repeated on the chip?

The five available CHIP4 archives from [TU Graz](https://doi.org/10.3217/92dkj-78y77) contain **2,895** A-series exports. Processing leaves 2,887 distinct parseable traces. Of those, 61 fail the coverage checks. The default operating point sends **386 of 2,826** eligible captures for review, plus 81 separate suggestions for isolated changes. The [ledger](data/sources.csv) retains the rejected and duplicate entries.

The most informative check uses the first capture A0 as an anchor and looks for recurrence in at least two of A2, A3 and A4. Among the 562 eligible folders, the later majority was positive in **56/78** initially flagged folders and **16/484** of the others.

| A0-positive subset | Later majority | Later majority with level gap within 20% | Expected matches after re-pairing |
|---|---:|---:|---:|
| All eligible folders | 56/78 | **52/78** | 4.39/78 |
| IDs present in several conditions | 54/76 | 50/76 | 3.63/76 |
| IDs listed in the metadata | 35/51 | 32/51 | 2.67/51 |

The comparison re-pairs each anchor with other oscillators at the same voltage and treatment while keeping their three later records together. Removing one oscillator ID at a time leaves a majority gap-match fraction of 64.4% to 71.2%. A separate A1 check finds 59 re-flags among 78 positive anchors and 56 amplitude matches. These are descriptive repeatability checks on one selected chip. [Full breakdown](results/real.json) · [All sensitivity checks](results/replication.csv)

## Error studies

Here the two operating points face the **same independent simulation panel**, after calibration. The single-source targets have adequate dwell support and gap-to-noise ratios from 3 to 8. Coverage outside this regime can be much weaker.

| Operating point | Alerts in 100,000 simulated nulls | Detected out of 10,000 simulated targets | Measured captures to inspect |
|---|---:|---:|---:|
| Default | 196 | 9,822 | 386/2,826 |
| Strict | 1 | 9,593 | 323/2,826 |

The strict cutoff has a simultaneous tolerance bound for the ten specified simulation laws. It reduces detection at the weakest gap from 1,836/2,000 to 1,619/2,000. The [mathematical guarantee](METHODS.md#4-two-separately-calibrated-operating-points), [holdout results](results/strict_panels.csv) and [measured operating points](results/operating_points.csv) expose that tradeoff.

An earlier independent [comparator study](results/benchmark.csv) used a different panel. At the default operating point, recurrence missed 166/10,000 simulated targets and raised 45/30,000 null alerts. A separately calibrated persistent-split baseline missed 2,750 targets and raised 58 alerts.

![Simulated sensitivity and amplitude-plus-timing recovery after injecting into measured records](figures/performance.png)

- **Known additions to measured traces.** At a 1% gap, 423/563 A1 backgrounds passed both amplitude and timing checks. Shifting the reference times by half a capture gave 5/563 matches. At a 0.25% gap, recovery dropped to 15/563. [Injection results](results/injection_summary.csv)
- **External single-source simulations.** On 200 [RTNinja](https://doi.org/10.5281/zenodo.16750729) workbooks, 70 were flagged and 67 met both alignment checks. On the subset with sufficient visible dwell support, 57/63 met both checks. None of the 50 records with fewer than four visible crossings reached review. [External results](results/external.csv)
- **Timing faults.** The raw-cycle stress test masked every affected bin for 11,827/12,000 edits. Detection fell from 497/500 clean positives to 406/500 with edits. Fragmentation has a cost. [Cycle stress](results/cycle_stress.csv)
- **Rhythmic interference.** On a fresh moderate-jitter panel, 969/10,000 periodic traces reached review and 968 of those raised a rhythm warning. With much stronger phase wander, 2,250/2,500 passed without a warning. A two-level interfering signal can look random. [Rhythm stress](results/rhythm.csv)

## Reproduce or review

```sh
python -m rtnscreen.dataset
python -m rtnscreen.reproduce --quick --out run/quick
python -m rtnscreen.reproduce --jobs 3 --out run/full
python -m rtnscreen.figures --out run/figures
```

Use a new output directory for each run. Quick mode rebuilds the measured-data results and injections. Full mode adds calibration, nulls, targets, stress panels and baselines. Both compare the new results with the shipped tables. The optional external study requires separately obtained files. See [DATA.md](DATA.md#external-simulation-panel) and add `--external-cache .external` to include it.

For blinded review, generate a self-contained page with a random sample of eligible records.

```sh
python -m rtnscreen.review make --capture A2 --count 60 --out run/review
python -m rtnscreen.review score --key run/review/key.csv --labels labels.csv
```

Give the reviewer only `review.html`. Keep the key separate and score after the reviewer has exported their labels. No human labels are bundled. A domain review and validation on new chips remain necessary for claims about real error rates.

## Credit

Analysis and software by **YiXiang Hong**. The underlying experimental data are by Semih Ramazanoglu and Alicja Michalowska-Forsyth, TU Graz Repository (2025), [DOI 10.3217/92dkj-78y77](https://doi.org/10.3217/92dkj-78y77), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The associated [article](https://doi.org/10.1109/TNS.2025.3597682) describes the hardware study. Data preparation and external simulation credit are detailed in [DATA.md](DATA.md).
