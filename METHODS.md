# Method and interpretation

## What this screen decides

The input is one capture. The primary result is either **review**, **below**, **regular** or **abstain**. Review means that one uninterrupted stretch contains four well-supported alternating changes between two fitted levels. This is a morphology screen. It cannot establish the microscopic origin of a switch. A regular interferer with timing jitter, several simultaneous sources or a switching circuit can mimic the target. A negative screen can hide short dwells, rare switching or small amplitudes.

All coordinates are zero-based. A cut $i$ lies between bins $i-1$ and $i$. Intervals in the implementation are half-open. The four cuts form a witness for a score, so using them as a complete list of transitions or estimating lifetimes from them would be incorrect.

## 1. Respect the acquisition clock

Each input row has time $t_i$ in seconds and instantaneous frequency $f_i$ in Hz. Period $d_i=t_{i+1}-t_i$ has support $[t_i,t_{i+1})$. The last row closes the preceding period. Reject non-increasing clocks, malformed exports, instrument nonfinite markers and records with more than 5% invalid periods. A period is invalid if $f_i$ is nonpositive or nonfinite, or $|d_i f_i-1|>10^{-6}$.

A missed cycle can still have a perfectly consistent reciprocal frequency. Also flag $d_i$ if its ratio to an 11-period local median is at most 0.55 or at least 1.70. These flags express uncertainty. They do not assert a particular acquisition fault.

Split each record into 2,048 equal-duration bins. Within a valid period the fractional count at time $t$ is $i+(t-t_i)/d_i$. A bin frequency is the count difference divided by the bin width. Mask the entire bin if **any** part intersects a flagged interval. Nothing is interpolated across a gap. Abstain if fewer than 90% of the bins are finite or if the longest valid run has fewer than 256 bins. See [cycles.py](rtnscreen/cycles.py).

## 2. Estimate a candidate gap

Run a five-bin median filter separately within each uninterrupted span, using reflection at the ends. Sort the finite filtered values. Winsorize at index $\max(1,\lfloor n/100\rfloor)$ from each end for a one-dimensional least-squares split. For cumulative sums $S_j$, the maximizing index is

$$
\arg\max_{1\le j<n} \frac{(n S_j-jS_n)^2}{j(n-j)} .
$$

The *unclipped* medians on either side give levels $L,H$ and gap $A=H-L$. Normalize smoothed values by $u=(y-L)/A$. On the unfiltered observations $x$, let $d$ be the median of $|x_{i+1}-x_i|$ within valid runs divided by 0.9538725524. The separation is

$$
S=\frac{A}{\max\{\operatorname{median}(\min(|x-L|,|x-H|))/0.67448975,\ 0.7d,\ \epsilon\}} .
$$

A numerical floor $\epsilon$ guards constant input. Require a lower-cluster share from 6% to 94%. In spans of at least 58 bins, each state must occupy at least 64 bins in runs of ten or more bins. The state boundary for this occupancy check is $u=1/2$.

## 3. Require recurrent, localized evidence

Clip $u$ to $[-0.5,1.5]$. At candidate cut $i$, use two eight-bin mean flanks $[i-9,i-1)$ and $[i+1,i+9)$, and two outer six-bin flanks $[i-11,i-5)$ and $[i+5,i+11)$. Write $e$ for the larger absolute error of the two means from their expected levels, and $e_o$ for the corresponding outer error. For an up step the expected levels are zero then one. For a down step they are reversed. Let $d_i^*$ be the mean on $[i,i+3)$ minus the mean on $[i-3,i)$, signed in the requested direction. The local quality is

$$
q_i=\max(0,\min(1-e,\ 1.12-e_o,\ d_i^*)) .
$$

For each span, maximize the minimum quality of four alternating cuts, with at least 12 bins between neighboring cuts. The recurrence for direction $s$ and chain length $j$ is

$$
D_{1,s}(i)=q_{i,s},\qquad
D_{j,s}(i)=\min\{q_{i,s},\max_{k\le i-12}D_{j-1,1-s}(k)\}.
$$

A running maximum makes this linear in trace length for fixed $j$. The highest $D_{4,s}(i)$ across all spans gives $Q$. The score is $\min(S,8) Q^2$ when the occupancy conditions hold and zero otherwise. No cut chain can cross a masked gap.

To screen for narrow periodic lines, center the smoothed signal over valid bins, replace residual gaps by zero and evaluate a fourfold zero-padded real FFT. The line fraction is twice the largest squared magnitude over bins 17 through the last bin before the final four, divided by record length times residual energy. A fraction of 0.38 or greater gives **regular** and suppresses the recurrence and persistent-split scores. Slow periodic signals and jittered oscillations can evade this check. [Implementation](rtnscreen/screen.py)

An exploratory rhythm warning marks reviewed traces whose line fraction is at least 0.25. This level was selected using pilot simulations, then tested on new seeds. In the stress study, accumulate normal increments, standardize the resulting random walk and multiply by a phase scale in cycles before adding a linear phase. A uniform initial phase, 5 to 25 cycles of linear advance, duty fraction between 0.27 and 0.73 and a gap of six background RMS units produce a wandering square wave. The extra warning recovered 968 of 969 flagged interferers at scale 0.12 and warned on 205 of 9,822 flagged target traces in this separate trial. At scale 0.48 it missed 2,250 of 2,452 flagged interferers. The warning is diagnostic. No records are removed from the published primary results. [Code](rtnscreen/rhythm.py) · [Panel](results/rhythm.csv)

## 4. Two separately calibrated operating points

Thresholds are specific to this 2,048-bin implementation and the simulator distributions. Pilot work used early records and development simulations. The listed operating points use disjoint calibration and evaluation streams. Reported simulation rates are conditional on the constructed panels.

**Default.** For each of ten null families take the 25th largest score in 2,499 calibration traces. The final threshold is the maximum of those ten values. Alert only for a score strictly above the threshold. For a new exchangeable draw from any one calibration law, averaging over calibration sets, the probability of exceeding that family's threshold is at most $25/2500=1\%$ by the rank argument. The maximum can only reduce that probability. Ties are conservative. A single realized threshold can have a larger conditional error rate. The independent AR panel gave 33 alerts in 3,000 trials.

**Strict.** A separate set of 19,999 draws per null family gives the tenth largest value per family. Use the maximum of these and the default threshold. Under i.i.d. simulation within each family, let $p_f$ denote the conditional probability of exceeding this frozen threshold. For each law, the chance of obtaining a threshold with $p_f>0.001$ is bounded by the probability that fewer than ten draws reach the upper 0.1% tail. At a quantile atom, count all observations at the quantile or above for this calibration argument. Thus

$$
\Pr\{\max_f p_f>0.001\}\le
10\sum_{j=0}^9 {19999\choose j}(0.001)^j(0.999)^{19999-j}<0.05.
$$

The inequality is checked with integers in [strict.py](rtnscreen/strict.py). Conditional on the simultaneous bound holding, a batch of 1,000 null traces with these marginals has at most one expected alert. This is an expectation. The batch may contain several false alerts. The guarantee does not apply to new measurement populations, a per-device search across many capture lengths, or arbitrary noise. Results are in [strict_panels.csv](results/strict_panels.csv). Separately inspect [the measured-data comparison](results/operating_points.csv) before choosing a cutoff.

## 5. What was tested

| Evaluation | Endpoint | Limitation |
|---|---|---|
| Calibrated nulls | Alert fraction per simulated nuisance family | The aggregate is an equal-weight mixture chosen for this study. |
| Simulated targets | Alert, relative gap error and proximity of witness cuts to latent changes | The target is conditioned on resolvable dwell support. |
| Repeated chip acquisitions | Recurrence and agreement of relative level gaps across slots | Persistent artifacts can also repeat. |
| Injection on measured A1 backgrounds | Detection with correct amplitude and timing | Added steps are synthetic and occur after binning. |
| Raw cycle interventions | Masked edits and retained targets | A simplified timing model cannot capture every instrument fault. |
| External RTNinja panel | Agreement with single-source simulations from another group | The panel contains no physical labels or dedicated null cohort. |

**Controls.** The null families are white noise, AR(1), 1/f-like noise, a noisy random walk, drift, spikes, one step, one pulse, short bursts and a periodic square wave. The target generator averages a continuous-time alternating process with exponential dwells into bins. It requires at least six transitions with neighboring dwells of at least ten bins and latent mean occupancy from 8% to 92%. Noise is a normalized mixture of white, correlated and 1/f-like terms with occasional impulses. Gap-to-background RMS ratios 3, 4, 5, 6 and 8 are linear values before impulses. The separate stress panels are outside this definition. Seeds, all parameter ranges and the state generator are in [simulate.py](rtnscreen/simulate.py), [benchmark.py](rtnscreen/benchmark.py) and [strict.py](rtnscreen/strict.py).

**Comparisons.** The persistent-split comparator uses the fitted separation if at least four alternations occur among runs that last at least ten bins in a single span. It shares the split-balance and periodicity checks. Split separation alone and maximum normalized jump are also reported. Each comparator gets its own default calibration. The interval columns in the tables are two-sided marginal 95% Clopper–Pearson intervals for the indicated panel. No claim of simultaneous coverage is made for these descriptive columns.

**Replicates.** The gap statistic is $2(H-L)/(H+L)$ for positive frequency data. An amplitude match requires both captures to reach review and the repeat-to-anchor gap ratio to lie in $[0.8,1.2]$. A1 is reported separately. The later comparison requires eligible slots A0, A2, A3 and A4. A majority match means two or more later captures individually meet both conditions. The background expectation gives each eligible anchor the mean result over all *other* oscillator IDs within its voltage and treatment group. The entire later triple travels together. We sum these means over anchors. This is a descriptive counterfactual without a randomization or independence claim. The threshold-sensitivity and leave-one-ID-out analysis is exploratory.

**Injections.** Use the 563 A1 traces with every bin finite. One independently generated state path per key is reused at four gap sizes. Each trial adds a centered signal with a known gap proportional to the median frequency. Recovery requires review, absolute relative gap error at most 20% and at least three of four cuts within three bins of a true change. Score the same detections again with reference times circularly displaced by half the record. These are paired diagnostics. Fourier phase scrambling of the original trace preserves the power at each frequency and removes specific phase structure. A surrogate is not a known clean physical signal.

**Timing interventions.** Simulate 65,536 cycles per trace, six missing and six added timestamps, and log-period noise standard deviations of 0.02 or 0.05. The positive model changes the rate by 3.5%. A successfully masked edit has every affected time bin hidden. Decisions use the reconstructed cycles alone. Inspect [cycle_stress.csv](results/cycle_stress.csv) for losses under fragmentation.

**External data.** Average each original 50,000-sample observation and its latent source separately to 2,048 bins. The observed signal alone goes into the detector. For scoring, threshold the normalized binned latent source at 0.5. Count crossings and require at least six with both adjacent runs at least ten bins long and occupancy from 8% to 92% for the supported subset. Report the full cohort and every stratum. The gap and timing tests use the same tolerances as the injection study. See [data attribution and retrieval](DATA.md).

## 6. Review and failure modes

A separate queue marks a single large, well-supported excursion in a below-threshold record. It requires separation at least four, low share between 2.5% and 97.5%, two 30-bin flanks and step quality above 0.70. Its detections include 870 of 1,000 rare-switch simulations and 871 of 1,000 single-step controls. A human must distinguish these. They never count as primary positives.

Generate an independent review batch with [review.py](rtnscreen/review.py). Cases are sampled uniformly without replacement among eligible A2 records. Only distribute the generated HTML to a reviewer. Keep the answer key separate. The page can save and reload labels locally. It does not contain detector decisions. Unfinished and unsure cases are reported separately and omitted from binary agreement denominators. A visual decision is a reference for observable waveform morphology, not proof of a specific trap.

For a study of physical error, recruit independent reviewers blinded to scores, keep all failed acquisitions in the reporting flow, prespecify how disagreements will be adjudicated and evaluate new chips under matched measurement conditions. Recalibrate if the sampling, instrument or noise distribution changes.
