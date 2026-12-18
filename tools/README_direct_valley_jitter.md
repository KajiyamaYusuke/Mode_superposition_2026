# Direct valley-interval jitter (experimental)

Run all existing cases:

    python3 tools/analyze_direct_valley_jitter.py --manifest configs/jitter_batch_allRatio.csv --out-dir /tmp/direct_valley_results

Direct input and tests:

    python3 tools/analyze_direct_valley_jitter.py --case example:output/dat/airflow_vt.dat --out-dir /tmp/direct_valley_example
    python3 -m unittest discover -s tools/tests -p test_direct_valley_jitter.py -v

The output directory must not exist. Relative flow paths resolve from the repository root; the manifest path itself resolves from the working directory. Required CSV columns are case_id,flow_path; stiffness_ratio,pressure_pa are optional plot metadata. Existing manifest columns are accepted; area_path is ignored. dt_s,start_s,end_s are used when supplied in the manifest. CLI --dt, --start, --end override those values for all cases. Defaults are solver step 1e-5 s and evaluation window [0.50,1.00) s. Input is two finite columns (integer step, raw flow), with a # ... m^3/s header and constant positive step stride. A saved row every five solver steps at dt=1e-5 means 50 µs sampling. Failed cases produce three FAILED summary rows and do not stop the batch.

find_peaks(-flow, prominence=0, plateau_size=(1,None), wlen=...) measures candidates on the full input, including data outside the evaluation window. --local-window-ms defaults to 30 ms full width; the nearest odd sample window is used, with minimum three samples. Both the prominence recovery window and local P95-P5 use that temporal span. The actual span is recorded as local_window_ms. Thresholds are fixed sensitivity levels: a candidate passes when local amplitude A=P95-P5 is positive and prominence >= (5%,10%,15%) × A. These percentages measure valley clarity, rather than a downcross fraction of a Main peak. Nonzero and negative valleys are allowed; no smoothing, clipping, absolute amplitude floor, minimum spacing, period grid or event filling is applied.

An exact flat valley uses the midpoint of its first and last minimum samples (including half-sample times for even plateaus). plateau_duration_ms is last minus first sample time; a single-sample minimum has zero duration. No curve interpolation or near-equality plateau merging is used. Only midpoint times within [start,end) enter the candidate table and metrics. File endpoints cannot be confirmed as local extrema and are not invented as events. Truncated local windows, zero amplitude/prominence, and plateaus wider than the prominence window are flagged without changing the selection formula. A plateau wider than the window can have zero prominence and be missed; SciPy can also warn about that condition.

Outputs:
- summary.csv has one row per case and threshold, all three metrics, interval and term counts, sampling/window settings and errors.
- valleys.csv retains every candidate in the evaluation window, including rejected ones, prominence, local amplitude, ratio, exact plateau information, pass flags and the 10% reason.
- periods.csv retains every adjacent accepted valley interval and each local jitter contribution. All intervals, including long gaps and very short intervals, are used. Duplicate or unordered events are errors. Jitter local requires >=2 intervals; RAP >=3; PPQ5 >=5, otherwise blank.
- figures/<case_id>.png shows the full evaluation window at high resolution: red = 10% accepted, orange = 5% only, faint gray = below 5%.
- figures/jitter_vs_ratio.png compares 5/10/15% by pressure when numeric ratios exist.

This measures valley-time jitter, not contact onset, closure timing or an independently established F0. Even shallow valleys can pass if both sides recover sufficiently. Prominence suppresses small bottom ripples relative to nearby larger fluctuations, but cannot universally distinguish multiple pulses from physical within-cycle oscillations. In nearly constant regions the relative threshold can become tiny. A fixed 30 ms window may be unsuitable for very long pulses or wide flat valleys. The nominal 50 µs saved-sample spacing quantizes non-flat event times and can dominate very small jitter values. Strong sensitivity to 5/10/15% is evidence to inspect the waveform; thresholds must not be chosen case by case to lower jitter. Fixed-period 3/5% downcross jitter and direct-valley jitter use different event definitions and need not agree.

## Hysteresis comparison

The default remains --method prominence and its three CSV tables retain their original definitions. Select the added low-flow episode detector with:

    python3 tools/analyze_direct_valley_jitter.py --method hysteresis --manifest configs/jitter_batch_allRatio.csv --out-dir /tmp/hysteresis_results

--low-ratio defaults to 0.05 and --high-ratio to 0.20, with finite 0 <= low < high. Set --high-ratio 0.15 or 0.25 for separate, predeclared sensitivity runs. These are fractions, not percentages. P95 of raw flow in each case's evaluation window is U_ref; U_low and U_high are fixed multiples of it. U_ref <= 0 or nonfinite yields REF_UNUSABLE and no thresholds/events. Other read errors remain FAILED. --local-window-ms applies only to prominence.

The full raw file is scanned. The detector starts unarmed; observing flow >= U_high arms it. A subsequent flow <= U_low starts an episode, and the next flow >= U_high ends it. Intermediate oscillations are retained in that single episode. Entry and exit times use adjacent-sample linear interpolation. The episode minimum is measured from the first low sample up to recovery. An exactly continuous minimum plateau uses its midpoint; if equal minima recur in separate groups, the first minimum sample is chosen and MULTIPLE_EQUAL_MINIMA is flagged. No near-zero tolerance is introduced.

Initial low samples without preceding observed recovery are INCOMPLETE_START; unrecovered final episodes are INCOMPLETE_END. Neither is used for metrics, although both are saved. Episodes can use data before/after the evaluation window to establish state and recovery. Entry and valley event times are independently restricted to [start,end), so their counts can differ at the edges. A complete episode may have an entry outside the window and a valley inside, or vice versa. Missing duration is blank for incomplete episodes.

Hysteresis outputs summary.csv (two rows per case, event_type=valley/entry), episodes.csv (every overlapping episode, including incomplete ones and use_entry/use_valley flags), periods.csv (all adjacent intervals by event_type), and waveform figures with both thresholds and event definitions. U_ref, U_low and U_high are recorded with method=hysteresis. The prominence files and defaults are preserved in separate runs.

This adds a low-flow requirement and prevents re-counting before recovery, but an independently visible weak pulse below U_high can be merged with its neighbors. A low-flow minimum above U_low is excluded regardless of prominence. Because U_ref differs between cases, the same absolute valley flow can be accepted in one case and excluded in another. Neither detector establishes physiological closure. Valley times retain saved-sample resolution, whereas entry times use interpolated threshold crossing and may yield different jitter. Sensitivity must not be chosen to minimize jitter.
