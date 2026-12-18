"""Analyze 19 archived minimum-area signals using the shared direct-valley kernel."""
import argparse
import csv
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import analyze_direct_valley_jitter as direct
from plot_archive_minimum_area import load_minimum_area

ROOT = Path(__file__).resolve().parents[1]


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plot_case(path, time, area, valleys, start, end, threshold, case):
    fig, axes = plt.subplots(2, 1, figsize=(15, 7), layout='constrained')
    center = (start + end) / 2
    for ax, (left, right) in zip(axes, ((start, end), (center-.025, center+.025))):
        mask = (time >= left) & (time < right)
        ax.plot(time[mask], area[mask], lw=.7, color='0.3', label='Minimum area')
        for accepted, color, marker in ((False, '0.7', '.'), (True, 'tab:red', 'v')):
            selected = [v for v in valleys if v['accepted'] == accepted and left <= v['time_s'] < right]
            ax.scatter([v['time_s'] for v in selected], [v['area_mm2'] for v in selected],
                       color=color, marker=marker, s=16, label='Accepted' if accepted else 'Rejected', zorder=3)
        ax.set(xlim=(left, right), xlabel='Time [s]', ylabel='Minimum area [mm²]')
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    fig.suptitle(f'{case}: direct valleys, prominence >= {threshold:g}% of local P95-P5')
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=ROOT/'analysis_runs/manual_run_archive')
    parser.add_argument('--out-dir', type=Path, required=True)
    parser.add_argument('--threshold-pct', type=int, default=50, choices=range(1, 101))
    parser.add_argument('--local-window-ms', type=float, default=30)
    parser.add_argument('--start', type=float, default=.5)
    parser.add_argument('--end', type=float, default=1.)
    opt = parser.parse_args()
    if not np.isfinite([opt.start, opt.end, opt.local_window_ms]).all() or not 0 <= opt.start < opt.end or opt.local_window_ms <= 0:
        parser.error('invalid time window or local window')
    out = opt.out_dir.resolve()
    if out == opt.archive.resolve() or opt.archive.resolve() in out.parents:
        parser.error('output must be outside the source archive')
    out.mkdir(parents=True, exist_ok=False)
    figures = out/'figures'
    figures.mkdir()
    summaries, all_valleys, all_periods, terms, inputs = [], [], [], [], []
    for i in range(10, 101, 5):
        case = f'r{i//100}p{i%100:02d}_P900'
        run = opt.archive/case
        source = run/'snapshot/dat/area.dat'
        manifest = run/'snapshot/txt/manifest.txt'
        common = dict(case_id=case, stiffness_ratio=i/100, pressure_pa=900,
                      threshold_pct=opt.threshold_pct, requested_window_ms=opt.local_window_ms,
                      start_s=opt.start, end_s=opt.end)
        try:
            source_hash = digest(source)
            manifest_hash = digest(manifest)
            time, area = load_minimum_area(run)
            meta = dict(line.split(' = ', 1) for line in manifest.read_text().splitlines() if ' = ' in line)
            dt = float(meta['dt_s'])
            steps = np.rint(time/dt).astype(np.int64)
            differences = np.diff(steps)
            stride = int(differences[0])
            if stride <= 0 or not np.all(differences == stride) or not np.isfinite(area).all():
                raise ValueError('nonuniform steps or undefined minimum area; no interpolation')
            if time[0] > opt.start or time[-1]+stride*dt < opt.end-1e-12:
                raise ValueError('area does not cover the evaluation window')
            valleys, actual_window = direct.detect_valleys(time, area, opt.start, opt.end,
                                                          opt.local_window_ms, (opt.threshold_pct,))
            for v in valleys:
                v['case_id'] = case
                v['area_mm2'] = v.pop('valley_flow')
                v['accepted'] = v.pop(f'pass_{opt.threshold_pct}')
                v['reason'] = 'ACCEPTED' if v['accepted'] else 'ZERO_LOCAL_AMPLITUDE' if v['local_amplitude'] <= 0 else 'BELOW_THRESHOLD'
            selected = [v for v in valleys if v['accepted']]
            metrics, periods = direct.period_metrics([v['time_s'] for v in selected])
            summary = dict(common, status='OK' if len(periods) >= 2 else 'INSUFFICIENT_EVENTS',
                                  candidates=len(valleys), local_window_ms=actual_window,
                                  dt_s=dt, stride=stride, sampling_interval_us=dt*stride*1e6,
                                  edge_candidates=sum('LOCAL_WINDOW_TRUNCATED' in v['flags'] for v in valleys),
                                  plateau_events=sum(v['plateau_samples'] > 1 for v in selected),
                                  **metrics,
                                  **{key+'_status': 'OK' if metrics[key+'_pct'] is not None else 'INSUFFICIENT_EVENTS'
                                     for key in ('jitter', 'rap', 'ppq5')}, error='')
            for j, period in enumerate(periods):
                all_periods.append(dict(case_id=case, interval_id=j+1,
                                        start_candidate_id=selected[j]['candidate_id'], end_candidate_id=selected[j+1]['candidate_id'],
                                        start_s=selected[j]['time_s'], end_s=selected[j+1]['time_s'], interval_s=period))
            mean = float(np.mean(periods)) if len(periods) else None
            for metric, width in (('jitter', 2), ('rap', 3), ('ppq5', 5)):
                for j in range(len(periods)-width+1):
                    window = periods[j:j+width]
                    difference = abs(window[1]-window[0]) if width == 2 else abs(window[width//2]-np.mean(window))
                    terms.append(dict(case_id=case, metric=metric, term_id=j+1,
                                      first_interval_id=j+1, last_interval_id=j+width,
                                      absolute_difference_s=difference, mean_interval_s=mean,
                                      normalized_term_pct=100*difference/mean))
            plot_case(figures/f'{case}.png', time, area, valleys, opt.start, opt.end, opt.threshold_pct, case)
            if digest(source) != source_hash or digest(manifest) != manifest_hash:
                raise RuntimeError(f'source changed: {case}')
            inputs.append(dict(case_id=case, area_path=str(source.resolve()), area_sha256=source_hash,
                               manifest_sha256=manifest_hash, dt_s=dt, stride=stride, area_columns_zero_based='2..49',
                               detector_sha256=digest(Path(direct.__file__)), adapter_sha256=digest(Path(__file__)),
                               extraction_sha256=digest(ROOT/'tools/plot_archive_minimum_area.py')))
            all_valleys.extend(valleys)
            summaries.append(summary)
            print(f"{case}: events={len(selected)}, J/R/P={metrics['jitter_pct']}/{metrics['rap_pct']}/{metrics['ppq5_pct']}", flush=True)
        except (OSError, ValueError) as exc:
            summaries.append(dict(common, status='FAILED', error=str(exc)))
            print(f'{case}: FAILED {exc}', flush=True)
    for name, rows in (('summary', summaries), ('valleys', all_valleys), ('periods', all_periods),
                       ('metric_terms', terms), ('inputs', inputs)):
        write_csv(out/f'{name}.csv', rows)
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True, layout='constrained')
    for ax, key, label in zip(axes, ('jitter_pct', 'rap_pct', 'ppq5_pct'), ('Jitter local [%]', 'RAP [%]', 'PPQ5 [%]')):
        ax.plot([r['stiffness_ratio'] for r in summaries],
                [r.get(key) if r.get(key) is not None else np.nan for r in summaries], 'o-', lw=1)
        ax.set(ylabel=label)
        ax.grid(alpha=.2)
    axes[-1].set(xlabel='Stiffness ratio r', xticks=np.arange(.1, 1.01, .05))
    fig.suptitle(f'Minimum-area direct valleys: {opt.threshold_pct}%, {opt.local_window_ms:g} ms, [{opt.start:g}, {opt.end:g}) s')
    fig.savefig(figures/'metrics_vs_ratio.png', dpi=170)
    plt.close(fig)
    (out/'README.md').write_text(
        f'# Minimum-area direct-valley analysis\n\n'
        f'19 archived cases; interval [{opt.start}, {opt.end}) s; relative prominence threshold {opt.threshold_pct}%; '
        f'local full window {opt.local_window_ms} ms. Area is the finite minimum of interior DAT columns 2..49 in mm².\n\n'
        'The shared analyze_direct_valley_jitter.detect_valleys and period_metrics kernels are used. '
        'Candidates are measured on the full saved waveform, then selected by midpoint time in the half-open analysis window. '
        'Exact plateaus use their midpoint. No smoothing, spacing gate, ACF, interval deletion, splitting, or filling. '
        'All three metrics use the same accepted events and all adjacent intervals. Formula minima are 3/4/6 events for Jitter/RAP/PPQ5. '
        'Metric terms use the mean of all intervals as denominator; the reported metric is their arithmetic mean.\n\n'
        'Valleys are geometrical minimum-area events, not verified physical cycles/contact onset. '
        'Section switching, extra/missing valleys, flat minima and saved-sample timing can affect the results. '
        'Waveform figures show accepted/rejected events for the full window and a fixed 50 ms central zoom. '
        'No simulation or CPPS calculation was performed. Source data are unchanged.\n')
    failed = sum(r['status'] == 'FAILED' for r in summaries)
    print(f'Saved {len(summaries)-failed}/19 cases to {out}')
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
