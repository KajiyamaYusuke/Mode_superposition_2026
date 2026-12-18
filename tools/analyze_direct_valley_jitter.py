#!/usr/bin/env python3
"""Direct valley-interval jitter, without a period grid or peak pairing."""
import argparse
import csv
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]
THRESHOLDS = (5, 10, 15)


def read_flow(path, dt):
    """Read solver step and raw m³/s flow; require a uniform saved-step stride."""
    path = Path(path)
    with path.open(encoding='utf-8') as stream:
        header = ''.join(line for line in stream if line.lstrip().startswith('#'))
    if 'm^3/s' not in header:
        raise ValueError('flow header must declare m^3/s')
    data = np.loadtxt(path, comments='#', ndmin=2)
    if len(data) < 3 or data.shape[1] != 2 or not np.isfinite(data).all():
        raise ValueError('expected at least three finite two-column samples')
    steps = data[:, 0]
    stride = np.diff(steps)
    if np.any(steps < 0) or np.any(steps != np.rint(steps)) or np.any(stride <= 0) or np.any(stride != stride[0]):
        raise ValueError('steps must be nonnegative integers with a constant positive stride')
    return steps * dt, data[:, 1], int(stride[0])


def detect_valleys(time, flow, start, end, window_ms, thresholds=THRESHOLDS):
    """Measure raw valleys and apply relative prominence thresholds (default 5/10/15%)."""
    spacing = time[1] - time[0]
    # Odd sample count; (wlen - 1) * spacing is the full temporal span.
    half_samples = max(1, int(math.floor(window_ms / 1000 / spacing / 2 + .5)))
    wlen = 2 * half_samples + 1
    half_window = half_samples * spacing
    indices, props = find_peaks(-flow, prominence=0, plateau_size=(1, None), wlen=wlen)
    valleys = []
    for j, index in enumerate(indices):
        left_edge, right_edge = props['left_edges'][j], props['right_edges'][j]
        event_time = float((time[left_edge] + time[right_edge]) / 2)
        if not start <= event_time < end:
            continue
        left = np.searchsorted(time, event_time - half_window, side='left')
        right = np.searchsorted(time, event_time + half_window, side='right')
        local = flow[left:right]
        amplitude = float(np.percentile(local, 95) - np.percentile(local, 5))
        prominence = float(props['prominences'][j])
        flags = []
        if event_time - half_window < time[0] or event_time + half_window > time[-1]:
            flags.append('LOCAL_WINDOW_TRUNCATED')
        if props['plateau_sizes'][j] >= wlen:
            flags.append('PLATEAU_WIDER_THAN_WINDOW')
        if amplitude <= 0:
            flags.append('ZERO_LOCAL_AMPLITUDE')
        if prominence == 0:
            flags.append('ZERO_PROMINENCE')
        row = dict(candidate_id=len(valleys)+1, sample_index=int(index), time_s=event_time,
                   valley_flow=float(flow[index]), prominence=prominence, local_amplitude=amplitude,
                   prominence_ratio=prominence/amplitude if amplitude > 0 else None,
                   plateau_samples=int(props['plateau_sizes'][j]),
                   plateau_duration_ms=float((time[right_edge]-time[left_edge])*1000),
                   plateau_start_s=float(time[left_edge]), plateau_end_s=float(time[right_edge]),
                   left_base_s=float(time[props['left_bases'][j]]), right_base_s=float(time[props['right_bases'][j]]),
                   flags=';'.join(flags))
        for pct in thresholds:
            row[f'pass_{pct}'] = bool(amplitude > 0 and prominence >= pct/100 * amplitude)
        if 10 in thresholds:
            row['reason_10'] = 'ACCEPTED' if row['pass_10'] else 'ZERO_LOCAL_AMPLITUDE' if amplitude <= 0 else 'BELOW_10PCT'
        valleys.append(row)
    return valleys, 2*half_window*1000


def period_metrics(events):
    """Use every adjacent interval; duplicate or unordered event times are errors."""
    events = np.asarray(events, dtype=float)
    if events.ndim != 1 or not np.isfinite(events).all() or np.any(np.diff(events) <= 0):
        raise ValueError('event times must be finite and strictly increasing')
    periods = np.diff(events)
    n = len(periods)
    mean = float(np.mean(periods)) if n else None
    result = dict(events=len(events), intervals=n, jitter_terms=max(0,n-1), rap_terms=max(0,n-2),
                  ppq5_terms=max(0,n-4), jitter_pct=None, rap_pct=None, ppq5_pct=None,
                  mean_interval_ms=1000*mean if n else None,
                  min_interval_ms=float(1000*np.min(periods)) if n else None,
                  max_interval_ms=float(1000*np.max(periods)) if n else None)
    if n >= 2:
        result['jitter_pct'] = float(100*np.mean(np.abs(np.diff(periods)))/mean)
    if n >= 3:
        result['rap_pct'] = float(100*np.mean(np.abs(periods[1:-1]-np.convolve(periods, np.ones(3)/3, 'valid')))/mean)
    if n >= 5:
        result['ppq5_pct'] = float(100*np.mean(np.abs(periods[2:-2]-np.convolve(periods, np.ones(5)/5, 'valid')))/mean)
    return result, periods


def detect_hysteresis_episodes(time, flow, low, high):
    """Scan raw samples: arm at high, enter at low, finish only on recovery to high."""
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError('hysteresis requires finite low < high')
    episodes = []

    def save(begin, stop, entry, exit_time, status):
        # Each sample belongs to at most one episode; minima need no peak detector.
        segment = flow[begin:stop]
        minima = begin + np.flatnonzero(segment == np.min(segment))
        separated = bool(np.any(np.diff(minima) > 1))
        first_end = next((i for i, gap in enumerate(np.diff(minima)) if gap > 1), len(minima)-1)
        valley = float(time[minima[0]]) if separated else float((time[minima[0]] + time[minima[-1]])/2)
        episodes.append(dict(episode_id=len(episodes)+1, entry_sample_index=begin,
                             exit_sample_index=stop if stop < len(time) else None,
                             entry_time_s=entry, valley_time_s=valley, exit_time_s=exit_time,
                             min_flow=float(flow[minima[0]]), plateau_samples=first_end+1,
                             duration_ms=1000*(exit_time-entry) if entry is not None and exit_time is not None else None,
                             status=status, flags='MULTIPLE_EQUAL_MINIMA' if separated else ''))

    def crossing(i, level):
        return float(time[i-1] + (time[i]-time[i-1])*(level-flow[i-1])/(flow[i]-flow[i-1]))

    state, begin, entry = 'UNARMED', None, None
    for i, value in enumerate(flow):
        if state == 'UNARMED':
            if value >= high:
                if begin is not None:
                    save(begin, i, None, crossing(i, high), 'INCOMPLETE_START')
                state, begin = 'ARMED', None
            elif value <= low and begin is None:
                begin = i
        elif state == 'ARMED':
            if value <= low:
                begin, entry, state = i, crossing(i, low), 'LOW'
        elif value >= high:
            save(begin, i, entry, crossing(i, high), 'COMPLETE')
            state, begin, entry = 'ARMED', None, None
    if begin is not None:
        status = 'INCOMPLETE_END' if state == 'LOW' else 'INCOMPLETE_START;INCOMPLETE_END'
        save(begin, len(time), entry, None, status)
    return episodes


def plot_hysteresis_case(path, time, flow, episodes, start, end, low, high):
    """Show raw flow, fixed thresholds and the two event definitions."""
    fig, ax = plt.subplots(figsize=(20, 5))
    mask = (time >= start) & (time < end)
    ax.plot(time[mask], flow[mask], color='0.25', lw=.7, label='raw flow')
    if low is not None:
        ax.axhline(low, color='tab:orange', lw=.8, label='low')
        ax.axhline(high, color='tab:green', lw=.8, label='high')
    for kind, color, marker in [('entry', 'tab:blue', 'x'), ('valley', 'tab:red', 'v')]:
        ts = [e[f'{kind}_time_s'] for e in episodes if e[f'use_{kind}']]
        ax.scatter(ts, np.interp(ts, time, flow), color=color, marker=marker, s=18, label=kind, zorder=3)
    ax.set(xlim=(start,end), xlabel='Time [s]', ylabel='Airflow [m³/s]', title=path.stem + ': hysteresis')
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(path, dpi=240); plt.close(fig)


def analyze_hysteresis(case, opt, figures, time, flow, stride, dt, start, end, plotter=None):
    """Use case P95 thresholds; keep entry and valley window membership independent."""
    samples = flow[(time >= start) & (time < end)]
    reference = float(np.percentile(samples, 95)) if len(samples) else float('nan')
    usable = math.isfinite(reference) and reference > 0
    low, high = (reference*opt.low_ratio, reference*opt.high_ratio) if usable else (None, None)
    episodes = detect_hysteresis_episodes(time, flow, low, high) if usable else []
    # Preserve episodes crossing evaluation edges, including incomplete diagnostics.
    episodes = [e for e in episodes if (e['entry_time_s'] if e['entry_time_s'] is not None else time[e['entry_sample_index']]) < end and
                (e['exit_time_s'] is None or e['exit_time_s'] >= start)]
    for e in episodes:
        e.update(case_id=case['case_id'], method='hysteresis', U_ref=reference, U_low=low, U_high=high)
        for kind in ('valley', 'entry'):
            t = e[f'{kind}_time_s']
            e[f'use_{kind}'] = e['status'] == 'COMPLETE' and t is not None and start <= t < end
        e['min_flow_ratio'] = e['min_flow']/reference
    summaries, intervals = [], []
    for kind in ('valley', 'entry'):
        selected = [e for e in episodes if e[f'use_{kind}']]
        metrics, periods = period_metrics([e[f'{kind}_time_s'] for e in selected])
        status = ('OK' if len(periods) >= 2 else 'INSUFFICIENT_EVENTS') if usable else 'REF_UNUSABLE'
        summaries.append(dict(case_id=case['case_id'], stiffness_ratio=case.get('stiffness_ratio',''), pressure_pa=case.get('pressure_pa',''),
                              method='hysteresis', event_type=kind, status=status, U_ref=reference, U_low=low, U_high=high,
                              low_ratio=opt.low_ratio, high_ratio=opt.high_ratio, episodes=len(episodes),
                              incomplete_start=sum('INCOMPLETE_START' in e['status'] for e in episodes),
                              incomplete_end=sum('INCOMPLETE_END' in e['status'] for e in episodes),
                              multiple_equal_minima=sum(bool(e['flags']) for e in episodes),
                              sampling_interval_us=stride*dt*1e6, stride=stride, dt_s=dt, start_s=start, end_s=end,
                              error='' if usable else 'P95 flow is not finite and positive', **metrics))
        for i, period in enumerate(periods):
            intervals.append(dict(case_id=case['case_id'], method='hysteresis', event_type=kind, interval_id=i+1,
                                  start_episode_id=selected[i]['episode_id'], end_episode_id=selected[i+1]['episode_id'],
                                  start_s=selected[i][f'{kind}_time_s'], end_s=selected[i+1][f'{kind}_time_s'], interval_s=float(period),
                                  jitter_contribution_pct=float(100*abs(periods[i+1]-period)/np.mean(periods)) if i+1 < len(periods) else None))
    (plotter or plot_hysteresis_case)(figures/f"{case['case_id']}.png", time, flow, episodes, start, end, low, high)
    return summaries, episodes, intervals


def plot_case(path, time, flow, valleys, start, end):
    """Show the entire window, baseline valleys, 5%-only valleys and rejected valleys."""
    fig, ax = plt.subplots(figsize=(20, 5))
    mask = (time >= start) & (time < end)
    ax.plot(time[mask], flow[mask], color='0.25', lw=.7, label='raw flow')
    groups = [('10% accepted', lambda v: v['pass_10'], 'tab:red', 'v', 18),
              ('5% only', lambda v: v['pass_5'] and not v['pass_10'], 'tab:orange', 'x', 16),
              ('below 5%', lambda v: not v['pass_5'], '0.75', '.', 5)]
    for label, select, color, marker, size in groups:
        selected = [v for v in valleys if select(v)]
        ax.scatter([v['time_s'] for v in selected], [v['valley_flow'] for v in selected],
                   c=color, marker=marker, s=size, label=label, zorder=3)
    ax.set(xlim=(start,end), xlabel='Time [s]', ylabel='Airflow [m³/s]', title=path.stem + ': direct valley events')
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(path, dpi=240); plt.close(fig)


def analyze_case(case, opt, figures):
    """Read one case, detect its valleys once and compute each sensitivity result."""
    dt = opt.dt if opt.dt is not None else float(case.get('dt_s') or 1e-5)
    start = opt.start if opt.start is not None else float(case.get('start_s') or .50)
    end = opt.end if opt.end is not None else float(case.get('end_s') or 1.)
    if not all(math.isfinite(v) for v in (dt,start,end)) or not (dt > 0 and 0 <= start < end):
        raise ValueError('invalid dt or evaluation window')
    time, flow, stride = read_flow(case['flow_path'], dt)
    if time[0] > start or time[-1] + stride*dt < end - 1e-12:
        raise ValueError('flow does not cover the full evaluation window')
    if opt.method == 'hysteresis':
        return analyze_hysteresis(case, opt, figures, time, flow, stride, dt, start, end)
    valleys, effective_window = detect_valleys(time, flow, start, end, opt.local_window_ms)
    summaries, intervals = [], []
    for pct in THRESHOLDS:
        selected = [v for v in valleys if v[f'pass_{pct}']]
        metrics, periods = period_metrics([v['time_s'] for v in selected])
        row = dict(case_id=case['case_id'], stiffness_ratio=case.get('stiffness_ratio',''), pressure_pa=case.get('pressure_pa',''),
                   threshold_pct=pct, status='OK' if len(periods) >= 2 else 'INSUFFICIENT_EVENTS',
                   candidates=len(valleys), edge_candidates=sum('LOCAL_WINDOW_TRUNCATED' in v['flags'] for v in valleys),
                   local_window_ms=effective_window, requested_window_ms=opt.local_window_ms,
                   sampling_interval_us=stride*dt*1e6, stride=stride, dt_s=dt, start_s=start, end_s=end, error='', **metrics)
        summaries.append(row)
        for i, period in enumerate(periods):
            intervals.append(dict(case_id=case['case_id'], threshold_pct=pct, interval_id=i+1,
                                  start_candidate_id=selected[i]['candidate_id'], end_candidate_id=selected[i+1]['candidate_id'],
                                  start_s=selected[i]['time_s'], end_s=selected[i+1]['time_s'], interval_s=float(period),
                                  jitter_contribution_pct=float(100*abs(periods[i+1]-period)/np.mean(periods)) if i+1 < len(periods) else None))
    plot_case(figures/f"{case['case_id']}.png", time, flow, valleys, start, end)
    return summaries, [dict(case_id=case['case_id'], **v) for v in valleys], intervals


def write_csv(path, rows, columns):
    """Retain explicit CSV headers even for empty tables."""
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns.split())
        writer.writeheader(); writer.writerows(rows)


def plot_comparison(path, summaries):
    """Compare thresholds while keeping different pressures in separate series."""
    groups = {}
    for row in summaries:
        try:
            ratio = float(row['stiffness_ratio'])
        except (ValueError, TypeError):
            continue
        if not math.isfinite(ratio) or row.get('jitter_pct') is None:
            continue
        key = (row['pressure_pa'] or 'unspecified', row.get('event_type', row.get('threshold_pct')))
        groups.setdefault(key, []).append((ratio, row['jitter_pct']))
    if not groups:
        return
    fig, ax = plt.subplots(figsize=(9,5))
    for (pressure, pct), points in sorted(groups.items()):
        label = f'hysteresis {pct}' if isinstance(pct, str) else f'prominence {pct}%'
        points.sort(); ax.plot(*zip(*points), marker='o', label=f'{pressure} Pa, {label}')
    ylabel = 'Event-interval jitter local [%]' if summaries and 'event_type' in summaries[0] else 'Valley-interval jitter local [%]'
    ax.set(xlabel='Stiffness ratio', ylabel=ylabel)
    ax.legend(); fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def run_batch(cases, opt):
    """Isolate failed cases and write three tables plus one waveform figure per case."""
    out = Path(opt.out_dir); out.mkdir(parents=True, exist_ok=False)
    figures = out/'figures'; figures.mkdir()
    summaries, valleys, periods = [], [], []
    for case in cases:
        try:
            result, candidates, intervals = analyze_case(case, opt, figures)
            valleys.extend(candidates); periods.extend(intervals)
        except (ValueError, OSError) as exc:
            common = dict(case_id=case['case_id'], stiffness_ratio=case.get('stiffness_ratio',''), pressure_pa=case.get('pressure_pa',''), status='FAILED', error=str(exc))
            result = ([dict(common, method='hysteresis', event_type=kind) for kind in ('valley','entry')]
                      if opt.method == 'hysteresis' else [dict(common, threshold_pct=pct) for pct in THRESHOLDS])
        summaries.extend(result)
        print(case['case_id'], '; '.join(f"{r.get('event_type',str(r.get('threshold_pct'))+'%')}: {r['status']} events={r.get('events','')} jitter={r.get('jitter_pct','')} {r['error']}" for r in result))
    if opt.method == 'hysteresis':
        write_csv(out/'summary.csv', summaries, 'case_id stiffness_ratio pressure_pa method event_type status events intervals jitter_terms rap_terms ppq5_terms jitter_pct rap_pct ppq5_pct mean_interval_ms min_interval_ms max_interval_ms U_ref U_low U_high low_ratio high_ratio episodes incomplete_start incomplete_end multiple_equal_minima sampling_interval_us stride dt_s start_s end_s error')
        write_csv(out/'episodes.csv', valleys, 'case_id method episode_id entry_sample_index exit_sample_index entry_time_s valley_time_s exit_time_s min_flow min_flow_ratio duration_ms plateau_samples status flags use_valley use_entry U_ref U_low U_high')
        write_csv(out/'periods.csv', periods, 'case_id method event_type interval_id start_episode_id end_episode_id start_s end_s interval_s jitter_contribution_pct')
        plot_comparison(figures/'jitter_vs_ratio.png', summaries)
        (out/'README.md').write_text(Path(__file__).with_name('README_direct_valley_jitter.md').read_text(encoding='utf-8'), encoding='utf-8')
        return summaries
    write_csv(out/'summary.csv', summaries, 'case_id stiffness_ratio pressure_pa threshold_pct status candidates events intervals jitter_terms rap_terms ppq5_terms jitter_pct rap_pct ppq5_pct mean_interval_ms min_interval_ms max_interval_ms local_window_ms requested_window_ms sampling_interval_us stride dt_s start_s end_s edge_candidates error')
    write_csv(out/'valleys.csv', valleys, 'case_id candidate_id sample_index time_s valley_flow prominence local_amplitude prominence_ratio plateau_samples plateau_duration_ms plateau_start_s plateau_end_s left_base_s right_base_s pass_5 pass_10 pass_15 reason_10 flags')
    write_csv(out/'periods.csv', periods, 'case_id threshold_pct interval_id start_candidate_id end_candidate_id start_s end_s interval_s jitter_contribution_pct')
    plot_comparison(figures/'jitter_vs_ratio.png', summaries)
    (out/'README.md').write_text(Path(__file__).with_name('README_direct_valley_jitter.md').read_text(encoding='utf-8'), encoding='utf-8')
    return summaries


def load_cases(opt):
    """Resolve input paths from the repository root and reject ambiguous case IDs."""
    if opt.manifest:
        with Path(opt.manifest).open(newline='', encoding='utf-8-sig') as stream:
            reader = csv.DictReader(stream)
            if not reader.fieldnames or not {'case_id','flow_path'} <= set(reader.fieldnames) or len(set(reader.fieldnames)) != len(reader.fieldnames):
                raise ValueError('manifest needs unique headers including case_id and flow_path')
            cases = list(reader)
    else:
        cases = []
        for item in opt.case:
            if ':' not in item:
                raise ValueError('--case requires ID:PATH')
            cid, path = item.split(':',1)
            cases.append(dict(case_id=cid, flow_path=path))
    if not cases or any(not re.fullmatch(r'[A-Za-z0-9_.-]+', c.get('case_id') or '') or c['case_id'] in ('.','..') for c in cases):
        raise ValueError('cases require safe, nonempty case IDs')
    if len({c['case_id'] for c in cases}) != len(cases):
        raise ValueError('case_id must be unique')
    for case in cases:
        case['flow_path'] = (ROOT/Path(case.get('flow_path') or '__missing_flow__').expanduser()).resolve()
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--manifest'); source.add_argument('--case', action='append', metavar='ID:PATH')
    parser.add_argument('--out-dir', required=True)
    parser.add_argument('--dt', type=float, help='solver step seconds; override manifest dt_s (default 1e-5)')
    parser.add_argument('--start', type=float, help='inclusive seconds; override manifest start_s (default .50)')
    parser.add_argument('--end', type=float, help='exclusive seconds; override manifest end_s (default 1.00)')
    parser.add_argument('--local-window-ms', type=float, default=30)
    parser.add_argument('--method', choices=('prominence','hysteresis'), default='prominence')
    parser.add_argument('--low-ratio', type=float, default=.05)
    parser.add_argument('--high-ratio', type=float, default=.20)
    opt = parser.parse_args()
    if not math.isfinite(opt.local_window_ms) or opt.local_window_ms <= 0:
        parser.error('local-window-ms must be finite and positive')
    if not (math.isfinite(opt.low_ratio) and math.isfinite(opt.high_ratio) and 0 <= opt.low_ratio < opt.high_ratio):
        parser.error('ratios must be finite with 0 <= low-ratio < high-ratio')
    try:
        cases = load_cases(opt)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    try:
        run_batch(cases, opt)
    except FileExistsError:
        parser.error('out-dir already exists; choose a new output directory')


if __name__ == '__main__':
    main()
