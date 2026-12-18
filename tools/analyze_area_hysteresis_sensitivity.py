"""Entry-based minimum-area hysteresis metrics with non-bridging period masks."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import analyze_direct_valley_jitter as direct
from plot_archive_minimum_area import load_minimum_area

ROOT = Path(__file__).resolve().parents[1]
CUTS_MS = (0., .5, 1., 1.5, 2., 3., 4.)
METRICS = (('jitter', 2), ('rap', 3), ('ppq5', 5))
REPRESENTATIVES = (10, 30, 50, 55, 60, 100)
NAN = float('nan')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_csv(path, rows, fallback=('case_id',)):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or list(fallback)
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def masked_metrics(periods, cutoff_ms):
    """Mask periods in place; only original adjacent windows may contribute."""
    p = np.asarray(periods, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or np.any(p <= 0):
        raise ValueError('periods must be finite and positive')
    if not math.isfinite(cutoff_ms) or cutoff_ms < 0:
        raise ValueError('invalid cutoff')
    valid = p >= cutoff_ms / 1000
    mean = float(np.mean(p[valid])) if valid.any() else NAN
    baseline_mean = float(np.mean(p)) if len(p) else NAN
    row = dict(total_periods=len(p), rejected_periods=int((~valid).sum()), valid_periods=int(valid.sum()),
               mean_period_ms=1000*mean, min_period_ms_raw=1000*float(p.min()) if len(p) else NAN,
               min_period_ms_valid=1000*float(p[valid].min()) if valid.any() else NAN,
               max_period_ms_valid=1000*float(p[valid].max()) if valid.any() else NAN)
    terms = []
    for name, width in METRICS:
        numerators, kept = [], []
        for j in range(max(0, len(p)-width+1)):
            w = p[j:j+width]
            numerator = float(abs(w[1]-w[0]) if width == 2 else abs(w[width//2]-np.mean(w)))
            accepted = bool(valid[j:j+width].all())
            numerators.append(numerator)
            if accepted:
                kept.append(numerator)
            terms.append(dict(metric=name, first_period_id=j+1, last_period_id=j+width,
                              accepted=accepted, rejected_period_ids=';'.join(str(j+k+1) for k in range(width) if not valid[j+k]),
                              absolute_difference_s=numerator, denominator_s=mean,
                              normalized_term_pct=100*numerator/mean if accepted else NAN,
                              baseline_normalized_term_pct=100*numerator/baseline_mean,
                              reason='OK' if accepted else 'CONTAINS_REJECTED_PERIOD'))
        row[name+'_terms'] = len(kept)
        row[name+'_pct'] = 100*float(np.mean(kept))/mean if kept else NAN
        row[name+'_status'] = 'OK' if kept else 'NO_VALID_PERIODS' if not valid.any() else f'NO_CONTIGUOUS_{width}_PERIOD_WINDOW'
        if name == 'rap':
            baseline = 100*float(np.mean(numerators))/baseline_mean if numerators else NAN
            retained_baseline = 100*float(np.mean(kept))/baseline_mean if kept else NAN
            dropped = [t['absolute_difference_s'] for t in terms if t['metric']=='rap' and not t['accepted']]
            row.update(rap_baseline_pct=baseline, rap_retained_baseline_denominator_pct=retained_baseline,
                       rap_window_selection_delta_pp=retained_baseline-baseline,
                       rap_denominator_delta_pp=row['rap_pct']-retained_baseline,
                       rap_removed_terms=len(numerators)-len(kept),
                       rap_retained_term_fraction=len(kept)/len(numerators) if numerators else NAN,
                       rap_removed_mean_baseline_pct=100*float(np.mean(dropped))/baseline_mean if dropped else NAN)
    row['status'] = 'OK' if all(row[name+'_status']=='OK' for name, _ in METRICS) else 'INSUFFICIENT_TERMS'
    return row, valid, terms


def read_area(run):
    source, manifest = run/'snapshot/dat/area.dat', run/'snapshot/txt/manifest.txt'
    before = (sha(source), sha(manifest))
    time, area = load_minimum_area(run)
    data = np.loadtxt(source, comments='#', ndmin=2)
    meta = dict(line.split(' = ', 1) for line in manifest.read_text().splitlines() if ' = ' in line)
    dt = float(meta['dt_s'])
    steps = data[:, 0]
    delta = np.diff(steps)
    if np.any(steps < 0) or np.any(steps != np.rint(steps)) or np.any(delta <= 0) or np.any(delta != delta[0]):
        raise ValueError('invalid or variable-stride steps; no interpolation')
    interior = data[:, 2:50]
    missing = int(np.isnan(interior).sum())
    undefined = int((~np.isfinite(interior).any(axis=1)).sum())
    if undefined or not np.isfinite(area).all():
        raise ValueError(f'undefined minimum area in {undefined} rows; not filled')
    sections = np.argmin(np.where(np.isfinite(interior), interior, np.inf), axis=1)+1
    metadata = dict(source_path=str(source.resolve()), source_sha256=before[0], manifest_path=str(manifest.resolve()),
                    manifest_sha256=before[1], dt_s=dt, stride=int(delta[0]), sampling_interval_us=dt*delta[0]*1e6,
                    input_columns=data.shape[1], selected_columns_zero_based='2..49', area_unit='mm2',
                    nan_section_values=missing, rows_with_nan_sections=int(np.isnan(interior).any(axis=1).sum()),
                    undefined_minimum_rows=undefined, source_start_s=time[0], source_end_s=time[-1],
                    nan_policy='finite interior minimum; no zero fill; fail if all interior sections missing')
    if (sha(source), sha(manifest)) != before:
        raise RuntimeError('source changed while reading')
    return time, area, sections, metadata


def area_events(time, area, start, end, low_ratio=.05, high_ratio=.50):
    """Use exactly the flow detector, completeness and window-membership rules."""
    samples = area[(time >= start) & (time < end)]
    reference = float(np.percentile(samples, 95)) if len(samples) else NAN
    if not math.isfinite(reference) or reference <= 0:
        raise ValueError('P95 minimum area is not finite and positive')
    if not np.isfinite([low_ratio, high_ratio]).all() or not 0 <= low_ratio < high_ratio:
        raise ValueError('require finite 0 <= low_ratio < high_ratio')
    low, high = low_ratio*reference, high_ratio*reference
    episodes = direct.detect_hysteresis_episodes(time, area, low, high)
    episodes = [e for e in episodes if (e['entry_time_s'] if e['entry_time_s'] is not None else time[e['entry_sample_index']]) < end
                and (e['exit_time_s'] is None or e['exit_time_s'] >= start)]
    for e in episodes:
        e['event_id'] = e.pop('episode_id')
        e['min_area_mm2'] = e.pop('min_flow')
        for kind in ('entry', 'valley'):
            t = e[kind+'_time_s']
            e['use_'+kind] = e['status']=='COMPLETE' and t is not None and start <= t < end
    return episodes, reference, low, high


def plot_diagnostic(path, case, time, area, events, periods, low, high, start, end):
    shortest = min(periods, key=lambda p:p['period_s']) if periods else None
    center = (shortest['start_s']+shortest['end_s'])/2 if shortest else (start+end)/2
    left = max(start, min(center-.015, end-.03))
    fig, axes = plt.subplots(2, 1, figsize=(16, 8), layout='constrained')
    for ax, (a, b) in zip(axes, ((start, end), (left, min(end,left+.03)))):
        mask = (time >= a) & (time < b)
        ax.plot(time[mask], area[mask], color='0.25', lw=.8, label='Raw minimum area')
        ax.axhline(low, color='tab:orange', ls='--', lw=.8, label='Low = 5% P95')
        ax.axhline(high, color='tab:green', ls='--', lw=.8, label='High = 50% P95')
        ts = [e['entry_time_s'] for e in events if e['use_entry'] and a <= e['entry_time_s'] < b]
        ax.scatter(ts, [low]*len(ts), marker='x', color='tab:blue', s=25, zorder=4, label='Entry (interpolated)')
        vs = [e for e in events if e['use_valley'] and a <= e['valley_time_s'] < b]
        ax.scatter([e['valley_time_s'] for e in vs], [e['min_area_mm2'] for e in vs], marker='v', color='tab:purple', s=15, label='Valley (diagnostic)')
        for p in periods:
            if p['end_s'] <= a or p['start_s'] >= b:
                continue
            if p['period_ms'] < 4:
                ax.axvspan(max(a,p['start_s']), min(b,p['end_s']), color='tab:red' if p['period_ms'] < 1 else 'gold', alpha=.22)
            if ax is axes[1] and a <= p['start_s'] and p['end_s'] <= b:
                ax.annotate(f"T{p['period_id']}={p['period_ms']:.2f} ms", ((p['start_s']+p['end_s'])/2, high),
                            xytext=(0,12+(p['period_id']%2)*13), textcoords='offset points', ha='center', fontsize=7)
        ax.set(xlim=(a,b), xlabel='Time [s]', ylabel='Minimum area [mm²]')
        ax.grid(alpha=.15)
        ax.legend(fontsize=8, loc='upper right')
    fig.suptitle(f'{case}: Entry hysteresis; red <1 ms, gold 1–4 ms; zoom around shortest Entry interval')
    fig.savefig(path, dpi=180)
    plt.close(fig)


def comparisons(out, summaries):
    figures = out/'figures'
    for field, title in (('jitter_pct','Jitter local [%]'), ('rap_pct','RAP [%]'), ('ppq5_pct','PPQ5 [%]'), ('rap_terms','RAP terms')):
        fig, ax = plt.subplots(figsize=(11,5), layout='constrained')
        for cutoff in CUTS_MS:
            rows = sorted((r for r in summaries if r['min_period_ms']==cutoff), key=lambda r:r['stiffness_ratio'])
            ax.plot([r['stiffness_ratio'] for r in rows], [r.get(field,NAN) for r in rows], 'o-', ms=3, lw=1, label=f'{cutoff:g} ms')
        ax.set(xlabel='Stiffness ratio r', ylabel=title, xticks=np.arange(.1,1.01,.05), title='Entry hysteresis: Low 5%, High 50%; contiguous valid windows only')
        ax.grid(alpha=.2)
        ax.legend(title='Minimum period', fontsize=8)
        fig.savefig(figures/(field.replace('_pct','')+'_vs_ratio.png'), dpi=170)
        plt.close(fig)


def audit_short_sections(archive, out, short_rows):
    """Inspect partial section missingness without altering area or event selection."""
    samples, audits = [], []
    for case in sorted({r['case_id'] for r in short_rows}):
        path = archive/case/'snapshot/dat/area.dat'
        before = sha(path)
        data = np.loadtxt(path, comments='#', ndmin=2)
        meta = dict(line.split(' = ',1) for line in (archive/case/'snapshot/txt/manifest.txt').read_text().splitlines() if ' = ' in line)
        time = data[:,0]*float(meta['dt_s'])
        interior = data[:,2:50]
        finite = np.isfinite(interior)
        area = np.min(np.where(finite,interior,np.inf),axis=1)
        for row in (r for r in short_rows if r['case_id']==case):
            inside = (time >= row['start_s']) & (time <= row['end_s'])
            high = row['high_mm2']
            high_mask = inside & (area >= high)
            coincident = high_mask & ~np.isfinite(data[:,49])
            audits.append(dict(case_id=case, period_id=row['period_id'], period_ms=row['period_ms'],
                               start_s=row['start_s'], end_s=row['end_s'], high_samples=int(high_mask.sum()),
                               high_samples_with_section48_nan=int(coincident.sum()),
                               all_high_samples_have_section48_nan=bool(high_mask.any() and np.all(~np.isfinite(data[high_mask,49]))),
                               note='Coincidence only; missing section geometry prevents inference of its true area.'))
            context = (time >= row['start_s']-.0002) & (time <= row['end_s']+.0002)
            for k in np.flatnonzero(context):
                samples.append(dict(case_id=case, period_id=row['period_id'], time_s=time[k], step=int(data[k,0]),
                                    minimum_area_mm2=area[k], min_section_zero_based=int(np.argmin(np.where(finite[k],interior[k],np.inf))+1),
                                    finite_interior_sections=int(finite[k].sum()), area_section48_mm2=data[k,49],
                                    low_mm2=row['low_mm2'], high_mm2=high,
                                    above_high=bool(area[k]>=high), inside_period=bool(inside[k])))
        shortest = min((r for r in short_rows if r['case_id']==case),key=lambda r:r['period_ms'])
        center = (shortest['start_s']+shortest['end_s'])/2
        mask = abs(time-center) <= .001
        fig, ax = plt.subplots(figsize=(11,4),layout='constrained')
        ax.plot(time[mask],area[mask],'o-',ms=3,lw=.8,label='Minimum over finite interior sections')
        ax.plot(time[mask],data[mask,49],'--',lw=1,label='Section 48 (DAT column 49; NaN gaps)')
        missing = mask & ~np.isfinite(data[:,49])
        ax.scatter(time[missing],area[missing],color='tab:red',marker='x',label='Section 48 unavailable',zorder=5)
        ax.axhline(shortest['high_mm2'],color='tab:green',ls=':',label='High')
        ax.axhline(shortest['low_mm2'],color='tab:orange',ls=':',label='Low')
        ax.axvspan(shortest['start_s'],shortest['end_s'],color='gold',alpha=.2)
        ax.set(xlabel='Time [s]',ylabel='Area [mm²]',title=f"{case}: shortest interval {shortest['period_ms']:.3f} ms and section missingness")
        ax.grid(alpha=.15)
        ax.legend(fontsize=8)
        fig.savefig(out/'figures'/f'section_missingness_{case}.png',dpi=170)
        plt.close(fig)
        if sha(path)!=before:
            raise RuntimeError('area changed during section audit')
    write_csv(out/'short_period_samples.csv',samples)
    write_csv(out/'section_missingness_audit.csv',audits)


def append_findings(out):
    rows = list(csv.DictReader((out/'summary.csv').open()))
    audits = list(csv.DictReader((out/'section_missingness_audit.csv').open()))
    lines = ['', '## Observed results', '',
             f"{len(rows)}/133 settings exported; {sum(r['status']=='OK' for r in rows)} have all three metrics defined.", '',
             '| r | RAP 0 ms [%] | RAP 1 ms [%] | RAP 4 ms [%] | RAP terms 0 / 1 / 4 ms |', '|---:|---:|---:|---:|---:|']
    for r in (.35,.40,.45,.50,.55,.60,1.):
        group = {float(v['min_period_ms']):v for v in rows if float(v['stiffness_ratio'])==r}
        if all(c in group and group[c]['status']=='OK' for c in (0.,1.,4.)):
            lines.append(f"| {r:.2f} | {float(group[0.]['rap_pct']):.6f} | {float(group[1.]['rap_pct']):.6f} | {float(group[4.]['rap_pct']):.6f} | {group[0.]['rap_terms']} / {group[1.]['rap_terms']} / {group[4.]['rap_terms']} |")
    sub = [r for r in audits if float(r['period_ms'])<1]
    coincident = sum(r['all_high_samples_have_section48_nan']=='True' for r in sub)
    lines += ['', f'{len(sub)} Entry intervals are <1 ms; in {coincident}, all sampled High recovery points between entries coincide with section 48 being NaN. This association does not determine the true unavailable section area.', '',
              'Native samples, including the actual NaN section values, are saved in short_period_samples.csv. The section_missingness figures overlay the finite-interior minimum and section 48 to identify re-arming associated with changes in the available-section set.']
    for r in (.60,1.):
        group = [v for v in rows if float(v['stiffness_ratio'])==r and float(v['min_period_ms'])==0 and v['status']=='OK']
        if group:
            lines += ['', f"r={r:.2f}: raw minimum period {float(group[0]['min_period_ms_raw']):.6f} ms."]
    for r in (.50,.55):
        group = {float(v['min_period_ms']):v for v in rows if float(v['stiffness_ratio'])==r and v['status']=='OK'}
        if 0. in group and 4. in group:
            lines += ['', f"r={r:.2f}, 4 ms: RAP delta = {float(group[4.]['rap_window_selection_delta_pp']):.6f} pp from retained-window selection at the original denominator + {float(group[4.]['rap_denominator_delta_pp']):.6f} pp from the valid-period denominator. RAP terms {group[0.]['rap_terms']} -> {group[4.]['rap_terms']}. This does not by itself demonstrate more regular underlying motion."]
    with (out/'report.md').open('a') as stream:
        stream.write('\n'.join(lines)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=ROOT/'analysis_runs/manual_run_archive')
    parser.add_argument('--out-dir', type=Path, required=True)
    parser.add_argument('--start', type=float, default=.5)
    parser.add_argument('--end', type=float, default=1.)
    opt = parser.parse_args()
    if not np.isfinite([opt.start,opt.end]).all() or not 0 <= opt.start < opt.end:
        parser.error('invalid analysis window')
    out = opt.out_dir.resolve()
    if out==opt.archive.resolve() or opt.archive.resolve() in out.parents:
        parser.error('output must be outside archive')
    out.mkdir(parents=True, exist_ok=False)
    (out/'figures').mkdir()
    summaries, event_rows, period_rows, term_rows, inputs, short_rows, validations = [], [], [], [], [], [], []
    for number in range(10,101,5):
        case = f'r{number//100}p{number%100:02d}_P900'
        common = dict(case_id=case, stiffness_ratio=number/100, pressure_pa=900, start_s=opt.start, end_s=opt.end,
                      low_pct=5, high_pct=50, event_type='entry', method='hysteresis')
        try:
            time, area, sections, metadata = read_area(opt.archive/case)
            if time[0] > opt.start or time[-1]+metadata['stride']*metadata['dt_s'] < opt.end-1e-12:
                raise ValueError('area lacks full analysis window')
            events, ref, low, high = area_events(time, area, opt.start, opt.end)
            chosen = [e for e in events if e['use_entry']]
            times = np.array([e['entry_time_s'] for e in chosen])
            periods = np.diff(times)
            raw_metrics, _ = direct.period_metrics(times)
            raw_periods = []
            for j, p in enumerate(periods):
                first, last = chosen[j], chosen[j+1]
                a, b = first['entry_sample_index'], last['entry_sample_index']
                segment = area[a:b+1]
                row = dict(case_id=case, period_id=j+1, start_event_id=first['event_id'], end_event_id=last['event_id'],
                           start_s=times[j], end_s=times[j+1], period_s=p, period_ms=1000*p)
                raw_periods.append(row)
                if p < .004:
                    short_rows.append(dict(row, A_ref_mm2=ref, low_mm2=low, high_mm2=high,
                                           peak_between_entries_mm2=float(segment.max()), peak_over_Aref=float(segment.max()/ref),
                                           start_min_section=int(sections[a]), end_min_section=int(sections[b]),
                                           min_section_switches=int(np.count_nonzero(np.diff(sections[a:b+1]))),
                                           previous_period_ms=periods[j-1]*1000 if j else NAN,
                                           next_period_ms=periods[j+1]*1000 if j+1<len(periods) else NAN,
                                           waveform_note='High recovery followed by a new Low entry; not proof of a separate physiological cycle'))
            case_summaries = []
            prior_rejected = -1
            for cutoff in CUTS_MS:
                stats, valid, terms = masked_metrics(periods, cutoff)
                assert stats['rejected_periods'] >= prior_rejected
                prior_rejected = stats['rejected_periods']
                if cutoff == 0:
                    assert valid.all() and stats['valid_periods']==len(periods)
                    for name,_ in METRICS:
                        expected = raw_metrics[name+'_pct']
                        assert (expected is None and math.isnan(stats[name+'_pct'])) or np.isclose(expected,stats[name+'_pct'],rtol=1e-12,atol=1e-12)
                for term in terms:
                    left, right = term['first_period_id']-1, term['last_period_id']
                    assert term['accepted'] == bool(valid[left:right].all())
                case_summaries.append(dict(common, min_period_ms=cutoff, detected_events=len(chosen),
                                           A_ref_mm2=ref, low_mm2=low, high_mm2=high,
                                           dt_s=metadata['dt_s'], stride=metadata['stride'], sampling_interval_us=metadata['sampling_interval_us'],
                                           incomplete_start=sum('INCOMPLETE_START' in e['status'] for e in events),
                                           incomplete_end=sum('INCOMPLETE_END' in e['status'] for e in events), **stats, error=''))
                period_rows.extend(dict(row, min_period_ms=cutoff, valid=bool(valid[j]),
                                        rejection_reason='' if valid[j] else 'BELOW_MIN_PERIOD') for j,row in enumerate(raw_periods))
                term_rows.extend(dict(case_id=case, min_period_ms=cutoff, **t) for t in terms)
            assert len({r['detected_events'] for r in case_summaries}) == 1
            for e in events:
                event_rows.append(dict(common, A_ref_mm2=ref, low_mm2=low, high_mm2=high, **e))
            if number in REPRESENTATIVES:
                plot_diagnostic(out/'figures'/f'diagnostic_{case}.png', case, time, area, events, raw_periods, low, high, opt.start, opt.end)
            if sha(metadata['source_path']) != metadata['source_sha256'] or sha(metadata['manifest_path']) != metadata['manifest_sha256']:
                raise RuntimeError('input changed during analysis')
            summaries.extend(case_summaries)
            inputs.append(dict(case_id=case, **metadata))
            validations.append(dict(case_id=case, baseline_matches_existing_kernel=True, event_count_constant=True,
                                    rejected_counts_monotonic=True, all_metric_windows_nonbridging=True, source_hashes_unchanged=True))
            print(f"{case}: {len(chosen)} entries, Tmin={periods.min()*1000 if len(periods) else NAN:.6g} ms, RAP0={case_summaries[0]['rap_pct']:.6g}%", flush=True)
        except (ValueError,OSError) as exc:
            summaries.extend(dict(common, min_period_ms=c, status='FAILED', error=str(exc),
                                  **{m+'_pct':NAN for m,_ in METRICS}) for c in CUTS_MS)
            print(f'{case}: FAILED: {exc}', flush=True)
    assert len(summaries)==133
    for name,rows in (('summary',summaries),('events',event_rows),('periods',period_rows),('metric_terms',term_rows),
                      ('inputs',inputs),('short_period_diagnostics',short_rows),('validation',validations)):
        write_csv(out/f'{name}.csv', rows)
    totals = []
    for c in CUTS_MS:
        rows=[r for r in summaries if r['min_period_ms']==c and r['status']!='FAILED']
        totals.append(dict(min_period_ms=c, successful_cases=len(rows), total_periods=sum(r['total_periods'] for r in rows),
                           rejected_periods=sum(r['rejected_periods'] for r in rows), valid_periods=sum(r['valid_periods'] for r in rows),
                           jitter_terms=sum(r['jitter_terms'] for r in rows), rap_terms=sum(r['rap_terms'] for r in rows), ppq5_terms=sum(r['ppq5_terms'] for r in rows)))
    write_csv(out/'threshold_totals.csv', totals)
    comparisons(out,summaries)
    audit_short_sections(opt.archive,out,short_rows)
    (out/'provenance.json').write_text(json.dumps(dict(command=[sys.executable,*sys.argv],
        detector_path=str(Path(direct.__file__).resolve()), detector_sha256=sha(direct.__file__),
        extraction_sha256=sha(ROOT/'tools/plot_archive_minimum_area.py'), adapter_sha256=sha(__file__),
        numpy_version=np.__version__, thresholds_ms=CUTS_MS, detection_reference='P95 of area in half-open analysis window',
        hysteresis_comparison='Existing flow defaults high=.20; requested high=.50 is explicit here. Same >=high / <=low comparisons, complete episodes, interpolated entry and full-file context.',
        period_definition='Adjacent selected complete Entry events within analysis window; Valley is diagnostic only',
        masking_definition='Reject T < cutoff, keep original indices; only original contiguous valid windows; denominator is mean of ALL valid periods including isolated periods.',
        baseline_definition='0 ms exactly matches direct.period_metrics; positive cutoffs add masks and a valid-period denominator absent from unfiltered flow implementation.',
        valley_definition='Existing episode minimum from Low entry until High recovery; any minimum is <=Low; contiguous ties midpoint, separated equal minima first sample with flag.',
        no_interpolation_of_missing_data=True, no_simulation=True, no_cpp=True), indent=2))
    report = ['# Minimum-area Entry hysteresis sensitivity', '',
              f'Window [{opt.start}, {opt.end}) s; Low=5% P95, High=50% P95. Entry is primary; Valley diagnostic. P95 is computed per case in the evaluation window.', '',
              'Reuse detect_hysteresis_episodes unchanged. Existing flow default High=20%; this run explicitly uses the requested 50%. It is unrelated to prominence=50%. >=High arms/rearms; <=Low enters; incomplete episodes are not metric events. Full-file context is used.', '',
              'Area DAT: step + 50 sections in mm²; finite minimum of zero-based columns 2..49. NaN sections are counted, not zero-filled; entirely missing interior rows fail. See inputs.csv for stride, dt, and missingness.', '',
              'Cutoff comparison is strictly T < cutoff, without rounding/tolerance. Original period IDs and rejected rows are retained. Only original adjacent 2/3/5-period windows with every period valid contribute. Denominator is the mean of all valid periods, including isolated periods. Missing metrics are NaN with per-metric reasons.', '',
              'metric_terms.csv records both retained and excluded windows and their original period IDs. baseline_normalized_term_pct uses the unfiltered mean period. RAP window-selection delta compares retained-term mean against the baseline using that fixed denominator; denominator delta then applies the valid-period mean. Their sum equals the total RAP change. Removing a short period also removes every overlapping RAP/PPQ5 window; these are coupled, not separately identifiable causal effects of sample count.', '',
              'Diagnostic figures: full window and 30 ms zoom around the shortest Entry interval. Red shading <1 ms, gold 1–4 ms. Section IDs in short_period_diagnostics.csv use the earliest interior minimum on ties; switches alone do not establish tracking errors.', '',
              'Supplemental section audit: short_period_samples.csv retains native samples around short intervals; section_missingness_audit.csv checks whether High samples coincide with unavailable section 48 (DAT column 49, zero-based). section_missingness figures show both signals. Such coincidence can rearm hysteresis through a change in the available-section set; it is not evidence of physiological reopening, and the true area of a missing section cannot be recovered here.', '',
              '| minimum period [ms] | rejected periods | RAP terms |', '|---:|---:|---:|']
    report += [f"| {r['min_period_ms']:g} | {r['rejected_periods']} | {r['rap_terms']} |" for r in totals]
    report += ['', 'For patient area waveforms: confirm pixel/physical-area units, frame timestamps and variable stride, segmentation/occlusion artifacts, P95 stability, flat minima and noise-induced High recovery. Frame rate/exposure limits timing resolution; interpolation cannot recover unobserved crossings. Sampling and missing data differ from this 50 µs simulated record. Do not infer a true vocal cycle or clinical abnormality from threshold-selected Entry intervals alone; validate against visible opening/closing and report masks/term counts. No statistical confidence intervals or diagnostic thresholds are inferred here.']
    (out/'report.md').write_text('\n'.join(report)+'\n')
    append_findings(out)
    failures=sum(r['status']=='FAILED' for r in summaries)
    print(f'Saved {133-failures}/133 settings to {out}')
    return 1 if failures else 0


if __name__=='__main__':
    raise SystemExit(main())
