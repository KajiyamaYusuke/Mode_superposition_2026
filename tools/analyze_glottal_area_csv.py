"""Analyze frame,time_s,area_pixels CSV with the shared Entry hysteresis kernels."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import analyze_area_hysteresis_sensitivity as shared


def read_csv(path):
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['frame', 'time_s', 'area_pixels']:
            raise ValueError('expected frame,time_s,area_pixels columns')
        rows = list(reader)
    if len(rows) < 3:
        raise ValueError('at least three samples required')
    data = np.array([[float(row[k]) for k in ('frame','time_s','area_pixels')] for row in rows])
    if not np.isfinite(data).all():
        raise ValueError('nonfinite data; not filled or dropped')
    frame, time, area = data.T
    if np.any(frame < 0) or np.any(frame != np.rint(frame)) or not np.all(np.diff(frame)==1):
        raise ValueError('invalid or missing frames; no concatenation across gaps')
    spacing = np.diff(time)
    if time[0]<0 or np.any(spacing<=0) or not np.allclose(spacing,spacing[0],rtol=1e-8,atol=1e-12):
        raise ValueError('nonuniform or invalid timestamps; no resampling')
    if np.any(area<0):
        raise ValueError('negative area; not clipped')
    return frame.astype(int), time, area, float(np.median(spacing))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--out-dir', type=Path, required=True)
    parser.add_argument('--low-pct', type=float, default=30)
    parser.add_argument('--high-pct', type=float, default=50)
    parser.add_argument('--scienceplots', action='store_true', help='SciencePlots, no titles/legends, annotated thresholds, PNG/PDF')
    opt = parser.parse_args()
    if not np.isfinite([opt.low_pct,opt.high_pct]).all() or not 0 <= opt.low_pct < opt.high_pct:
        parser.error('require finite 0 <= low_pct < high_pct')
    if opt.scienceplots:
        import scienceplots  # noqa: F401
        plt.style.use(['science','ieee','no-latex'])
    source = opt.input.resolve()
    out = opt.out_dir.resolve()
    if source==out or out in source.parents:
        parser.error('output must not contain source input')
    source_hash = shared.sha(source)
    frame,time,area,spacing = read_csv(source)
    # Include every observed timestamp without inventing an additional frame.
    start, last = float(time[0]), float(time[-1])
    end_exclusive = float(np.nextafter(last,np.inf))
    events, ref, low, high = shared.area_events(time,area,start,end_exclusive,opt.low_pct/100,opt.high_pct/100)
    selected = [e for e in events if e['use_entry']]
    times = np.array([e['entry_time_s'] for e in selected])
    periods = np.diff(times)
    for e in events:
        e['min_area_pixels'] = e.pop('min_area_mm2')
        e['entry_frame'] = int(frame[e['entry_sample_index']])
        e['exit_frame'] = int(frame[e['exit_sample_index']]) if e['exit_sample_index'] is not None else None
    common = dict(case_id=source.stem, method='hysteresis', event_type='entry', area_unit='pixels',
                  start_s=start, end_s=last, end_inclusive=True, analysis_end_exclusive_s=end_exclusive,
                  low_pct=opt.low_pct, high_pct=opt.high_pct, A_ref_pixels=ref, low_pixels=low, high_pixels=high,
                  source_samples=len(time), sampling_interval_ms=1000*spacing, sampling_rate_hz=1/spacing,
                  detected_events=len(selected),
                  incomplete_start=sum('INCOMPLETE_START' in e['status'] for e in events),
                  incomplete_end=sum('INCOMPLETE_END' in e['status'] for e in events))
    summaries, period_rows, term_rows = [], [], []
    previous = -1
    reference,_ = shared.direct.period_metrics(times)
    for cutoff in shared.CUTS_MS:
        stats, valid, terms = shared.masked_metrics(periods,cutoff)
        assert stats['rejected_periods']>=previous
        previous=stats['rejected_periods']
        if cutoff==0:
            assert valid.all()
            for name,_ in shared.METRICS:
                expected=reference[name+'_pct']
                assert (expected is None and np.isnan(stats[name+'_pct'])) or np.isclose(expected,stats[name+'_pct'],rtol=1e-12,atol=1e-12)
        summaries.append(dict(common,min_period_ms=cutoff,**stats))
        for j,value in enumerate(periods):
            period_rows.append(dict(min_period_ms=cutoff,period_id=j+1,
                                    start_event_id=selected[j]['event_id'],end_event_id=selected[j+1]['event_id'],
                                    start_s=times[j],end_s=times[j+1],period_ms=1000*value,period_s=value,
                                    valid=bool(valid[j]),rejection_reason='' if valid[j] else 'BELOW_MIN_PERIOD'))
        term_rows.extend(dict(min_period_ms=cutoff,**t) for t in terms)
    out.mkdir(parents=True,exist_ok=False)
    for name,rows in (('summary',summaries),('events',events),('periods',period_rows),('metric_terms',term_rows)):
        shared.write_csv(out/f'{name}.csv',rows)
    fig,axes=plt.subplots(2,1,figsize=(7.2,4.8) if opt.scienceplots else (14,7),layout='constrained')
    # A fixed central 30 ms zoom complements the complete record.
    center=(start+last)/2
    for ax,(a,b) in zip(axes,((start,last),(max(start,center-.015),min(last,center+.015)))):
        mask=(time>=a)&(time<=b)
        ax.plot(time[mask],area[mask],'o-',ms=2,lw=.8,color='0.3',label='Raw area')
        ax.axhline(low,color='tab:orange',ls='--',label=f'Low {opt.low_pct:g}% P95')
        ax.axhline(high,color='tab:green',ls='--',label=f'High {opt.high_pct:g}% P95')
        entry=[e['entry_time_s'] for e in selected if a<=e['entry_time_s']<=b]
        ax.scatter(entry,[low]*len(entry),marker='x',color='tab:blue',label='Entry',zorder=4)
        valleys=[e for e in events if e['use_valley'] and a<=e['valley_time_s']<=b]
        ax.scatter([e['valley_time_s'] for e in valleys],[e['min_area_pixels'] for e in valleys],marker='v',s=20,color='tab:purple',label='Valley (diagnostic)')
        ax.set(xlim=(a,b),xlabel='Time [s]',ylabel='Area [pixels]')
        ax.grid(alpha=.2)
        if opt.scienceplots:
            for value,pct,color,label in ((low,opt.low_pct,'tab:orange','Low'),(high,opt.high_pct,'tab:green','High')):
                ax.annotate(f'{label} ({pct:g}%) = {value:.2f}',(b,value),xytext=(-4,3),
                            textcoords='offset points',ha='right',va='bottom',color=color,fontsize=8,
                            bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=.5))
        else:
            ax.legend(fontsize=8)
    if not opt.scienceplots:
        fig.suptitle(f'{source.stem}: Low {opt.low_pct:g}%, High {opt.high_pct:g}%; {len(selected)} complete Entry events')
    if opt.scienceplots:
        assert all(not ax.get_title() and ax.get_legend() is None for ax in fig.axes) and fig._suptitle is None
        fig.savefig(out/'detection.pdf',bbox_inches='tight')
    fig.savefig(out/'detection.png',dpi=300 if opt.scienceplots else 180)
    plt.close(fig)
    fig,axes=plt.subplots(3,1,figsize=(5.8,7.2) if opt.scienceplots else (8,9),sharex=True,layout='constrained')
    for ax,(name,_) in zip(axes,shared.METRICS):
        ax.plot(shared.CUTS_MS,[r[name+'_pct'] for r in summaries],'o-')
        ax.set(ylabel=name.upper()+' [%]')
        ax.grid(alpha=.2)
    axes[-1].set(xlabel='Minimum period [ms]',xticks=shared.CUTS_MS)
    if opt.scienceplots:
        assert all(not ax.get_title() and ax.get_legend() is None for ax in fig.axes) and fig._suptitle is None
        fig.savefig(out/'cutoff_sensitivity.pdf',bbox_inches='tight')
    fig.savefig(out/'cutoff_sensitivity.png',dpi=300 if opt.scienceplots else 170)
    plt.close(fig)
    if shared.sha(source)!=source_hash:
        raise RuntimeError('input changed during analysis')
    meta=dict(common,input_path=str(source),input_sha256=source_hash,missing_values=0,missing_frames=0,
              reference_rule='P95 of all observed area samples including both observed endpoints',
              area_processing='raw pixel area; no offset subtraction, smoothing, clipping or resampling',
              detector_sha256=shared.sha(shared.direct.__file__),shared_kernel_sha256=shared.sha(shared.__file__),
              adapter_sha256=shared.sha(__file__),command=[sys.executable,*sys.argv],source_hash_unchanged=True,
              interval_rule='All adjacent selected complete Entry events. Preserve original period IDs; never bridge rejected periods. Denominator = all valid periods.',
              zero_cutoff_matches_existing_kernel=True,cutoffs_ms=shared.CUTS_MS,
              figure_style=['science','ieee','no-latex'] if opt.scienceplots else 'default',
              figure_titles=not opt.scienceplots,figure_legends=not opt.scienceplots)
    (out/'metadata.json').write_text(json.dumps(meta,indent=2))
    report=['# Glottal area CSV: Entry hysteresis','',
            f'Input: {source}. Samples: {len(time)}; observed time {start:g}–{last:g} s inclusive; interval {spacing*1000:g} ms; sample rate {1/spacing:g} Hz. Area unit: pixels.', '',
            f'P95={ref:g}; Low={low:g} ({opt.low_pct:g}%); High={high:g} ({opt.high_pct:g}%). Complete Entry events={len(selected)}; periods={len(periods)}. Incomplete start/end episodes={common["incomplete_start"]}/{common["incomplete_end"]}.', '',
            'The complete observed record is used; the previous simulation window [0.5,1.0) s is unavailable here. Exact plateau minima use the shared detector convention; Valley is diagnostic only. Entry is linearly interpolated between actual samples. No baseline removal or smoothing.', '',
            'Short-period masks preserve period indices; Jitter/RAP/PPQ5 use only contiguous 2/3/5 valid periods. Mean of all valid periods is the denominator. Insufficient terms yield NaN with a reason. Sampling is 0.25 ms rather than the simulation DAT spacing of 0.05 ms; interpolation does not restore unobserved dynamics. A short record and threshold-dependent missed events limit comparison with the 0.5-second simulation window.', '',
            '| Cutoff [ms] | Rejected | Jitter [%] | RAP [%] | PPQ5 [%] | RAP terms |', '|---:|---:|---:|---:|---:|---:|']
    report += [f"| {r['min_period_ms']:g} | {r['rejected_periods']} | {r['jitter_pct']:.6g} | {r['rap_pct']:.6g} | {r['ppq5_pct']:.6g} | {r['rap_terms']} |" for r in summaries]
    (out/'report.md').write_text('\n'.join(report)+'\n')
    print(f'Samples={len(time)}, complete events={len(selected)}, periods={len(periods)}, P95={ref:g}, low={low:g}, high={high:g}')
    for r in summaries:
        print(f"{r['min_period_ms']:g} ms: rejected={r['rejected_periods']}; Jitter={r['jitter_pct']:.6g}%, RAP={r['rap_pct']:.6g}%, PPQ5={r['ppq5_pct']:.6g}%")
    print('Saved:',out)


if __name__=='__main__':
    main()
