"""Archive-wide flow hysteresis analysis with title/legend-free SciencePlots figures."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import scipy
import scienceplots  # noqa: F401

import analyze_direct_valley_jitter as direct

ROOT = Path(__file__).resolve().parents[1]
STYLE = ['science', 'ieee', 'no-latex']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_csv(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for row in rows for k in row)) or ['case_id']
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def save_figure(fig, path):
    assert not fig._suptitle or not fig._suptitle.get_text()
    assert not fig.legends
    for ax in fig.axes:
        assert not ax.get_title() and ax.get_legend() is None
    fig.savefig(path, dpi=300, bbox_inches='tight')
    fig.savefig(path.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)


def plot_flow(path, time, flow, episodes, start, end, low, high):
    """Full analysis window and its final 50 ms; thresholds use plotted mL/s units."""
    with plt.style.context(STYLE):
        fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.8))
        for ax, (left, right) in zip(axes, ((start,end),(max(start,end-.05),end))):
            mask = (time >= left) & (time < right)
            ax.plot(time[mask], flow[mask]*1e6, color='#0072B2', lw=.8)
            if low is not None:
                for value, color, label in ((low,'#D55E00','Low'),(high,'#009E73','High')):
                    ax.axhline(value*1e6, color=color, ls='--', lw=.8)
                    ax.annotate(f'{label} = {value*1e6:.2f}', (right,value*1e6),
                                xytext=(-4,3), textcoords='offset points', ha='right', va='bottom',
                                color=color, fontsize=8, bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=.5))
                entry = [e['entry_time_s'] for e in episodes if e['use_entry'] and left <= e['entry_time_s'] < right]
                ax.scatter(entry,[low*1e6]*len(entry),marker='x',s=12,linewidths=.7,color='black',zorder=4)
            ax.set(xlim=(left,right),xlabel='Time [s]',ylabel='Glottal flow [mL/s]')
        fig.tight_layout()
        save_figure(fig,path)


def plot_metric(path, rows, key, ylabel):
    with plt.style.context(STYLE):
        fig, ax = plt.subplots(figsize=(5.8,3.4))
        ax.plot([float(r['stiffness_ratio']) for r in rows],
                [r.get(key,np.nan) if r.get(key) is not None else np.nan for r in rows],
                'o-',color='#0072B2',ms=4,lw=1)
        ax.set(xlabel='Stiffness ratio',ylabel=ylabel,xticks=np.arange(.1,1.01,.05))
        ax.tick_params(axis='x',labelsize=8)
        fig.tight_layout()
        save_figure(fig,path)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,default=ROOT/'configs/jitter_batch_allRatio.csv')
    parser.add_argument('--out-dir',type=Path,required=True)
    parser.add_argument('--low-pct',type=float,default=5)
    parser.add_argument('--high-pct',type=float,default=50)
    parser.add_argument('--start',type=float,default=.5)
    parser.add_argument('--end',type=float,default=1.)
    opt=parser.parse_args()
    if not np.isfinite([opt.low_pct,opt.high_pct,opt.start,opt.end]).all() or not 0 <= opt.low_pct < opt.high_pct or not 0 <= opt.start < opt.end:
        parser.error('require finite low < high and 0 <= start < end')
    cases=direct.load_cases(SimpleNamespace(manifest=str(opt.manifest),case=None))
    if len(cases)!=19 or sorted(float(c['stiffness_ratio']) for c in cases)!=[i/100 for i in range(10,101,5)] or any(float(c['pressure_pa'])!=900 for c in cases):
        parser.error('manifest must contain the 19 ratios 0.10..1.00 at 900 Pa')
    cases.sort(key=lambda c:float(c['stiffness_ratio']))
    out=opt.out_dir.resolve()
    if out==ROOT or out in ROOT.parents or (ROOT/'analysis_runs/manual_run_archive')==out or (ROOT/'analysis_runs/manual_run_archive') in out.parents:
        parser.error('output must not contain project or lie inside input archive')
    manifest_hash=sha(opt.manifest)
    out.mkdir(parents=True,exist_ok=False)
    figures=out/'figures'
    figures.mkdir()
    (figures/'cases').mkdir()
    all_summaries, episodes, periods, inputs, terms = [], [], [], [], []
    detector_opt=SimpleNamespace(low_ratio=opt.low_pct/100,high_ratio=opt.high_pct/100)
    for case in cases:
        common=dict(case_id=case['case_id'],stiffness_ratio=case['stiffness_ratio'],pressure_pa=case['pressure_pa'],
                    method='hysteresis',low_ratio=detector_opt.low_ratio,high_ratio=detector_opt.high_ratio,
                    low_pct=opt.low_pct,high_pct=opt.high_pct,start_s=opt.start,end_s=opt.end,min_period_ms=0)
        path=case['flow_path']
        try:
            source_hash=sha(path)
            dt=float(case.get('dt_s') or 1e-5)
            if not math.isfinite(dt) or dt<=0: raise ValueError('invalid dt')
            time,flow,stride=direct.read_flow(path,dt)
            if time[0]>opt.start or time[-1]+stride*dt<opt.end-1e-12:
                raise ValueError('flow does not cover evaluation window')
            result, ee, pp=direct.analyze_hysteresis(case,detector_opt,figures/'cases',time,flow,stride,dt,opt.start,opt.end,plotter=plot_flow)
            for row in result:
                row.update(common)
                row.update({name+'_status':'OK' if row[name+'_pct'] is not None else 'INSUFFICIENT_EVENTS' for name in ('jitter','rap','ppq5')})
                selected=[e for e in ee if e['use_'+row['event_type']]]
                t=np.array([e[row['event_type']+'_time_s'] for e in selected])
                values=np.diff(t)
                mean=float(np.mean(values)) if len(values) else np.nan
                for name,width in (('jitter',2),('rap',3),('ppq5',5)):
                    for j in range(len(values)-width+1):
                        w=values[j:j+width]
                        deviation=float(abs(w[1]-w[0]) if width==2 else abs(w[width//2]-np.mean(w)))
                        terms.append(dict(case_id=case['case_id'],event_type=row['event_type'],metric=name,
                                          first_interval_id=j+1,last_interval_id=j+width,absolute_difference_s=deviation,
                                          mean_interval_s=mean,normalized_term_pct=100*deviation/mean))
            if sha(path)!=source_hash: raise RuntimeError('flow input changed')
            all_summaries.extend(result)
            episodes.extend(ee)
            periods.extend(pp)
            inputs.append(dict(case_id=case['case_id'],flow_path=str(path),sha256=source_hash,dt_s=dt,stride=stride,
                               sampling_interval_us=dt*stride*1e6,source_samples=len(time)))
            primary=next(r for r in result if r['event_type']=='entry')
            print(f"{case['case_id']}: {primary['status']}; events={primary['events']}; J/R/P={primary['jitter_pct']}/{primary['rap_pct']}/{primary['ppq5_pct']}",flush=True)
        except (OSError,ValueError) as exc:
            all_summaries.extend(dict(common,event_type=kind,status='FAILED',error=str(exc),jitter_pct=np.nan,rap_pct=np.nan,ppq5_pct=np.nan) for kind in ('entry','valley'))
            print(f"{case['case_id']}: FAILED {exc}",flush=True)
    primary=[r for r in all_summaries if r['event_type']=='entry']
    diagnostic=[r for r in all_summaries if r['event_type']=='valley']
    for name,rows in (('summary',primary),('valley_summary',diagnostic),('episodes',episodes),('periods',periods),('metric_terms',terms),('inputs',inputs)):
        write_csv(out/f'{name}.csv',rows)
    for key,label in (('jitter_pct','Jitter local [%]'),('rap_pct','RAP [%]'),('ppq5_pct','PPQ5 [%]')):
        plot_metric(figures/(key.replace('_pct','')+'_vs_ratio.png'),primary,key,label)
    assert len(primary)==19 and len(diagnostic)==19
    if sha(opt.manifest)!=manifest_hash: raise RuntimeError('manifest changed')
    for row in inputs:
        if sha(row['flow_path'])!=row['sha256']: raise RuntimeError('input changed after analysis')
    metadata=dict(command=[sys.executable,*sys.argv],manifest=str(opt.manifest.resolve()),manifest_sha256=manifest_hash,
                  start_s=opt.start,end_s=opt.end,low_pct=opt.low_pct,high_pct=opt.high_pct,
                  reference='P95 of each raw flow waveform in evaluation window',primary_event='entry',secondary_event='valley',
                  algorithm='Original direct.analyze_hysteresis, detect_hysteresis_episodes, period_metrics; only plot callback added',
                  period_filter='None: every adjacent selected complete event interval retained',
                  interpolation='Entry/exit: adjacent-sample linear interpolation; exact plateau valley: midpoint; separated equal minima: first minimum sample',
                  plotting_style=STYLE,scienceplots_version=__import__('importlib.metadata',fromlist=['version']).version('SciencePlots'),
                  numpy_version=np.__version__,scipy_version=scipy.__version__,matplotlib_version=matplotlib.__version__,
                  figure_titles=False,figure_legends=False,threshold_annotations='Direct Low/High labels in mL/s; dashed horizontal lines',
                  plot_markers='Black x = selected Entry event; top full window, bottom final 50 ms',
                  numeric_flow_units='m^3/s',figure_flow_units='mL/s (display only, scale 1e6)',
                  detector_sha256=sha(direct.__file__),adapter_sha256=sha(__file__),source_hashes_unchanged=True)
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    failures=sum(r['status']!='OK' for r in primary)
    text=['# Flow hysteresis Jitter / RAP / PPQ5', '',
          f'900 Pa, all 19 ratios. Window [{opt.start:g}, {opt.end:g}) s. Low={opt.low_pct:g}% and High={opt.high_pct:g}% of each case P95. Entry is primary; Valley is diagnostic. {19-failures}/19 Entry cases OK.', '',
          'summary.csv: one Entry row per case, all three metrics. valley_summary.csv: same metrics using Valley times. episodes.csv: complete and incomplete episodes, Entry/Valley/exit times, thresholds and selection flags. periods.csv and metric_terms.csv retain all adjacent intervals and all Jitter/RAP/PPQ5 calculation terms. No short-period deletion or event merging beyond hysteresis.', '',
          'SciencePlots science+ieee+no-latex is applied to every PNG/PDF. No titles or legends. Full-window and final-50-ms panels have Low/High horizontal lines with numeric labels in mL/s and black x marks for Entries. Comparison plots use Entry metrics. Figure identity is given by filenames.', '',
          'The unmodified numerical kernels from analyze_direct_valley_jitter.py are reused. Its default High is 20%; this batch explicitly uses High=50% following the latest specified hysteresis settings. This differs from 50% prominence clarity. Source data and prior results are unchanged.', '',
          'Command:', '', '    '+' '.join(metadata['command'])]
    (out/'report.md').write_text('\n'.join(text)+'\n')
    print(f'Saved {19-failures}/19 cases to {out}')
    return 1 if failures else 0


if __name__=='__main__':
    raise SystemExit(main())
