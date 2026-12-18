"""Patient bilateral X amplitudes and comparison with unchanged RMS.py results."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import RMS

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_csv(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def amplitude_metrics(left, right):
    """Same std(ddof=0) and default linear percentiles as RMS.py; no preprocessing."""
    left, right = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    if left.ndim != 1 or left.shape != right.shape or len(left) < 2:
        raise ValueError('need at least two paired samples')
    if not np.isfinite(left).all() or not np.isfinite(right).all():
        raise ValueError('nonfinite displacement; no filling or row deletion')
    rms_left, rms_right = float(np.std(left, ddof=0)), float(np.std(right, ddof=0))
    amp_left = float(np.percentile(left,95)-np.percentile(left,5))
    amp_right = float(np.percentile(right,95)-np.percentile(right,5))
    return dict(mean_left=float(np.mean(left)), mean_right=float(np.mean(right)),
                rms_left=rms_left, rms_right=rms_right,
                rms_ratio_right_left=rms_right/rms_left if rms_left>0 else float('nan'),
                rms_ratio_left_right=rms_left/rms_right if rms_right>0 else float('nan'),
                p95_p5_left=amp_left, p95_p5_right=amp_right,
                p95_p5_ratio_right_left=amp_right/amp_left if amp_left>0 else float('nan'),
                status='OK' if rms_left>0 and rms_right>0 and amp_left>0 else 'ZERO_DENOMINATOR')


def load_patient(path, start_frame):
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader=csv.DictReader(stream)
        required={'frame','left_ux','right_ux'}
        if not reader.fieldnames or not required <= set(reader.fieldnames) or len(set(reader.fieldnames))!=len(reader.fieldnames):
            raise ValueError('require unique frame,left_ux,right_ux columns')
        columns=reader.fieldnames
        rows=list(reader)
    if not rows:
        raise ValueError('empty CSV')
    frames=[]
    for index,row in enumerate(rows,2):
        try:
            frame=float(row['frame'])
        except (ValueError,TypeError):
            raise ValueError(f'invalid frame at CSV row {index}') from None
        if not np.isfinite(frame) or frame<0 or frame!=int(frame):
            raise ValueError(f'invalid frame at CSV row {index}')
        frames.append(int(frame))
    frames=np.array(frames,dtype=np.int64)
    if np.any(np.diff(frames)<=0):
        raise ValueError('frames must be unique and strictly increasing; not sorted automatically')
    selected=frames>=start_frame
    if not selected.any():
        raise ValueError('no frames at or after requested start')
    missing=[]
    arrays=[]
    for column in ('left_ux','right_ux'):
        values=[]
        for index,(row,frame) in enumerate(zip(rows,frames),2):
            raw=row[column]
            try:
                value=float(raw)
            except (ValueError,TypeError):
                value=float('nan')
            if not np.isfinite(value):
                missing.append(dict(csv_row=index,frame=int(frame),column=column,raw_value=raw,
                                    inside_analysis=bool(frame>=start_frame)))
            values.append(value)
        arrays.append(np.array(values))
    expected=np.arange(start_frame,int(frames[-1])+1)
    missing_frames=np.setdiff1d(expected,frames[selected])
    time_start,time_end=None,None
    if 'time_sec' in columns:
        for name,index in (('start',np.flatnonzero(selected)[0]),('end',len(rows)-1)):
            try: value=float(rows[index]['time_sec'])
            except (ValueError,TypeError): value=float('nan')
            if name=='start': time_start=value
            else: time_end=value
    manual=sum(rows[i].get('is_manual_frame')=='1' for i in np.flatnonzero(selected)) if 'is_manual_frame' in columns else None
    info=dict(columns=columns,source_frames=len(rows),source_start_frame=int(frames[0]),source_end_frame=int(frames[-1]),
              requested_start_frame=start_frame,start_frame=int(frames[selected][0]),end_frame=int(frames[-1]),
              used_frames=int(selected.sum()),missing_frame_ids=missing_frames.tolist(),
              missing_displacement_values=len(missing),analysis_missing_displacement_values=sum(m['inside_analysis'] for m in missing),
              csv_time_start_sec=time_start,csv_time_end_sec=time_end,
              manual_frames_in_analysis=manual,provided_interpolated_frames_in_analysis=int(selected.sum())-manual if manual is not None else None)
    return frames,arrays[0],arrays[1],selected,missing,info


def plot_patient(path, frames, left, right, selected, metrics, start_frame):
    fig,axes=plt.subplots(2,1,figsize=(13,7),layout='constrained')
    axes[0].plot(frames,left,lw=.9,label='Left X (provided CSV)')
    axes[0].plot(frames,right,lw=.9,label='Right X (provided CSV)')
    axes[0].axvspan(start_frame,frames[-1],color='gold',alpha=.18,label='Analysis interval')
    axes[0].axvline(start_frame,color='0.3',ls='--',lw=.8)
    axes[0].set(title=f'Provided X displacements; analysis starts at frame {start_frame}',xlim=(frames[0],frames[-1]))
    axes[1].plot(frames[selected],left[selected]-metrics['mean_left'],lw=.9,label='Left X minus analysis mean')
    axes[1].plot(frames[selected],right[selected]-metrics['mean_right'],lw=.9,label='Right X minus analysis mean')
    axes[1].axhline(0,color='0.5',lw=.5)
    axes[1].set(xlim=(frames[selected][0],frames[-1]),title=f"Mean-removed analysis samples; RMS Right/Left = {metrics['rms_ratio_right_left']:.6f}")
    for ax in axes:
        ax.set(xlabel='Frame',ylabel='X displacement [pixel]')
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    fig.savefig(path,dpi=180)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=ROOT/'input/manual_points_bilateral_interpolated.csv')
    parser.add_argument('--archive',type=Path,default=RMS.DEFAULT_ARCHIVE)
    parser.add_argument('--start-frame',type=int,default=250)
    parser.add_argument('--out-dir',type=Path,required=True)
    opt=parser.parse_args()
    if opt.start_frame<0: parser.error('start frame must be nonnegative')
    source=opt.input.resolve()
    out=opt.out_dir.resolve()
    if source==out or out in source.parents or out==opt.archive.resolve() or opt.archive.resolve() in out.parents:
        parser.error('output must be outside source locations')
    source_hash, rms_hash=digest(source),digest(RMS.__file__)
    frames,left,right,selected,missing,info=load_patient(source,opt.start_frame)
    out.mkdir(parents=True,exist_ok=False)
    write_csv(out/'patient_missing_values.csv',missing,['csv_row','frame','column','raw_value','inside_analysis'])
    (out/'input_validation.json').write_text(json.dumps(info,indent=2))
    if info['missing_frame_ids'] or info['analysis_missing_displacement_values']:
        (out/'report.md').write_text('Analysis stopped: missing frames or invalid displacement values in the analysis interval. See input_validation.json and patient_missing_values.csv. No samples were filled or removed.\n')
        raise ValueError('missing analysis data; recorded in output; no imputation')
    metrics=amplitude_metrics(left[selected],right[selected])
    patient=dict(source='patient',case_id=source.stem,start_frame=info['start_frame'],end_frame=info['end_frame'],
                 used_frames=info['used_frames'],signal_left='left_ux',signal_right='right_ux',unit='pixel',ddof=0,
                 **metrics,missing_values=info['analysis_missing_displacement_values'])
    write_csv(out/'patient_amplitude_summary.csv',[patient])
    plot_patient(out/'patient_x_displacement_timeseries.png',frames,left,right,selected,metrics,opt.start_frame)
    simulations=[]
    inputs=[dict(source='patient',path=str(source),sha256=source_hash)]
    for number in range(10,101,5):
        case=f'r{number//100}p{number%100:02d}_P900'
        path=opt.archive/case/'snapshot/dat/displace_xy.dat'
        common=dict(source='simulation',case_id=case,stiffness_ratio=number/100,pressure_pa=900,
                    start_s=.5,end_s=1.,end_inclusive=False,signal_left='uyL',signal_right='uyR',unit='mm',ddof=0)
        try:
            original_hash=digest(path)
            original_rms,original_percentile=RMS.calc_amplitude_ratio(path,start=.5,end=1.)
            data=np.loadtxt(path,comments='#',ndmin=2)
            mask=(data[:,0]>=.5)&(data[:,0]<1.)
            result=amplitude_metrics(data[mask,2],data[mask,4])
            if not np.allclose([result['rms_ratio_right_left'],result['p95_p5_ratio_right_left']],
                               [original_rms,original_percentile],rtol=0,atol=0,equal_nan=True):
                raise RuntimeError('new metrics disagree with unchanged RMS.py')
            if digest(path)!=original_hash: raise RuntimeError('source changed')
            simulations.append(dict(common,used_frames=int(mask.sum()),**result,error=''))
            inputs.append(dict(source='simulation',case_id=case,path=str(path.resolve()),sha256=original_hash))
        except (OSError,ValueError) as exc:
            simulations.append(dict(common,status='FAILED',error=str(exc)))
    write_csv(out/'simulation_amplitude_summary.csv',simulations)
    write_csv(out/'amplitude_comparison.csv',[patient,*simulations])
    write_csv(out/'inputs.csv',inputs)
    fig,axes=plt.subplots(2,1,figsize=(11,8),sharex=True,layout='constrained')
    for ax,key,label in zip(axes,('rms_ratio_right_left','p95_p5_ratio_right_left'),('RMS Right / Left','P95-P5 Right / Left')):
        ax.plot([r['stiffness_ratio'] for r in simulations],[r.get(key,np.nan) for r in simulations],'o-',lw=1,label='Simulation: uyL, uyR; [0.5, 1.0) s')
        if np.isfinite(patient[key]):
            ax.axhline(patient[key],color='tab:red',ls='--',label=f"Patient: left_ux, right_ux; frames {info['start_frame']}–{info['end_frame']}; ratio={patient[key]:.4f}")
        ax.set(ylabel=label+' [dimensionless]')
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    axes[-1].set(xlabel='Simulation stiffness ratio r',xticks=np.arange(.1,1.01,.05))
    fig.savefig(out/'patient_simulation_amplitude_comparison.png',dpi=180)
    plt.close(fig)
    if digest(source)!=source_hash or digest(RMS.__file__)!=rms_hash:
        raise RuntimeError('patient source or original RMS.py changed')
    (out/'metadata.json').write_text(json.dumps(dict(patient_input=str(source),patient_input_sha256=source_hash,
        original_rms_code_sha256=rms_hash,adapter_sha256=digest(__file__),command=[sys.executable,*sys.argv],
        numpy_version=np.__version__,patient_selection=f'frame >= {opt.start_frame} through final frame inclusive; every provided frame has equal weight',
        rms_definition='np.std(values, ddof=0): mean removed internally; not RMS about the original zero',
        percentile_definition='np.percentile(values,95)-np.percentile(values,5); NumPy default linear method',
        simulation_definition='Unchanged RMS.calc_amplitude_ratio, columns 2 and 4 (uyL,uyR), time >=0.5 and <1.0 s',
        preprocessing='No new interpolation, smoothing, detrending or coordinate remapping; use provided interpolated CSV',
        axes_note='Patient image X and simulation Y are explicitly labelled; anatomical coordinate correspondence is not established by the amplitude formula.',
        source_hashes_unchanged=True),indent=2))
    failures=sum(r['status']=='FAILED' for r in simulations)
    report=['# Patient bilateral amplitude analysis','',
            f"Patient CSV: {source.name}; frames {info['start_frame']}–{info['end_frame']} inclusive; {info['used_frames']} paired samples. Units: pixel. Selected columns: left_ux,right_ux. Missing selected displacements: {info['analysis_missing_displacement_values']}; missing selected frames: {len(info['missing_frame_ids'])}.", '',
            f"Provided manual/interpolated frame counts: {info['manual_frames_in_analysis']}/{info['provided_interpolated_frames_in_analysis']}. The provided interpolation is retained without further interpolation. CSV time_sec is preserved in validation metadata; all selection and waveform axes use frame IDs, without assuming an acquisition frame rate.", '',
            f"Left RMS={metrics['rms_left']:.9g} pixel; Right RMS={metrics['rms_right']:.9g} pixel. RMS Right/Left={metrics['rms_ratio_right_left']:.9g}; RMS Left/Right={metrics['rms_ratio_left_right']:.9g}; P95-P5 Right/Left={metrics['p95_p5_ratio_right_left']:.9g}.", '',
            'np.std(ddof=0) subtracts the mean internally. Displacement offsets and sign reversal do not change these amplitudes. Percentile widths use the original RMS.py definition. Ratios have no units; a zero denominator yields NaN and a status flag.', '',
            f'Simulation comparison: {19-failures}/19 cases read, using the original RMS.py function unchanged. The separately reported ratios reproduce it exactly (zero numerical tolerance). The simulation window remains [0.5,1.0) s. Existing outputs and source data are not overwritten.', '',
            'Patient X and simulation Y are different named coordinate components; amplitude-ratio convention is identical (Right/Left), but anatomical direction equivalence requires knowledge of each coordinate system. Pixel/mm amplitudes are not directly compared; only dimensionless ratios are overlaid. The patient and simulation sample windows and interpolation differ.', '',
            'patient_amplitude_summary.csv: requested patient measurements. simulation_amplitude_summary.csv: 19 cases. amplitude_comparison.csv: patient and simulation rows with explicit source, components, units and interval metadata. patient_missing_values.csv records any invalid displacement without filling it.']
    (out/'report.md').write_text('\n'.join(report)+'\n')
    print(json.dumps(dict(start_frame=info['start_frame'],end_frame=info['end_frame'],used_frames=info['used_frames'],**metrics),ensure_ascii=False))
    print(f'Simulation baseline agreement: {19-failures}/19. Saved: {out}')
    return 1 if failures else 0


if __name__=='__main__':
    raise SystemExit(main())
