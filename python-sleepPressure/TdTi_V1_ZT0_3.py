"""V1 07:00-10:00 Process S / Td-Ti fit, adapted from TdTi_calc.py.

Inputs: EDF second channel, 400 Hz, and matching *_scores.tsv files.
See README.txt for alignment, normalization and retained fitting conventions.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mne
import numpy as np
import pandas as pd
import scipy
from scipy.signal import welch
from scipy.stats import gaussian_kde

FS = 400
EPOCH_SEC = 10
SAMPLES_PER_EPOCH = FS * EPOCH_SEC
WINDOW_SEC = 10800
BIN_SEC = 1200
STAGE_WAKE, STAGE_NREM, STAGE_REM = 1, 2, 3
STATE_MAP = {1: 1, 2: 2, 3: 3, 129: 1, 130: 2, 131: 3}
DEFAULT_EXCLUDE = {'260910', '260915'}
DEFAULT_DATA = Path(r'G:\My Drive\0. Research\2026\2610xx ZT0-3 Halogen PBM_controlled\Visual cortex')


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def read_header(path):
    with open(path, 'rb') as stream:
        h = stream.read(256)
        ns = int(h[252:256])
        rest = stream.read(ns * 256)
    start = datetime.strptime(h[168:176].decode() + ' ' + h[176:184].decode(), '%d.%m.%y %H.%M.%S')
    nrec, dur = int(h[236:244]), float(h[244:252])
    fields, offset = {}, 0
    for name, width in [('label',16),('transducer',80),('unit',8),('pmin',8),('pmax',8),('dmin',8),('dmax',8),('prefilter',80),('samples',8),('reserved',32)]:
        fields[name] = [rest[offset+i*width:offset+(i+1)*width].decode().strip() for i in range(ns)]
        offset += ns * width
    samples = np.array(fields['samples'], dtype=int)
    expected = int(h[184:192]) + int(samples.sum()) * nrec * 2
    if path.stat().st_size != expected:
        raise ValueError(f'EDF size mismatch: {path.name}')
    if h[192:236].decode().strip() != 'EDF+C':
        raise ValueError('Expected continuous EDF+; discontinuous EDF requires gap-aware alignment')
    return dict(start=start, nrecords=nrec, record_seconds=dur, header_bytes=int(h[184:192]), fields=fields, samples_per_record=samples, ns=ns)


def read_scores(path):
    with open(path, encoding='utf-8-sig', newline='') as stream:
        lines = list(csv.reader(stream, delimiter='\t'))
    header = next(i for i,r in enumerate(lines) if r and r[0].strip() == 'Date' and 'User_0_Numeric' in r)
    names = [v.strip() for v in lines[header]]
    rows = [r for r in lines[header+1:] if r and r[0].strip()]
    col = lambda name: names.index(name)
    codes = np.array([int(float(r[col('User_0_Numeric')])) for r in rows])
    unknown = set(codes) - set(STATE_MAP)
    if unknown:
        raise ValueError(f'Unknown score codes: {sorted(unknown)}')
    stages = np.array([STATE_MAP[int(c)] for c in codes])
    displayed = [datetime.strptime(r[col('Date')].strip()+' '+r[col('Time')].strip(), '%m/%d/%Y %H:%M:%S') for r in rows]
    serial = [datetime(1899,12,30) + timedelta(days=float(r[col('Time Stamp')])) for r in rows]
    # Infer the integer-hour offset from the two clocks in this same file.
    # These exports give +9 h. MNE's EDF datetime is kept as header wall time;
    # do NOT convert its artificial UTC tag into Korea time a second time.
    offsets = np.array([(d-s).total_seconds()/3600 for d,s in zip(displayed,serial)])
    tz_hours = int(round(float(np.median(offsets))))
    converted = [s + timedelta(hours=tz_hours) for s in serial]
    if any(t.replace(microsecond=0) != d for t,d in zip(converted,displayed)):
        raise ValueError('Numeric timestamps disagree with displayed local dates/times')
    elapsed = np.array([float(r[col('Time from Start')]) for r in rows])
    if not np.allclose(np.diff(elapsed), EPOCH_SEC, atol=1e-7, rtol=0):
        raise ValueError('Missing, duplicated or non-10-second score epochs')
    origin = converted[0] - timedelta(seconds=float(elapsed[0]))
    times = [origin + timedelta(seconds=float(v)) for v in elapsed]
    residual = max(abs((a-b).total_seconds()) for a,b in zip(times,converted))
    if residual > 0.001:
        raise ValueError('Absolute and relative score clocks disagree by >1 ms')
    return dict(codes=codes, stages=stages, times=times, timezone_hours=tz_hours, clock_residual_s=residual, rows=len(rows), header_row=header+1)


def load_data(edf_path, score_path):
    h = read_header(edf_path)
    raw = mne.io.read_raw_edf(edf_path, preload=False, verbose=False)
    if len(raw.ch_names) < 2 or raw.info['sfreq'] != FS:
        raise ValueError('Expected second EEG channel at 400 Hz')
    if raw.n_times != WINDOW_SEC * FS or h['nrecords'] * h['record_seconds'] != WINDOW_SEC:
        raise ValueError('Expected exactly three hours of EEG')
    if h['start'].time() != datetime.strptime('07:00:00','%H:%M:%S').time():
        raise ValueError('EDF must start at 07:00 local header time')
    if raw.info['meas_date'].replace(tzinfo=None) != h['start'] or raw.first_time != 0:
        raise ValueError('EDF header and reader onset differ')
    if h['samples_per_record'][1] / h['record_seconds'] != FS:
        raise ValueError('Second channel native sample rate is not 400 Hz')
    score = read_scores(score_path)
    offset = np.array([(t-h['start']).total_seconds() for t in score['times']])
    starts = np.rint(offset * FS).astype(np.int64)
    ends = starts + SAMPLES_PER_EPOCH
    keep = (starts >= 0) & (ends <= raw.n_times)
    if not keep.any():
        raise ValueError('No complete score epochs overlap the EDF')
    starts, ends, offset = starts[keep], ends[keep], offset[keep]
    if not np.all(np.diff(starts) == SAMPLES_PER_EPOCH):
        raise ValueError('Kept epochs are not contiguous; do not compress time gaps')
    eeg = raw.get_data(picks=[1])[0]
    if not np.all(np.isfinite(eeg)):
        raise ValueError('EEG contains NaN/Inf')
    # Independent decoder spot-check of second-channel digital -> physical values.
    stride = int(h['samples_per_record'].sum())
    ch_offset = int(h['samples_per_record'][0])
    with open(edf_path, 'rb') as stream:
        stream.seek(h['header_bytes'] + 2*ch_offset)
        digital = np.frombuffer(stream.read(64), dtype='<i2').astype(float)
    f = h['fields']
    gain = (float(f['pmax'][1])-float(f['pmin'][1]))/(float(f['dmax'][1])-float(f['dmin'][1]))
    if f['unit'][1] != 'uV':
        raise ValueError('Expected uV EDF physical units')
    independent = (digital-float(f['dmin'][1]))*gain+float(f['pmin'][1])
    np.testing.assert_allclose(eeg[:32], independent*1e-6, rtol=1e-11, atol=1e-15)
    epochs = eeg[starts[0]:ends[-1]].reshape(len(starts), SAMPLES_PER_EPOCH)
    bins = np.floor((offset + EPOCH_SEC/2) / BIN_SEC).astype(int)
    if np.any((bins < 0) | (bins >= 9)):
        raise ValueError('Epoch assigned outside the nine clock-time bins')
    times = [t for t,k in zip(score['times'],keep) if k]
    epoch_frame = pd.DataFrame(dict(score_row=np.flatnonzero(keep)+score['header_row']+1,
        epoch_start_local=[t.isoformat(timespec='microseconds') for t in times],
        edf_offset_s=offset, start_sample_0based=starts,
        sample_rounding_error_s=starts/FS-offset,
        raw_score=score['codes'][keep], stage=score['stages'][keep],
        original_flag_128=score['codes'][keep]>=128, bin_20min=bins+1))
    qc = dict(edf_file=edf_path.name, score_file=score_path.name, edf_start=h['start'].isoformat(),
        edf_end=(h['start']+timedelta(seconds=WINDOW_SEC)).isoformat(), channel=raw.ch_names[1],
        sample_rate_hz=FS, edf_samples=int(raw.n_times), source_score_rows=score['rows'],
        retained_epochs=int(keep.sum()), excluded_score_rows=int((~keep).sum()),
        retained_duration_s=int(keep.sum())*EPOCH_SEC, leading_trim_s=float(starts[0]/FS),
        trailing_trim_s=float((raw.n_times-ends[-1])/FS),
        timestamp_timezone_offset_h=score['timezone_hours'], timestamp_residual_s=score['clock_residual_s'],
        max_sample_rounding_error_s=float(np.max(np.abs(starts/FS-offset))),
        flag_128_epochs_retained=int((score['codes'][keep]>=128).sum()),
        independent_edf_decode_check='passed', edf_sha256=sha256(edf_path), score_sha256=sha256(score_path))
    raw.close()
    return epochs, epoch_frame, qc


def preprocess_delta_power(epochs):
    # Same numerical Welch settings as original scipy.signal.welch(..., nperseg=800).
    freqs, psd = welch(epochs, fs=FS, window='hann', nperseg=800, noverlap=400,
        nfft=800, detrend='constant', return_onesided=True, scaling='density', axis=-1, average='mean')
    delta = psd[:, (freqs>=0.5) & (freqs<=4.0)].sum(axis=1)
    # Preserve the original PSD-bin SUM (no multiplication by df=0.5 Hz).
    # This is not a physical band-power integral; the constant factor cancels in Td/Ti.
    f_one, p_one = welch(epochs[0], FS, nperseg=FS*2)
    reference = p_one[(f_one>=0.5)&(f_one<=4.0)].sum()
    np.testing.assert_allclose(delta[0], reference, rtol=1e-12, atol=0)
    if not np.all(np.isfinite(delta)) or np.max(delta) <= 0:
        raise ValueError('Invalid delta-power sequence')
    threshold = float(np.percentile(delta,99.5))
    valid = delta <= threshold
    return delta, valid, threshold


def calculate_parameters(delta, stages, valid):
    nrem = delta[(stages==STAGE_NREM)&valid]
    rem = delta[(stages==STAGE_REM)&valid]
    if len(nrem) < 2:
        raise ValueError('Insufficient valid NREM for fitting')
    ua = float(np.percentile(nrem,99))
    if len(rem) > 10:
        x = np.linspace(0,ua,1000)
        difference = gaussian_kde(nrem)(x) - gaussian_kde(rem)(x)
        crossings = np.argwhere(np.diff(np.sign(difference))).ravel()
        if len(crossings):
            la, la_method = float(x[crossings[0]]), 'first_KDE_intersection'
        else:
            la, la_method = float(np.percentile(rem,50)), 'fallback_REM_median'
    else:
        la, la_method = 0.0, 'fallback_zero_insufficient_REM'
    s0 = float(np.median(nrem[:120]))
    return ua, la, s0, la_method


def simulate_process_s(stages, ua, la, s0, ti, td):
    s = np.zeros(len(stages))
    s[0] = s0
    inc, dec = np.exp(-EPOCH_SEC/(ti*3600)), np.exp(-EPOCH_SEC/(td*3600))
    for t in range(len(stages)-1):
        s[t+1] = la+(s[t]-la)*dec if stages[t]==STAGE_NREM else ua-(ua-s[t])*inc
    return s


def grid_costs(stages, bins, nrem_valid, targets, ua, la, s0, tis, tds):
    ti, td = np.meshgrid(tis,tds,indexing='ij')
    ti,td = ti.ravel(),td.ravel()
    inc,dec = np.exp(-EPOCH_SEC/(ti*3600)),np.exp(-EPOCH_SEC/(td*3600))
    s = np.full(len(ti),s0)
    sums = np.zeros((len(ti),9))
    counts = np.bincount(bins[nrem_valid],minlength=9)
    for i in range(len(stages)):
        if nrem_valid[i]:
            sums[:,bins[i]] += s
        if i < len(stages)-1:
            s = la+(s-la)*dec if stages[i]==STAGE_NREM else ua-(ua-s)*inc
    active = counts > 0
    predicted = sums[:,active]/counts[active]
    costs = np.mean((predicted-targets[active])**2,axis=1)
    return ti,td,costs


def optimize_parameters(stages, bins, nrem_valid, targets, ua, la, s0):
    # Keep both grids and the strict-improvement selection from TdTi_calc.py.
    ti,td,cost = grid_costs(stages,bins,nrem_valid,targets,ua,la,s0,
        np.arange(1,26,1.0),np.arange(1,8,0.25))
    c = int(np.argmin(cost))
    coarse_ti,coarse_td = float(ti[c]),float(td[c])
    best = (coarse_ti,coarse_td,float(cost[c]))
    coarse = pd.DataFrame(dict(pass_name='coarse',Ti_h=ti,Td_h=td,MSE=cost))
    ti_f = np.arange(max(1,coarse_ti-2),coarse_ti+2.1,0.1)
    td_f = np.arange(max(1,coarse_td-2),coarse_td+2.1,0.1)
    ti,td,cost = grid_costs(stages,bins,nrem_valid,targets,ua,la,s0,ti_f,td_f)
    c = int(np.argmin(cost))
    if cost[c] < best[2]:
        best = (float(ti[c]),float(td[c]),float(cost[c]))
    fine = pd.DataFrame(dict(pass_name='fine',Ti_h=ti,Td_h=td,MSE=cost))
    bounds = dict(Ti_fine_min_h=float(ti_f[0]),Ti_fine_max_h=float(ti_f[-1]),
        Td_fine_min_h=float(td_f[0]),Td_fine_max_h=float(td_f[-1]))
    flags = []
    for name,value,lo,hi in [('Ti',best[0],ti_f[0],ti_f[-1]),('Td',best[1],td_f[0],td_f[-1])]:
        if np.isclose(value,lo,atol=1e-8): flags.append(name+'_at_lower_search_edge')
        if np.isclose(value,hi,atol=1e-8): flags.append(name+'_at_upper_search_edge')
    return best,pd.concat([coarse,fine],ignore_index=True),bounds,flags


def process_file(edf_path,score_path,out):
    epochs, frame, qc = load_data(edf_path,score_path)
    delta,valid,threshold = preprocess_delta_power(epochs)
    stages,bins = frame.stage.to_numpy(),frame.bin_20min.to_numpy()-1
    nrem_valid = (stages==STAGE_NREM)&valid
    norm = float(delta[nrem_valid].mean())
    targets = np.array([np.median(delta[nrem_valid&(bins==i)]) if np.any(nrem_valid&(bins==i)) else np.nan for i in range(9)])
    if not np.any(np.isfinite(targets)):
        raise ValueError('No valid NREM bins')
    ua,la,s0,la_method = calculate_parameters(delta,stages,valid)
    best,grid,bounds,flags = optimize_parameters(stages,bins,nrem_valid,targets,ua,la,s0)
    ti,td,mse = best
    trajectory = simulate_process_s(stages,ua,la,s0,ti,td)
    predicted = np.array([trajectory[nrem_valid&(bins==i)].mean() if np.any(nrem_valid&(bins==i)) else np.nan for i in range(9)])
    active = np.isfinite(targets)
    scalar_mse = float(np.mean((predicted[active]-targets[active])**2))
    np.testing.assert_allclose(scalar_mse,mse,rtol=1e-11,atol=0)
    # Additional representative candidate checks avoid validating only the chosen grid point.
    for check_ti,check_td in [(1.,1.),(10.,3.),(25.,7.75)]:
        ref = simulate_process_s(stages,ua,la,s0,check_ti,check_td)
        pred = np.array([ref[nrem_valid&(bins==i)].mean() for i in np.flatnonzero(active)])
        ref_cost = np.mean((pred-targets[active])**2)
        vector_cost = grid_costs(stages,bins,nrem_valid,targets,ua,la,s0,[check_ti],[check_td])[2][0]
        np.testing.assert_allclose(vector_cost,ref_cost,rtol=1e-11,atol=0)
    denom = np.sum((targets[active]-targets[active].mean())**2)
    r2 = float(1-np.sum((predicted[active]-targets[active])**2)/denom) if denom>0 else float('nan')
    if np.isfinite(r2) and r2 < 0: flags.append('negative_bin_R2')
    if la_method != 'first_KDE_intersection': flags.append(la_method)
    if not la < s0 < ua: flags.append('S0_outside_asymptotes')
    flat = int(np.sum(np.std(epochs,axis=1)==0))
    if flat: flags.append('flat_EEG_epochs')
    frame['delta_psd_sum_V2_per_Hz'] = delta
    frame['valid_delta'] = valid
    frame['delta_normalized'] = delta/norm
    frame['process_s_normalized'] = trajectory/norm
    frame['used_in_fit'] = nrem_valid
    stem=edf_path.stem
    frame.to_csv(out/'epochs'/f'{stem}_epochs.csv',index=False,encoding='utf-8-sig')
    bin_frame = pd.DataFrame(dict(File=stem,bin_20min=np.arange(1,10),
        start_local=[f'{7+i//3:02d}:{i%3*20:02d}:00' for i in range(9)],
        end_local=[f'{7+(i+1)//3:02d}:{(i+1)%3*20:02d}:00' for i in range(9)],
        total_epochs=np.bincount(bins,minlength=9),
        valid_nrem_epochs=np.bincount(bins[nrem_valid],minlength=9),
        observed_nrem_median_normalized=targets/norm,
        modeled_nrem_mean_normalized=predicted/norm))
    grid['RMSE_normalized'] = np.sqrt(grid.MSE)/norm
    grid.to_csv(out/'search_grids'/f'{stem}_grid.csv',index=False,encoding='utf-8-sig')
    mouse,_,condition = stem.split('_')
    result = dict(Mouse=mouse,Condition=condition,File=stem,Td_h=td,Ti_h=ti,
        Fit_RMSE_normalized=float(np.sqrt(mse)/norm),Fit_R2_bins=r2,
        Epochs=len(frame),Valid_NREM_epochs=int(nrem_valid.sum()),
        Valid_REM_epochs=int(((stages==STAGE_REM)&valid).sum()),
        Delta_rejected_epochs=int((~valid).sum()),Flag128_epochs=int(frame.original_flag_128.sum()),
        Valid_fit_bins=int(active.sum()),Normalization_NREM_mean=norm,
        UA=ua,LA=la,S0=s0,LA_method=la_method,
        Ti_search_edge=any(x.startswith('Ti_at_') for x in flags),
        Td_search_edge=any(x.startswith('Td_at_') for x in flags),
        Flags='; '.join(flags),**bounds)
    qc.update(delta_artifact_threshold=threshold,flat_EEG_epochs=flat,
        scalar_vs_vector_grid_check='passed',welch_reference_check='passed',
        retained_bin_counts=np.bincount(bins,minlength=9).tolist(),
        empirical_and_model_use_same_valid_NREM=True)
    np.savez_compressed(out/'processed'/f'{stem}.npz',delta=delta,valid=valid,stages=stages,
        bins=bins,offset_seconds=frame.edf_offset_s.to_numpy(),process_s=trajectory,
        normalization=norm,targets=targets,predicted=predicted)
    print(f'{stem}: Td={td:.3f} h, Ti={ti:.3f} h, R2={r2:.3f}, flags={result["Flags"]}',flush=True)
    return result,bin_frame,qc,frame


def make_figures(results,frames,bin_frames,out):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    colors={'sham':'#52616B','stim':'#C65B33'}
    fig,axes=plt.subplots(6,2,figsize=(12,16),sharex=True)
    mice=sorted(results.Mouse.unique())
    for row,mouse in enumerate(mice):
        for col,condition in enumerate(['sham','stim']):
            ax=axes[row,col]
            r=results[(results.Mouse==mouse)&(results.Condition==condition)].iloc[0]
            f=frames[r.File]; b=bin_frames[r.File]
            ax.plot(f.edf_offset_s/3600+7,f.process_s_normalized,color=colors[condition],lw=1.7,label='Process S')
            x=7+(np.arange(9)+0.5)/3
            ax.scatter(x,b.observed_nrem_median_normalized,color='#20262B',s=22,zorder=3,label='Observed NREM median')
            ax.scatter(x,b.modeled_nrem_mean_normalized,facecolors='none',edgecolors=colors[condition],marker='s',s=32,zorder=4,label='Modeled NREM mean')
            title=f'{mouse} | {condition}   Td {r.Td_h:.2f} h   Ti {r.Ti_h:.2f} h'
            if r.Td_search_edge or r.Ti_search_edge: title+=' *'
            ax.set_title(title,loc='left',fontsize=9)
            ax.text(.98,.94,f'R² = {r.Fit_R2_bins:.2f}',transform=ax.transAxes,ha='right',va='top',fontsize=8)
            ax.set_xlim(7,10); ax.set_xticks([7,8,9,10]); ax.set_xticklabels(['07:00','08:00','09:00','10:00'])
            ax.grid(alpha=.18)
            if col==0: ax.set_ylabel('Normalized delta / Process S')
            if row==5: ax.set_xlabel('Local time')
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,.97),ncol=3,frameon=False)
    fig.suptitle('V1 ZT0–3 | Td / Ti fits | six paired mice',fontsize=16,y=.995)
    fig.text(.5,.008,'* Search-edge estimate. Normalized to each recording’s valid NREM mean.\n20-min bins; complete score-aligned epochs only; flagged scores decoded to their underlying state.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.035,1,.95))
    fig.savefig(out/'fit_overview.png',dpi=200)
    fig.savefig(out/'fit_overview.svg')
    plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(10,5))
    palette=plt.get_cmap('tab10')
    for ax,param in zip(axes,['Td','Ti']):
        for i,mouse in enumerate(mice):
            pair=results[results.Mouse==mouse].set_index('Condition').loc[['sham','stim']]
            ax.plot([0,1],pair[param+'_h'],color=palette(i),alpha=.8,lw=1.3,label=mouse)
            for j,(_,r) in enumerate(pair.iterrows()):
                ax.scatter(j,r[param+'_h'],marker='^' if r[param+'_search_edge'] else 'o',color=palette(i),s=55,zorder=3)
        ax.set_xticks([0,1],['Sham','Stim']);ax.set_xlim(-.25,1.25)
        ax.set_ylabel(f'{param} (hours)');ax.set_title(f'{param} paired estimates',loc='left')
        ax.grid(axis='y',alpha=.2)
    axes[1].legend(title='Mouse',bbox_to_anchor=(1.03,1),loc='upper left',frameon=False)
    fig.suptitle('V1 ZT0–3 | six paired mice',fontsize=15)
    fig.text(.44,.02,'Triangles mark search-edge estimates; no parameter-range expansion was performed.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.06,1,.94));fig.savefig(out/'paired_Td_Ti.png',dpi=220);fig.savefig(out/'paired_Td_Ti.svg');plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir',type=Path,default=DEFAULT_DATA)
    parser.add_argument('--edf-dir',type=Path)
    parser.add_argument('--scores-dir',type=Path)
    parser.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    edf_dir=args.edf_dir or args.data_dir/'edf'
    scores_dir=args.scores_dir or args.data_dir
    out=args.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    for sub in ['epochs','processed','search_grids']:(out/sub).mkdir(exist_ok=True)
    candidates=sorted(p for p in edf_dir.glob('*.edf') if p.stem.split('_')[0] not in DEFAULT_EXCLUDE)
    if len(candidates)!=12:raise ValueError(f'Expected 12 included EDFs, found {len(candidates)}')
    groups={}
    for p in candidates:
        mouse,region,cond=p.stem.split('_')
        if region!='V1' or cond not in ['sham','stim']:raise ValueError(p.name)
        groups.setdefault(mouse,set()).add(cond)
    if len(groups)!=6 or any(v!={'sham','stim'} for v in groups.values()):
        raise ValueError('Expected six complete sham/stim pairs')
    result_rows,all_bins,qc_rows,frames,bin_frames=[],[],[],{},{}
    for p in candidates:
        score_path=scores_dir/(p.stem+'_scores.tsv')
        if not score_path.is_file():raise FileNotFoundError(score_path)
        r,b,q,f=process_file(p,score_path,out)
        result_rows.append(r);all_bins.append(b);qc_rows.append(q);frames[p.stem]=f;bin_frames[p.stem]=b
    results=pd.DataFrame(result_rows).sort_values(['Mouse','Condition']).reset_index(drop=True)
    results.to_csv(out/'summary_results.csv',index=False,encoding='utf-8-sig')
    pd.concat(all_bins,ignore_index=True).to_csv(out/'bin_results.csv',index=False,encoding='utf-8-sig')
    paired=[]
    for mouse,g in results.groupby('Mouse'):
        g=g.set_index('Condition')
        row=dict(Mouse=mouse)
        for param in ['Td','Ti']:
            for cond in ['sham','stim']:row[f'{param}_{cond}_h']=g.loc[cond,f'{param}_h']
            row[f'{param}_stim_minus_sham_h']=row[f'{param}_stim_h']-row[f'{param}_sham_h']
            row[f'{param}_any_search_edge']=bool(g[param+'_search_edge'].any())
        paired.append(row)
    pd.DataFrame(paired).to_csv(out/'paired_results.csv',index=False,encoding='utf-8-sig')
    group=[]
    for cond,g in results.groupby('Condition'):
        for param in ['Td','Ti']:
            v=g[param+'_h'];group.append(dict(Condition=cond,Parameter=param,n=len(v),mean_h=v.mean(),SD_h=v.std(ddof=1),median_h=v.median(),search_edge_count=int(g[param+'_search_edge'].sum())))
    pd.DataFrame(group).to_csv(out/'group_summary.csv',index=False,encoding='utf-8-sig')
    make_figures(results,frames,bin_frames,out)
    metadata=dict(source_script='G:/My Drive/matlab/python-sleepPressure/TdTi_calc.py',
        excluded_mice=sorted(DEFAULT_EXCLUDE),included_mice=sorted(groups),
        settings=dict(channel_index_0based=1,fs_hz=FS,epoch_seconds=EPOCH_SEC,window='07:00–10:00 local header time',
            stage_map=STATE_MAP,flag_policy='Decode 129/130/131 to 1/2/3; do not exclude on flag alone',
            artifact_policy='Reject delta PSD sums above the selected-recording 99.5th percentile',
            bin_seconds=BIN_SEC,bin_assignment='epoch midpoint, fixed 07:00 clock origin, nine bins',
            objective='Equal-weight MSE: empirical valid-NREM median versus simulated mean on identical valid-NREM epochs',
            normalization='Each recording valid-NREM mean over the retained ZT0–3 interval; not a pre-stimulation baseline',
            parameters='UA: NREM 99th percentile; LA: first NREM/REM KDE intersection; S0: median of first 120 valid NREM epochs',
            search='Original 2-stage grid: Ti arange(1,26,1), Td arange(1,8,0.25); local +/-2h grids at 0.1h, minimum 1h',
            bounds_note='Fine grid can exceed coarse maxima; preserve original np.arange endpoint behavior',
            delta_convention='Sum Welch PSD bins 0.5–4 Hz without multiplying by delta-f; same as original script',
            rejected_power_epochs_keep_state_for_simulation=True),
        versions=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,mne=mne.__version__,matplotlib=matplotlib.__version__),
        verification='Independent EDF sample decoding, scalar Welch comparison, and scalar/grid objective comparison passed for all recordings',
        records=qc_rows)
    (out/'run_metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    pd.DataFrame(qc_rows).drop(columns=['retained_bin_counts']).to_csv(out/'alignment_QC.csv',index=False,encoding='utf-8-sig')
    print('\nCOMPLETE: 12 recordings, 6 pairs. Output:',out,flush=True)
    print(results[['Mouse','Condition','Td_h','Ti_h','Fit_R2_bins','Flags']].to_string(index=False),flush=True)


if __name__=='__main__':main()
