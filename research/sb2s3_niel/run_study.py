"""Isolated Geant4 primary-track / SR-NIEL exploratory Sb2S3 calculation.

Run with PYTHONPATH=python .mamba/env/bin/python research/sb2s3_niel/run_study.py.
Does not modify the Geant4 executable, scorer, history, or historical runs.
"""
from __future__ import annotations

import bisect
import csv
import json
import math
import re
import subprocess
from pathlib import Path
from pvspace.cli import _geant4_environment, summarise_result

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
SIM = PROJECT / 'build/perovskite-sim'
N = 1000
SEED = 101
THICKNESS_NM = 500.0
TABLE = HERE / 'sr_niel_20ev_table.html'


def load_table(path=TABLE):
    html = path.read_text(encoding='utf-8')
    assert 'Sb<SUB>2</SUB>S<SUB>3</SUB>' in html and '20.00; 20.00' in html
    assert 'Only Coulomb' in html
    rows = re.findall(r'<tr><td align="right">([^<]+)</td><td align="right">([^<]+)</td>', html, re.I)
    result = sorted((float(e), float(s)) for e, s in rows)
    if not result or len({e for e, _ in result}) != len(result):
        raise ValueError('SR-NIEL table missing or contains duplicate energies')
    return result


def interpolate(table, energy):
    """Linear interpolation within the table only; return None if uncovered."""
    energies = [row[0] for row in table]
    if energy < energies[0] or energy > energies[-1] * (1 + 1e-12):
        return None
    if energy >= energies[-1]:
        return table[-1][1]
    i = bisect.bisect_right(energies, energy)
    if i == 0:
        return table[0][1]
    e0, y0 = table[i-1]
    e1, y1 = table[i]
    return y0 + (y1-y0) * (energy-e0) / (e1-e0)


def estimate(run_dir, table, n):
    # Each event's sum has units MeV cm²/g after dividing length by thickness.
    scores = [0.0] * n
    safe = [0.0] * n
    path_low = path_uncovered = path_all = 0.0
    depth = [0.0] * 50
    seen = set()
    rows_read = 0
    for path in sorted(run_dir.glob('transport_nt_steps_t*.csv')):
        with path.open(encoding='utf-8', newline='') as stream:
            for row in csv.reader(line for line in stream if not line.startswith('#')):
                event, track, layer = map(int, row[:3])
                if track != 1 or layer != 2:
                    continue
                if not 0 <= event < n:
                    raise ValueError(f'Unexpected event: {event}')
                seen.add(event)
                length = float(row[6])
                if length <= 0:
                    continue
                rows_read += 1
                energy = (float(row[11]) + float(row[12])) / 2.0
                path_all += length
                value = interpolate(table, energy)
                if value is None:
                    path_uncovered += length
                    continue
                contribution = value * length / THICKNESS_NM
                scores[event] += contribution
                if energy >= 0.05:
                    safe[event] += contribution
                else:
                    path_low += length
                local_depth = float(row[5]) - 200.0
                index = max(0, min(49, int(local_depth/10)))
                depth[index] += contribution/n
    if rows_read == 0 or not seen:
        raise ValueError(f'No sampled absorber tracks in {run_dir}')
    def mean_se(values):
        mean = sum(values)/n
        se = math.sqrt(sum((x-mean)**2 for x in values)/(n*(n-1))) if n>1 else None
        return mean, se
    average, se = mean_se(scores)
    high, high_se = mean_se(safe)
    return {'events':n,'events_reaching_absorber':len(seen),'step_rows':rows_read,
            'coefficient_MeV_cm2_g':average,'standard_error':se,
            'coefficient_above_50keV':high,'standard_error_above_50keV':high_se,
            'coefficient_below_50keV':average-high,
            'fraction_path_below_50keV':path_low/path_all,
            'fraction_path_outside_table':path_uncovered/path_all,
            'dose_at_1e12_MeV_g':average*1e12}, depth


def config(energy):
    return {'name': f'sb2s3_sr_niel_pilot_{energy}keV',
            'materials_file':str(HERE/'materials_snapshot.json'),
            'layers':[{'name':'Au','material':'Au','thickness_nm':80},
                      {'name':'Spiro-OMeTAD','material':'Spiro_OMeTAD','thickness_nm':120},
                      {'name':'absorber','material':'Sb2S3','thickness_nm':500},
                      {'name':'CdS','material':'CdS','thickness_nm':50},
                      {'name':'FTO','material':'FTO','thickness_nm':500}],
            'particle':{'name':'proton','energy_MeV':energy/1000,'direction':[0,0,1]},
            'events':N, 'physics_list':'QGSP_BIC_AllHP', 'production_cut_nm':1.0,
            'max_step_nm':1.0, 'adaptive_step_by_depth_bin':True, 'depth_bins':100,
            'track_sample_events':N, 'diagnostic_niel':True,
            'metadata':{'study':'isolated research pilot; SR-NIEL postprocessing of primary proton tracks',
                        'assumptions':'20 eV for Sb and S, not measured; no glass or SnO2'}}


def main():
    table = load_table()
    table_min, table_max = table[0][0], table[-1][0]
    if table_min > .0001 or table_max < .3:
        raise ValueError('Insufficient SR-NIEL energy table')
    with (HERE/'sr_niel_20ev_table.csv').open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f); w.writerow(['energy_MeV','niel_MeV_cm2_g']); w.writerows(table)
    results = []
    env = _geant4_environment()
    for energy in (100, 300):
        label = f'proton_{energy}keV'
        out = HERE/'runs'/label
        if out.exists():
            raise FileExistsError(f'Refusing to overwrite previous calculation: {out}')
        out.parent.mkdir(parents=True, exist_ok=True)
        cfgfile = HERE/f'{label}.json'
        cfgfile.write_text(json.dumps(config(energy), indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
        print('Running Geant4', label, flush=True)
        with (HERE/f'{label}.log').open('w', encoding='utf-8') as log:
            subprocess.run([str(SIM), '--config', str(cfgfile), '--output', str(out), '--threads','6','--seed',str(SEED)],
                           stdout=log, stderr=subprocess.STDOUT, cwd=HERE, env=env, check=True)
        summarise_result(out)
        print('Scoring sampled tracks', label, flush=True)
        result, depth = estimate(out, table, N)
        result.update(energy_keV=energy,seed=SEED,threshold_eV=20,
                      table_min_MeV=table_min,table_max_MeV=table_max)
        results.append(result)
        (HERE/'results.json').write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
        with (HERE/f'depth_{energy}keV.csv').open('w', encoding='utf-8', newline='') as f:
            w=csv.writer(f);w.writerow(['depth_nm','coefficient_per_10nm_MeV_cm2_g'])
            w.writerows((5+10*i,value) for i,value in enumerate(depth))
        print(json.dumps(result,ensure_ascii=False),flush=True)


if __name__ == '__main__':
    main()
