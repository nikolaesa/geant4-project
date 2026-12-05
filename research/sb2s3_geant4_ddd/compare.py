"""Compare a completed fixed-energy Geant4 coefficient with the paper.

No simulation, no SR-NIEL calculation, and no fit to the paper are performed.
"""
from __future__ import annotations
import csv
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
with (ROOT/'published_reference.json').open(encoding='utf-8') as f: ref=json.load(f)
with (ROOT/'fixed_energy_validated.csv').open(encoding='utf-8',newline='') as f:
    coefficients=list(csv.DictReader(f))

results=[]
for energy in (100,300):
    selected=[r for r in coefficients if float(r['energy_keV'])==energy and
              float(r['threshold_sb_eV'])==20 and float(r['threshold_s_eV'])==20 and int(r['bins'])==4096]
    if len(selected)!=1: raise ValueError(f'Expected exactly one result, got {len(selected)}')
    coefficient=float(selected[0]['total_MeV_cm2_g'])
    published=ref['proton_niel_MeV_cm2_g'][str(energy)]
    for fluence in ref['fluence_cm2']:
        results.append({'energy_keV':energy, 'fluence_protons_cm2':fluence,
                        'paper_coefficient_MeV_cm2_g':published,
                        'geant4_coefficient_MeV_cm2_g':coefficient,
                        'paper_ddd_MeV_g':published*fluence,
                        'geant4_ddd_MeV_g':coefficient*fluence,
                        'relative_difference_percent':100*(coefficient/published-1),
                        'threshold_sb_eV_assumed':20,'threshold_s_eV_assumed':20})
destination=ROOT/'ddd_comparison_20ev.csv'
if destination.exists(): raise FileExistsError(f'Refusing to overwrite {destination}')
with destination.open('w',encoding='utf-8',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=results[0].keys());writer.writeheader();writer.writerows(results)
print(f'Saved {len(results)} comparisons to {destination}')
