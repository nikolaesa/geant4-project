"""Checks for the current site overview and historical-result safeguards."""

import json
from pathlib import Path

from pvspace.campaign_dashboard import campaign_results


ROOT = Path(__file__).resolve().parents[1]


def test_latest_campaign_overview_distinguishes_supported_metrics_and_energies():
    page = (ROOT / 'docs/latest-results-ru.html').read_text(encoding='utf-8')
    assert '0,1 и 1 МэВ' in page
    assert 'до проверки физической модели' in page
    assert "el('particle').value==='electron'?['tid_Gy']" in page
    assert 'ddd_transport_MeV_g' in page
    assert '_seed_sd' in page


def test_10mev_proton_campaign_only_offers_tid_in_detail_view():
    page = (ROOT / 'docs/campaign-results-ru.html').read_text(encoding='utf-8')
    assert "const proton10=c.particle==='proton'&&energies==='10'" in page
    assert "(!isElectron&&!proton10)||key==='tid_Gy'" in page
    assert 'нулевые значения не' in page.lower() or 'нули не означают' in page.lower()


def test_10mev_proton_history_view_hides_unchecked_displacement_metrics():
    page = (ROOT / 'docs/ranking-ru.html').read_text(encoding='utf-8')
    assert "s.particle==='proton'&&Number(s.energy_MeV)===10" in page
    assert "'niel_transport_MeV_per_primary','ddd_transport_MeV_g','dpa_central'" in page
    assert "delete (j.rankings||{})[key]" in page


def test_density_sources_are_explicit_and_limited_to_expected_pdf_files():
    page = (ROOT / 'docs/material-sources-ru.html').read_text(encoding='utf-8')
    for filename in ('zhou_2015_mapbi3_density.pdf', 'fapbi3_2024_density.pdf',
                     'cspbi3_gamma_crystal_density.pdf', 'tang_2020_supplement.pdf',
                     'cspbbr3_2022_density.pdf', 'tin_perovskites_crystal_review_2020.pdf'):
        assert '/literature/' + filename in page


def test_latest_saved_campaigns_have_the_expected_actual_replicates():
    results = ROOT / 'results'
    manifest = results / 'belt-10seed-20261126/campaign_progress.json'
    if not manifest.exists():
        return  # The source repository need not contain the user's result data.
    progress = json.loads(manifest.read_text(encoding='utf-8'))
    assert progress['completed_runs'] == 360
    for particle in ('proton', 'electron'):
        for energy in ('0p1', '1'):
            data = campaign_results(results, f'belt-10seed-20261126-{particle}-{energy}MeV')
            assert data['available']
            assert len(data['aggregate']) == 6
            assert all(row['seed_count'] == 10 and row['events_per_seed'] == 100000
                       for row in data['aggregate'])
