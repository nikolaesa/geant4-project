from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROVENANCE = {"source", "definition", "geometry_match", "statistical_level", "validation_status"}


def test_kirmani_official_source_data_is_imported_with_provenance():
    path = ROOT / "data/literature/imported/kirmani_2024/kirmani_2024_figure1c_source.csv"
    table = pd.read_csv(path)
    assert not table.empty
    assert PROVENANCE.issubset(table.columns)
    assert set(table["source_doi"]) == {"10.1038/s41467-024-44876-1"}
    assert "0.06 MeV" in set(table["curve_label"])


def test_adhikari_tables_are_explicitly_experimental_not_geant4_calibration():
    path = ROOT / "data/literature/adhikari_2025_supporting_tables_s1_s4.csv"
    table = pd.read_csv(path)
    assert (table["source_doi"] == "10.1002/solr.202500699").all()
    mixed = table[table["material"] == "Sb2(S,Se)3"]
    assert mixed["ddd_reference_MeV_g"].isna().all()
    assert not mixed["usable_for_bootstrap"].any()
