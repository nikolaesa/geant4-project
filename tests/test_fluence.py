from pathlib import Path

import pandas as pd
import pytest

from pvspace.cli import cmd_fluence


def test_fluence_conversion_uses_areal_density(tmp_path):
    result = tmp_path / "run"
    result.mkdir()
    (result / "manifest.json").write_text(
        '{"name":"x","particle":"proton","energy_MeV":1.0,"events":1,'
        '"layers":[{"name":"absorber","density_g_cm3":2.0,"thickness_nm":500}]}'
    )
    (result / "layer_summary.csv").write_text(
        "layer,layer_name,edep_MeV,edep_ionizing_MeV,niel_MeV,steps\n"
        "0,absorber,1,0.8,0.1,1\n"
    )
    args = type("Args", (), {"response": str(result), "fluence": ["1e10"], "output": str(tmp_path / "out.csv")})()
    assert cmd_fluence(args) == 0
    frame = pd.read_csv(tmp_path / "out.csv")
    assert frame.loc[0, "areal_density_g_cm-2"] == 1e-4
    assert frame.loc[0, "ddd_MeV_g"] == 1e13
    conversion = 1e10 * 1.602176634e-13 / (1e-4 * 1e-3)
    assert frame.loc[0, "absorbed_dose_total_Gy"] == pytest.approx(conversion)
    assert frame.loc[0, "tid_Gy"] == pytest.approx(0.8 * conversion)
