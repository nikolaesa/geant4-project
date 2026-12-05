from pvspace import belt_queue
from pvspace.repeat_campaign import _cases, _validate_campaign


def test_belt_queue_matrix_is_separate_and_unique():
    materials = {name: {} for name in belt_queue.MATERIALS}
    assert len(materials) == 6
    assert "TRIPLE_CATION" not in materials
    assert len(belt_queue.SEEDS) == len(set(belt_queue.SEEDS)) == 10
    assert set(belt_queue.SERIES) == {(particle, energy) for particle in ("proton", "electron")
                                       for energy in (0.1, 1.0, 10.0)}
    count = 0
    for particle, energy in belt_queue.SERIES:
        config = belt_queue.campaign(particle, energy)
        _validate_campaign(config, materials)
        cases = _cases(config)
        assert len(cases) == 60
        assert {case["energy_MeV"] for case in cases} == {energy}
        count += len(cases)
    assert count == 360


def test_historical_import_rejects_unapproved_cases(tmp_path):
    target = tmp_path / "never-created"
    assert not belt_queue.import_old("electron", 1.0, "MAPbI3", 101, target)
    assert not belt_queue.import_old("proton", 1.0, "CsPbI3_gamma", 101, target)
    assert not belt_queue.import_old("proton", 10.0, "MAPbI3", 101, target)
    assert not target.exists()
