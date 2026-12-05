"""Transparent NRT primary-displacement estimate used by the diploma mode.

This module purposely does not convert damage to PCE.  Its only job is to
turn Geant4 transport NIEL plus cited threshold energies into an interval of
*primary* displacements.  Explicitly recorded recoil nuclei (PKA) are retained
as a separate diagnostic and never select a different ranking formula.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from .io import read_json

AVOGADRO = 6.02214076e23
ELEMENTS = {
    1: ("H", 1.008), 6: ("C", 12.011), 7: ("N", 14.007), 8: ("O", 15.999),
    9: ("F", 18.998), 14: ("Si", 28.085), 16: ("S", 32.06), 17: ("Cl", 35.45),
    35: ("Br", 79.904), 47: ("Ag", 107.8682), 48: ("Cd", 112.414),
    49: ("In", 114.818), 50: ("Sn", 118.710), 53: ("I", 126.90447),
    55: ("Cs", 132.90545), 78: ("Pt", 195.084), 79: ("Au", 196.96657),
    80: ("Hg", 200.592), 82: ("Pb", 207.2), 83: ("Bi", 208.9804),
}


def nrt_displacements(energy_eV: float, threshold_eV: float) -> float:
    """Kinchin–Pease/NRT piecewise number of primary displacements."""
    if threshold_eV <= 0 or energy_eV < threshold_eV:
        return 0.0
    if energy_eV < 2.5 * threshold_eV:
        return 1.0
    return 0.8 * energy_eV / (2.0 * threshold_eV)


def _molar_mass(atoms: dict[str, float]) -> float:
    lookup = {symbol: mass for symbol, mass in ELEMENTS.values()}
    missing = sorted(set(atoms).difference(lookup))
    if missing:
        raise ValueError(f"нет атомных масс для: {', '.join(missing)}")
    return sum(float(value) * lookup[symbol] for symbol, value in atoms.items())


def _recoils(result_dir: Path) -> pd.DataFrame:
    columns = ["event", "parent_track", "layer", "layer_name", "particle", "Z", "A",
               "kinetic_MeV", "cascade_energy_MeV", "depth_nm", "creator_process"]
    frames: list[pd.DataFrame] = []
    for path in sorted(result_dir.glob("transport_nt_recoils*.csv")):
        try:
            frame = pd.read_csv(path, comment="#", header=None)
        except pd.errors.EmptyDataError:
            continue
        if not frame.empty:
            frame.columns = columns[:frame.shape[1]]
            frames.append(frame)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)


def damage_for_result(result_dir: Path, thresholds_path: Path, fluences: list[float]) -> pd.DataFrame:
    """Return layer-wise continuum NRT-DPA and explicit-PKA diagnostics.

    The primary ``dpa_*`` columns always use the same continuum calculation
    from transport NIEL.  Earlier versions switched to an explicit-recoil
    calculation whenever even one PKA happened to be recorded, which made the
    numerical definition depend on seed.  The explicit-recoil result is still
    useful for auditing the cascade and is therefore written to the
    ``dpa_explicit_pka_*`` columns, but it is not mixed into the ranking.
    """
    manifest = read_json(result_dir / "manifest.json")
    if manifest.get("silicon_niel_mode") == "si_proton_hybrid_v1":
        # The Si estimator is a separate track-length model, not the legacy
        # transport score on which this NRT implementation depends. Refuse to
        # derive DPA from legacy zeroes, even if a material ID aliases a
        # perovskite or a future threshold registry adds silicon.
        return pd.DataFrame([
            {"run": manifest.get("name"), "layer_name": layer.get("name"),
             "material": layer.get("material"), "fluence_cm-2": fluence,
             "dpa_min": None, "dpa_central": None, "dpa_max": None,
             "dpa_explicit_pka_min": None, "dpa_explicit_pka_central": None,
             "dpa_explicit_pka_max": None, "pka_count": None, "pka_per_primary": None,
             "dpa_calculation_mode": "не рассчитывалась в контрольном режиме Si",
             "status_ru": "DPA не рассчитана",
             "restriction_ru": "Старый transport NIEL не является входом для гибридного режима Si; оценка по пороговому NIEL показана отдельно."}
            for layer in manifest.get("layers", []) for fluence in fluences
        ])
    thresholds = read_json(thresholds_path)
    recoils = _recoils(result_dir)
    summary_path = result_dir / "layer_summary.csv"
    summary = pd.read_csv(summary_path) if summary_path.exists() else pd.DataFrame()
    materials = read_json(Path(manifest.get("source_checksums", {}).get("materials_file", {}).get("path", "config/materials/materials.json")))
    # A direct perovskite material run has the absorber material in its only layer.
    rows: list[dict[str, Any]] = []
    events = max(int(manifest.get("events", 1)), 1)
    for layer in manifest.get("layers", []):
        layer_name, material_id = str(layer["name"]), str(layer["material"])
        material = materials["materials"].get(material_id, {})
        material_thresholds = thresholds["materials"].get(material_id)
        if not material_thresholds:
            for fluence in fluences:
                rows.append({"run": manifest.get("name"), "layer_name": layer_name, "material": material_id,
                             "fluence_cm-2": fluence, "dpa_min": None, "dpa_central": None, "dpa_max": None,
                             "dpa_explicit_pka_min": None, "dpa_explicit_pka_central": None,
                             "dpa_explicit_pka_max": None, "pka_count": None, "pka_per_primary": None,
                             "dpa_calculation_mode": "континуальная NRT-оценка из transport NIEL",
                             "status_ru": "недостаточно данных о E_d",
                             "restriction_ru": "Для этого материала нет подключённого DOI-набора порогов смещения."})
            continue
        atoms = material.get("atoms", {})
        areal_atoms = float(layer["density_g_cm3"]) * float(layer["thickness_nm"]) * 1e-7 / _molar_mass(atoms) * AVOGADRO * sum(float(v) for v in atoms.values())
        subset = recoils[recoils.get("layer_name", pd.Series(dtype=str)).astype(str) == layer_name].copy()
        if not subset.empty:
            subset["symbol"] = subset["Z"].astype(int).map(lambda z: ELEMENTS.get(z, (f"Z{z}", 0.0))[0])
        known = material_thresholds.get("elements", {})
        missing_recoil_symbols = sorted(set(subset.get("symbol", pd.Series(dtype=str))).difference(known))
        explicit_totals = {"min": 0.0, "central": 0.0, "max": 0.0}
        for recoil in subset.itertuples(index=False):
            record = known.get(recoil.symbol)
            if not record:
                continue
            energy_eV = float(recoil.cascade_energy_MeV) * 1e6
            explicit_totals["min"] += nrt_displacements(energy_eV, float(record["max_eV"]))
            explicit_totals["central"] += nrt_displacements(energy_eV, float(record["central_eV"]))
            explicit_totals["max"] += nrt_displacements(energy_eV, float(record["min_eV"]))

        # Use one seed-independent definition for every main DPA value.
        # Transport NIEL is already divided by the number of primary events
        # here; its conversion below must therefore be scaled by fluence/atoms,
        # not by fluence/events/atoms a second time.
        row = summary[summary.get("layer_name", pd.Series(dtype=str)).astype(str) == layer_name]
        niel_transport_per_primary = (float(row.iloc[0].get("niel_transport_MeV", 0.0)) / events
                                       if not row.empty else 0.0)
        continuum_totals = {"min": 0.0, "central": 0.0, "max": 0.0}
        total_atoms_formula = sum(float(value) for value in atoms.values())
        missing_composition_symbols: list[str] = []
        for symbol, multiplicity in atoms.items():
            record = known.get(symbol)
            if not record:
                missing_composition_symbols.append(symbol)
                continue
            energy_eV = niel_transport_per_primary * 1e6 * float(multiplicity) / total_atoms_formula
            # Composition-weighted continuum NRT proxy.  The allocated energy
            # is an event mean rather than an individual recoil, so the linear
            # NRT branch is intentionally used and explicitly labelled.
            continuum_totals["min"] += 0.8 * energy_eV / (2.0 * float(record["max_eV"]))
            continuum_totals["central"] += 0.8 * energy_eV / (2.0 * float(record["central_eV"]))
            continuum_totals["max"] += 0.8 * energy_eV / (2.0 * float(record["min_eV"]))

        missing_symbols = sorted(set(missing_recoil_symbols + missing_composition_symbols))
        incomplete = bool(material_thresholds.get("incomplete_elements")) or bool(missing_composition_symbols)
        restriction = material_thresholds.get("restriction_ru", "")
        if missing_symbols:
            restriction = (restriction + " " if restriction else "") + "Нет E_d для элементов: " + ", ".join(missing_symbols) + "."
        restriction = ((restriction + " ") if restriction else "") + (
            "Рейтинговая DPA получена единым способом из transport NIEL с композиционным распределением энергии; "
            "явные PKA приведены только как отдельная диагностика каскада."
        )
        status = ("первичные атомные смещения ожидаются" if continuum_totals["central"] > 0
                  else "смещения не выявлены при чувствительности расчёта")
        if incomplete:
            status = "неполная NRT-оценка: отсутствуют E_d для части состава"
        for fluence in fluences:
            continuum_scale = float(fluence) / max(areal_atoms, 1e-300)
            explicit_scale = float(fluence) / events / max(areal_atoms, 1e-300)
            rows.append({
                "run": manifest.get("name"), "particle": manifest.get("particle"), "energy_MeV": manifest.get("energy_MeV"),
                "layer_name": layer_name, "material": material_id, "fluence_cm-2": float(fluence),
                "pka_count": int(len(subset)), "pka_per_primary": len(subset) / events,
                "dpa_min": continuum_totals["min"] * continuum_scale,
                "dpa_central": continuum_totals["central"] * continuum_scale,
                "dpa_max": continuum_totals["max"] * continuum_scale,
                "dpa_explicit_pka_min": explicit_totals["min"] * explicit_scale,
                "dpa_explicit_pka_central": explicit_totals["central"] * explicit_scale,
                "dpa_explicit_pka_max": explicit_totals["max"] * explicit_scale,
                "areal_atoms_cm-2": areal_atoms, "threshold_source_doi": thresholds["source"]["doi"],
                "dpa_calculation_mode": "континуальная NRT-оценка из transport NIEL",
                "damage_energy_definition": "transport NIEL на primary, распределённая по стехиометрии; континуальная NRT-proxy",
                "explicit_pka_damage_energy_definition": "cascade energy зарегистрированного Geant4 recoil; отдельная диагностика, не рейтинговая DPA",
                "explicit_pka_status_ru": ("зарегистрированы явные PKA" if len(subset)
                                           else "явные PKA не зарегистрированы; это не означает нулевую DPA"),
                "status_ru": status, "restriction_ru": restriction or "NRT-DPA не является числом стабильных дефектов после рекомбинации/self-healing.",
            })
    return pd.DataFrame(rows)
