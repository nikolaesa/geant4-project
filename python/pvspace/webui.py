"""Локальный веб-интерфейс для запуска отдельных Geant4 расчётов.

Сервер намеренно привязан к 127.0.0.1: это инструмент для рабочего
компьютера, а не открытый удалённый сервис выполнения команд.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import threading
import time
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

import pandas as pd

from .cli import ROOT, _geant4_environment, _read_steps, cmd_fluence, cmd_report, summarise_result
from .io import read_json, write_json


PARTICLES = {
    "proton": {"label": "Протон", "min_energy": 0.01, "max_energy": 100.0, "default_energy": 1.0},
    "electron": {"label": "Электрон", "min_energy": 0.04, "max_energy": 10.0, "default_energy": 1.0},
}

STRUCTURES = {
    "screen_mapbi3": {"label": "MAPbI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "MAPbI3", "thickness_nm": 500},
    "screen_triple": {"label": "Triple-cation — однородный поглотитель 500 нм", "kind": "screen", "material": "TRIPLE_CATION", "thickness_nm": 500},
    "screen_cspbi3": {"label": "CsPbI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "CsPbI3", "thickness_nm": 500},
    "screen_sb2s3": {"label": "Sb₂S₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "Sb2S3", "thickness_nm": 500},
    "screen_sb2sse": {"label": "Sb₂(S₀․₅Se₀․₅)₃ — скрининг 500 нм", "kind": "screen", "material": "Sb2SSe_MID", "thickness_nm": 500},
    "screen_sb2se3": {"label": "Sb₂Se₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "Sb2Se3", "thickness_nm": 500},
    "kirmani": {"label": "Полный triple-cation стек Kirmani", "kind": "device", "device": "triple_cation_kirmani"},
    "antimony_sb2s3": {"label": "Полный Sb₂S₃ стек Adhikari", "kind": "antimony", "material": "Sb2S3", "thickness_nm": 500},
    "antimony_sb2sse": {"label": "Полный Sb₂(S₀․₅Se₀․₅)₃ стек Adhikari", "kind": "antimony", "material": "Sb2SSe_MID", "thickness_nm": 300},
    "tandem": {"label": "Perovskite/Si-SHJ tandem Lang", "kind": "device", "device": "perovskite_si_shj", "embedded_cover": True},
}

STRUCTURE_TEXT = {
    "screen_mapbi3": "MAPbI₃ — гибридный галогенидный перовскит типа ABX₃: A = CH₃NH₃⁺ (MA), B = Pb²⁺, X = I⁻. Здесь моделируется только его 500-нм поглощающий слой.",
    "screen_triple": "Triple-cation ABX₃: Cs₀․₀₅(MA₀․₁₇FA₀․₈₃)₀․₉₅Pb(I₀․₈₃Br₀․₁₇)₃. В A-позиции — Cs/MA/FA, в B — Pb, в X — I/Br; это основной перовскитный benchmark Kirmani.",
    "screen_cspbi3": "CsPbI₃ — полностью неорганический ABX₃-перовскит: Cs⁺ / Pb²⁺ / I⁻. Моделируется 500-нм поглощающий слой.",
    "screen_sb2s3": "Sb₂S₃ — сурьмяный халькогенид, а не перовскит. Он добавлен как отдельный тонкоплёночный comparator с 500-нм поглотителем.",
    "screen_sb2sse": "Sb₂(S₀․₅Se₀․₅)₃ — чувствительный сценарий смешанного халькогенида. Точное S/Se экспериментального образца не опубликовано; это номинальная середина x=0,5.",
    "screen_sb2se3": "Sb₂Se₃ — крайний Se-состав семейства Sb₂(SₓSe₁₋ₓ)₃; это халькогенидный comparator, не перовскит.",
    "kirmani": "Полный NIP triple-cation элемент: Au / Spiro-OMeTAD / perovskite / SnO₂ / ITO / glass. Частица входит со стороны Au, как в benchmark Kirmani.",
    "antimony_sb2s3": "Полный superstrate элемент: Au / Spiro-OMeTAD / Sb₂S₃ / CdS / FTO / glass. Направление слоёв соответствует облучению со стороны плёнки (Au).",
    "antimony_sb2sse": "Полный superstrate элемент: Au / Spiro-OMeTAD / Sb₂(S₀․₅Se₀․₅)₃ / CdS / FTO / glass. Толщина смешанного поглотителя — 300 нм.",
    "tandem": "Монолитный tandem perovskite/Si-SHJ: верхняя перовскитная субячейка и нижняя кремниевая SHJ-субячейка соединены в одном стеке. Несколько тонких слоёв помечены как assumed и требуют sensitivity study.",
}


def options() -> dict[str, Any]:
    structure_options = []
    for key, value in STRUCTURES.items():
        # The same builder used for a calculation supplies the browser preview;
        # thus the displayed layers cannot drift away from run.json.
        _, request = build_run_config({"particle": "proton", "structure": key, "energy_MeV": 1.0,
                                       "fluence_cm2": 1e12, "coverglass_um": 0, "events": 100,
                                       "threads": 1, "max_step_nm": 1000 if key == "tandem" else 10})
        structure_options.append({"id": key, "label": value["label"], "embedded_cover": value.get("embedded_cover", False),
                                  "description_ru": STRUCTURE_TEXT[key], "layers": request["layers"]})
    return {
        "particles": [{"id": key, **value} for key, value in PARTICLES.items()],
        "structures": structure_options,
        "fluence_cm2": [1e10, 1e11, 1e12, 1e13, 1e14],
        "limits": {"events": {"min": 100, "max": 100000}, "threads": {"min": 1, "max": 8}, "coverglass_um": [0, 50, 150, 300]},
    }


def _layer_metadata(layers: list[dict[str, Any]], materials: dict[str, Any]) -> list[dict[str, Any]]:
    result = []
    for layer in layers:
        material = materials[layer["material"]]
        result.append({
            "name": layer["name"], "material": layer["material"], "thickness_nm": float(layer["thickness_nm"]),
            "density_g_cm3": float(material["density_g_cm3"]), "atoms": material["atoms"], "source": material["source"],
        })
    return result


def _records(frame: pd.DataFrame) -> list[dict[str, Any]]:
    """JSON does not permit NaN; electron DDD is deliberately represented as null."""
    clean = frame.astype(object).where(pd.notna(frame), None)
    return clean.to_dict(orient="records")


def _number(payload: dict[str, Any], key: str, low: float, high: float) -> float:
    try:
        value = float(payload[key])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"Поле «{key}» должно быть числом.") from error
    if not low <= value <= high:
        raise ValueError(f"Поле «{key}» должно быть в диапазоне {low:g}…{high:g}.")
    return value


def build_run_config(payload: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Проверяет выбор из UI и создаёт строго параметрический run.json."""
    particle = str(payload.get("particle", ""))
    structure_id = str(payload.get("structure", ""))
    if particle not in PARTICLES:
        raise ValueError("Выберите протон или электрон.")
    if structure_id not in STRUCTURES:
        raise ValueError("Выберите структуру солнечного элемента.")
    particle_spec = PARTICLES[particle]
    energy = _number(payload, "energy_MeV", particle_spec["min_energy"], particle_spec["max_energy"])
    events = int(_number(payload, "events", 100, 100000))
    threads = int(_number(payload, "threads", 1, 8))
    fluence = _number(payload, "fluence_cm2", 1e8, 1e16)
    coverglass = _number(payload, "coverglass_um", 0, 300)
    max_step = _number(payload, "max_step_nm", 0.5, 100000)
    adaptive_step = bool(payload.get("adaptive_step_by_depth_bin", False))
    structure = STRUCTURES[structure_id]
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]

    if structure.get("embedded_cover") and coverglass > 0:
        raise ValueError("У тандема уже задан кварцевый coverglass; выберите 0 мкм дополнительного стекла.")
    if structure["kind"] == "screen":
        layers = [{"name": "absorber", "material": structure["material"], "thickness_nm": structure["thickness_nm"]}]
    else:
        device_id = "antimony_superstrate" if structure["kind"] == "antimony" else structure["device"]
        layers = [dict(layer) for layer in devices[device_id]["layers"]]
        if structure["kind"] == "antimony":
            for layer in layers:
                if layer["name"] == "absorber":
                    layer["material"] = structure["material"]
                    layer["thickness_nm"] = structure["thickness_nm"]
    if coverglass > 0:
        layers.insert(0, {"name": "coverglass", "material": "SiO2_NIST", "thickness_nm": coverglass * 1000.0})
    for layer in layers:
        if layer["material"] not in materials:
            raise ValueError(f"Неизвестный материал слоя: {layer['material']}")

    safe_name = f"ui_{structure_id}_{particle}_{energy:g}MeV"
    config = {
        "name": safe_name,
        "materials_file": str((ROOT / "config/materials/materials.json").resolve()),
        "layers": [{"name": layer["name"], "material": layer["material"], "thickness_nm": layer["thickness_nm"]} for layer in layers],
        "particle": {"name": particle, "energy_MeV": energy, "direction": [0, 0, 1]},
        "events": events,
        # Totals and depth profiles are collected by exact C++ run scorers.
        # Only the first event's step rows are retained for the 3D display.
        "track_sample_events": 1,
        "adaptive_step_by_depth_bin": adaptive_step,
        "physics_list": "QGSP_BIC_AllHP",
        "production_cut_nm": min(1.0, max_step),
        "max_step_nm": max_step,
        "depth_bins": 100,
        "displacement_mode": False,
        "metadata": {"interface": "pvspace local UI", "structure_id": structure_id, "fluence_cm-2": fluence},
    }
    return config, {
        "threads": threads, "fluence_cm2": fluence, "structure": structure["label"],
        "particle": particle, "energy_MeV": energy, "events": events,
        "coverglass_um": coverglass,
        "structure_description": STRUCTURE_TEXT[structure_id], "layers": _layer_metadata(layers, materials),
    }


def _track_sample(result_dir: Path, limit_tracks: int = 12, points_per_track: int = 140) -> list[dict[str, Any]]:
    """Small real Geant4 trace sample for the UI; exact scores are compact ntuples."""
    frame = _read_steps(result_dir)
    if frame.empty:
        return []
    if "x_nm" not in frame:
        frame["x_nm"] = 0.0
        frame["y_nm"] = 0.0
    frame = frame[frame["event"] == frame["event"].min()]
    result: list[dict[str, Any]] = []
    for track_id, track in frame.groupby("track", sort=True):
        if len(result) >= limit_tracks:
            break
        stride = max(1, len(track) // points_per_track)
        sample = track.iloc[::stride]
        result.append({"track": int(track_id), "particle": str(sample["particle"].iloc[0]), "points": sample[["x_nm", "y_nm", "depth_nm", "post_kinetic_MeV"]].round(6).values.tolist()})
    return result


def _outcomes(result_dir: Path) -> tuple[dict[str, int], str]:
    frames = []
    for path in sorted(result_dir.glob("transport_nt_outcomes*.csv")):
        raw = pd.read_csv(path, comment="#", header=None)
        if not raw.empty:
            raw.columns = ["event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm"]
            frames.append(raw)
    if not frames:
        return {}, "не классифицирован"
    frame = pd.concat(frames, ignore_index=True)
    counts = {str(key): int(value) for key, value in frame["outcome"].value_counts().items()}
    first = frame.loc[frame["event"] == frame["event"].min(), "outcome"]
    return counts, (str(first.iloc[0]) if not first.empty else "не классифицирован")


def _secondary_track_count(result_dir: Path) -> int:
    frame = _read_steps(result_dir)
    return int(frame.loc[frame["track"] != 1, "track"].nunique()) if not frame.empty else 0


class Jobs:
    def __init__(self, binary: Path) -> None:
        self.binary = binary
        self.items: dict[str, dict[str, Any]] = {}
        self.lock = threading.Lock()
        self.run_lock = threading.Lock()

    def start(self, payload: dict[str, Any]) -> dict[str, Any]:
        config, request = build_run_config(payload)
        job_id = uuid.uuid4().hex[:12]
        root = ROOT / "results" / "interface" / job_id
        root.mkdir(parents=True, exist_ok=False)
        config_path = root / "run.json"
        write_json(config_path, config)
        job = {
            "id": job_id, "status": "в очереди", "request": request, "run_dir": str(root),
            "error": None, "report": None, "events_total": int(config["events"]),
            "events_completed": 0, "progress_percent": 0.0, "elapsed_seconds": 0.0,
        }
        with self.lock:
            self.items[job_id] = job
        thread = threading.Thread(target=self._run, args=(job_id, config_path, root), daemon=True)
        thread.start()
        return job

    def get(self, job_id: str) -> dict[str, Any] | None:
        with self.lock:
            item = self.items.get(job_id)
            return dict(item) if item else None

    def _run(self, job_id: str, config_path: Path, root: Path) -> None:
        with self.run_lock:  # no competing Geant4 jobs from one browser UI
            with self.lock:
                self.items[job_id]["status"] = "моделирование Geant4"
            log_path = root / "geant4.log"
            try:
                request = self.get(job_id) or {}
                threads = int(request["request"]["threads"])
                started = time.monotonic()
                with log_path.open("w", encoding="utf-8") as log:
                    process = subprocess.Popen(
                        [str(self.binary), "--config", str(config_path), "--output", str(root), "--threads", str(threads), "--seed", "12345"],
                        cwd=ROOT, env=_geant4_environment(), stdout=log, stderr=subprocess.STDOUT,
                    )
                    while process.poll() is None:
                        self._update_progress(job_id, root, started)
                        time.sleep(0.25)
                    returncode = process.wait()
                self._update_progress(job_id, root, started)
                if returncode != 0:
                    raise RuntimeError(f"Geant4 завершился с кодом {returncode}. Подробности: {log_path}")
                with self.lock:
                    self.items[job_id].update({"status": "обработка результатов", "progress_percent": 100.0,
                                               "events_completed": int(self.items[job_id]["events_total"]),
                                               "elapsed_seconds": round(time.monotonic() - started, 1)})
                summarise_result(root)
                fluence = request["request"]["fluence_cm2"]
                cmd_fluence(argparse.Namespace(response=str(root), fluence=[str(fluence)], output=str(root / "fluence_response.csv")))
                cmd_report(argparse.Namespace(results=str(root), output=str(root / "report-ru.html"), language="ru"))
                summary = _records(pd.read_csv(root / "layer_summary.csv"))
                fluence_rows = _records(pd.read_csv(root / "fluence_response.csv"))
                outcome_counts, first_outcome = _outcomes(root)
                with self.lock:
                    self.items[job_id].update({
                        "status": "готово", "summary": summary, "fluence": fluence_rows,
                        "geometry": {
                            "layers": request["request"]["layers"], "tracks": _track_sample(root),
                            "outcomes": outcome_counts, "first_outcome": first_outcome,
                            "secondary_tracks": _secondary_track_count(root),
                        },
                        "report": f"/files/{job_id}/report-ru.html",
                    })
            except Exception as error:  # surfaced to UI; original files stay in run directory
                with self.lock:
                    self.items[job_id].update({"status": "ошибка", "error": str(error)})

    def _update_progress(self, job_id: str, root: Path, started: float) -> None:
        completed = 0
        total = 0
        progress_file = root / "progress.json"
        try:
            progress = read_json(progress_file)
            completed = int(progress.get("completed", 0))
            total = int(progress.get("total", 0))
        except (FileNotFoundError, ValueError, json.JSONDecodeError):
            pass
        with self.lock:
            item = self.items.get(job_id)
            if not item:
                return
            total = total or int(item["events_total"])
            completed = min(completed, total)
            item.update({"events_completed": completed, "events_total": total,
                         "progress_percent": round(100.0 * completed / total, 1) if total else 0.0,
                         "elapsed_seconds": round(time.monotonic() - started, 1)})


def _visualization_data(result_dir: Path) -> dict[str, Any]:
    """Small, safe browser payload: geometry plus an actual Geant4 trace sample."""
    config = read_json(result_dir / "run.json")
    materials = read_json(Path(config["materials_file"]))["materials"]
    layers = _layer_metadata(config["layers"], materials)
    step_files = list(result_dir.glob("transport_nt_steps*.csv"))
    sample_size = sum(path.stat().st_size for path in step_files)
    tracks = _track_sample(result_dir) if sample_size <= 50 * 1024 * 1024 else []
    outcomes, first_outcome = _outcomes(result_dir)
    audit: dict[str, Any] = {
        "event": None, "track": 1, "recorded_steps": 0, "layers": [],
        "initial_energy_MeV": None, "last_in_stack_energy_MeV": None,
        "outcome": first_outcome, "final_energy_MeV": None,
    }
    if sample_size <= 50 * 1024 * 1024:
        steps = _read_steps(result_dir)
        if not steps.empty:
            event_id = int(steps["event"].min())
            primary = steps[(steps["event"] == event_id) & (steps["track"] == 1)]
            if not primary.empty:
                audit.update({
                    "event": event_id,
                    "recorded_steps": int(len(primary)),
                    "layers": [str(value) for value in primary["layer_name"].drop_duplicates()],
                    "initial_energy_MeV": float(primary.iloc[0]["pre_kinetic_MeV"]),
                    "last_in_stack_energy_MeV": float(primary.iloc[-1]["post_kinetic_MeV"]),
                })
        outcome_frames = []
        for path in sorted(result_dir.glob("transport_nt_outcomes*.csv")):
            frame = pd.read_csv(path, comment="#", header=None)
            if not frame.empty:
                frame.columns = ["event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm"]
                outcome_frames.append(frame)
        if outcome_frames:
            outcome_frame = pd.concat(outcome_frames, ignore_index=True)
            event_id = audit["event"] if audit["event"] is not None else int(outcome_frame["event"].min())
            row = outcome_frame[outcome_frame["event"] == event_id]
            if not row.empty:
                audit["outcome"] = str(row.iloc[0]["outcome"])
                audit["final_energy_MeV"] = float(row.iloc[0]["final_energy_MeV"])
    return {
        "id": result_dir.name, "particle": config["particle"]["name"],
        "energy_MeV": config["particle"]["energy_MeV"], "events": config["events"],
        "layers": layers, "tracks": tracks, "outcomes": outcomes,
        "first_outcome": first_outcome,
        "first_event_audit": audit,
        "raw_tracks_omitted": sample_size > 50 * 1024 * 1024,
    }


VIS_PAGE = r"""<!doctype html><html lang="ru"><head><meta charset="utf-8"><title>Geant4: 3D-визуализация</title><style>
*{box-sizing:border-box}body{margin:0;background:#06111f;color:#e6f0fa;font:15px/1.4 system-ui,sans-serif;overflow:hidden}canvas{display:block;width:100vw;height:100vh;touch-action:none}.panel{position:fixed;z-index:2;top:18px;left:18px;width:360px;max-height:calc(100vh - 36px);overflow:auto;padding:16px;border:1px solid #26425d;border-radius:10px;background:#081729e8;box-shadow:0 8px 30px #0008}.source{position:fixed;z-index:2;right:18px;top:18px;padding:12px 15px;border-radius:8px;background:#941f2b;font-weight:800}.source small{display:block;font-weight:400}.legend{position:fixed;z-index:2;left:398px;bottom:16px;max-width:65vw;color:#c7d6e5}.legend span{display:inline-block;margin:3px 10px 3px 0}.dot{display:inline-block;width:11px;height:11px;margin-right:4px;border:1px solid #c9deef}.help{color:#9db7d2;font-size:13px}.audit{padding:9px;border:1px solid #26425d;border-radius:7px;background:#0c2035;font-size:13px}.audit b{color:#fff}a{color:#7fc8ff}button{margin-top:10px;padding:6px 10px;background:#155f9d;color:#fff;border:0;border-radius:5px;cursor:pointer}.ok{color:#48ed9c}.stop{color:#ff5c67}.reflect{color:#ffb33b}</style></head><body><canvas id="scene"></canvas><section class="panel"><b id="title">Загрузка…</b><p id="meta"></p><div id="outcomes"></div><div id="audit" class="audit"></div><p class="help">Это отдельная полноэкранная сцена: стек отображается как одна многослойная пластина с реальными треками Geant4. Мышь — вращение, колесо — масштаб.</p><button onclick="location.href='/'">Вернуться к расчёту</button></section><div class="source">ИСТОЧНИК → +Z<small>вход в первый слой</small></div><div id="legend" class="legend"></div><script>
let data,angY=-.72,angX=.42,zoom=1,drag;const c=document.getElementById('scene'),ctx=c.getContext('2d');function resize(){c.width=innerWidth*devicePixelRatio;c.height=innerHeight*devicePixelRatio;ctx.setTransform(devicePixelRatio,0,0,devicePixelRatio,0,0);draw()}addEventListener('resize',resize);function col(i){return ['#37b8e6','#7955e8','#ff9f43','#4ed4a6','#e85b8b','#90c65c','#d47eea','#51b5a4'][i%8]}function project(p){let[x,y,z]=p,cy=Math.cos(angY),sy=Math.sin(angY),cx=Math.cos(angX),sx=Math.sin(angX),xr=x*cy-z*sy,zr=x*sy+z*cy,yr=y*cx-zr*sx;zr=y*sx+zr*cx,q=3.2+zr;return [innerWidth/2+zoom*300*xr/q,innerHeight/2-zoom*300*yr/q,zr]}function poly(points,fill,stroke='#b8d5ee'){ctx.beginPath();points.forEach((p,i)=>{let q=project(p);i?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])});ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.stroke()}function draw(){if(!data)return;ctx.clearRect(0,0,innerWidth,innerHeight);ctx.fillStyle='#06111f';ctx.fillRect(0,0,innerWidth,innerHeight);let layers=data.layers,w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0),z=-.72,faces=[];layers.forEach((l,i)=>{let dz=1.44*w[i]/sum,z1=z+dz,a=[[-.9,-.55,z],[.9,-.55,z],[.9,.55,z],[-.9,.55,z]],b=a.map(p=>[p[0],p[1],z1]),fill=col(i);faces.push({p:a,f:fill+'30'},{p:b,f:fill+'38'},{p:[a[0],a[1],b[1],b[0]],f:fill+'45'},{p:[a[1],a[2],b[2],b[1]],f:fill+'52'},{p:[a[2],a[3],b[3],b[2]],f:fill+'42'},{p:[a[3],a[0],b[0],b[3]],f:fill+'35'});z=z1});faces.sort((a,b)=>a.p.reduce((s,p)=>s+project(p)[2],0)-b.p.reduce((s,p)=>s+project(p)[2],0));faces.forEach(x=>poly(x.p,x.f));let source=[0,0,-1.25],entry=[0,0,-.72];ctx.beginPath();let a=project(source),b=project(entry);ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.strokeStyle='#45f3a5';ctx.lineWidth=4;ctx.stroke();let total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0);(data.tracks||[]).forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),before=0;for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1);let vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]}before+=thick}return [0,0,0]});ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])});ctx.strokeStyle=i?'#ffb13b':data.first_outcome==='остановился'?'#ff5662':data.first_outcome==='отразился'?'#ffb13b':'#45f3a5';ctx.lineWidth=i?1:3;ctx.stroke()})}
function firstPrimaryTerminal(){let track=(data.tracks||[]).find(t=>t.track===1);if(!track||!track.points.length)return null;let p=track.points[track.points.length-1],layers=data.layers,total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),d=Math.max(0,Math.min(total,p[2])),before=0,w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0);for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1),vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]}before+=thick}return null}
const drawTransport=draw;draw=function(){drawTransport();if(!data)return;let start=firstPrimaryTerminal();if(!start)return;let outcome=data.first_outcome,target=null,label='';if(outcome==='прошёл'){target=[start[0],start[1],1.05];label='прошёл: вышел за последнюю пластину'}else if(outcome==='отразился'){target=[start[0],start[1],-1.2];label='отразился: вышел назад к источнику'}else if(outcome==='вышел сбоку'){target=[1.25,start[1],start[2]];label='вышел сбоку'}if(target){let a=project(start),b=project(target);ctx.save();ctx.setLineDash([7,5]);ctx.strokeStyle=outcome==='прошёл'?'#45f3a5':outcome==='отразился'?'#ffb13b':'#55a8ff';ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();ctx.setLineDash([]);ctx.fillStyle=ctx.strokeStyle;ctx.font='13px system-ui';ctx.fillText(label,b[0]+8,b[1]-8);ctx.restore()}else{let a=project(start);ctx.fillStyle='#ff5662';ctx.beginPath();ctx.arc(a[0],a[1],7,0,7);ctx.fill();ctx.font='13px system-ui';ctx.fillText('остановился внутри стека',a[0]+10,a[1]-10)}};
async function init(){let id=location.pathname.split('/').pop();data=await(await fetch('/api/visualization/'+id)).json();document.getElementById('title').textContent=`${data.particle}, ${data.energy_MeV<1?data.energy_MeV*1000+' кэВ':data.energy_MeV+' МэВ'} → многослойная пластина`;document.getElementById('meta').textContent=`Событий: ${data.events}. Слои и траектории получены из сохранённого run.json/CSV.`;let o=data.outcomes||{};document.getElementById('outcomes').innerHTML=`<span class="ok">прошёл: ${o['прошёл']||0}</span> · <span class="stop">остановился: ${o['остановился']||0}</span> · <span class="reflect">отразился: ${o['отразился']||0}</span><p class="help"><b>Сплошные линии</b> — сохранённые Geant4-шаги внутри материалов события 0. <b>Пунктир</b> — только наглядное обозначение выхода, построенное по независимой записи исхода; это не выдуманные шаги в вакууме. Счётчики относятся ко всем ${data.events} событиям.</p>`;let a=data.first_event_audit||{},fmt=x=>x==null?'—':Number(x).toPrecision(7);document.getElementById('audit').innerHTML=`<b>Аудит показанного primary-трека</b><br>событие: ${a.event??'—'}; track ID: ${a.track??1}; сохранено шагов: ${a.recorded_steps??0}<br>слои по порядку: ${(a.layers||[]).join(' → ')||'—'}<br>энергия: ${fmt(a.initial_energy_MeV)} → ${fmt(a.last_in_stack_energy_MeV)} МэВ внутри стека<br>отдельная запись исхода: <b>${a.outcome||data.first_outcome}</b>, E = ${fmt(a.final_energy_MeV)} МэВ`;document.getElementById('legend').innerHTML=data.layers.map((l,i)=>`<span><i class="dot" style="background:${col(i)}"></i>${i+1}. ${l.name} — ${Number(l.thickness_nm)>=1000?(Number(l.thickness_nm)/1000).toPrecision(4)+' мкм':Number(l.thickness_nm).toPrecision(4)+' нм'}</span>`).join('');resize()}c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;angY+=(e.clientX-drag[0])*.008;angX=Math.max(-1.2,Math.min(1.2,angX+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];draw()};c.onpointerup=()=>drag=null;c.onwheel=e=>{e.preventDefault();zoom=Math.max(.45,Math.min(2.4,zoom*(e.deltaY>0?.9:1.1)));draw()};init();</script></body></html>"""


PAGE = r"""<!doctype html><html lang="ru"><head><meta charset="utf-8"><title>Geant4: интерфейс моделирования</title>
<style>body{font:16px/1.45 system-ui,sans-serif;max-width:1150px;margin:32px auto;padding:0 18px;color:#17212b}h1{margin-bottom:.15em}.manual-link{display:inline-block;margin:8px 0 4px;padding:11px 15px;border-radius:7px;background:#5b21b6;color:#fff;text-decoration:none;font-weight:750}.manual-link:hover{background:#46188f}.note{background:#fff3cd;border-left:5px solid #d69e00;padding:14px;margin:18px 0}.grid{display:grid;grid-template-columns:repeat(2,minmax(220px,1fr));gap:16px;background:#f4f7fa;padding:20px;border-radius:10px}label{font-weight:650;display:grid;gap:5px}select,input,button{font:inherit;padding:8px}button{background:#0969da;color:white;border:0;border-radius:6px;cursor:pointer;font-weight:650}button:disabled{background:#8993a0}table{width:100%;border-collapse:collapse;margin-top:16px;font-size:.86em}td,th{border:1px solid #c8d1db;padding:7px;text-align:left;vertical-align:top}th{background:#e9f0f7}.bad{color:#af2424;font-weight:700}code{background:#eef1f4;padding:2px 4px}.split{display:grid;grid-template-columns:minmax(360px,1fr) minmax(330px,1fr);gap:20px;margin-top:22px}.panel{border:1px solid #cfd8e1;border-radius:10px;padding:15px}.progress{display:none;margin:8px 0 18px}.progress.visible{display:block}.progress-track{height:14px;background:#d8e1eb;border-radius:7px;overflow:hidden}.progress-fill{height:100%;width:0;background:linear-gradient(90deg,#0969da,#39a4e8);transition:width .2s}.progress-label{font-size:.9em;margin-top:4px}.scene-wrap{position:relative}.scene{width:100%;height:410px;background:linear-gradient(135deg,#0c1624,#172c43);border-radius:8px}.source-badge{position:absolute;right:14px;top:13px;padding:9px 12px;border-radius:7px;background:#901f2a;color:#fff;font-size:12px;font-weight:800;letter-spacing:.03em;box-shadow:0 3px 10px #0008;pointer-events:none}.source-badge b{font-size:15px;margin-left:5px}.source-badge small{display:block;font-size:10px;font-weight:500;letter-spacing:0;margin-top:2px}.layer-key{display:flex;flex-wrap:wrap;gap:6px 12px;padding:9px 0 1px;font-size:.82em;color:#34495e}.layer-key span{white-space:nowrap}.layer-key i{display:inline-block;width:11px;height:11px;margin-right:4px;border:1px solid #53616e;vertical-align:-1px}.legend{font-size:.9em;color:#53616e}.formula{background:#f4f7fa;padding:12px;border-radius:7px;overflow:auto}.layer-list{max-height:220px;overflow:auto}.outcome{font-weight:700;white-space:nowrap}.outcome.passed{color:#17875a}.outcome.stopped{color:#c12c38}.outcome.reflected{color:#b56800}.outcome.side{color:#176db6}.help{display:inline-grid;place-items:center;width:17px;height:17px;margin-left:4px;border-radius:50%;background:#1d65a6;color:#fff;font-size:12px;cursor:help;position:relative}.help:focus{outline:2px solid #f0ad31}.help::after{content:attr(data-tip);visibility:hidden;opacity:0;position:absolute;z-index:9;width:250px;left:-8px;top:24px;padding:9px;border-radius:7px;background:#10263b;color:#fff;font-size:12px;font-weight:400;line-height:1.35;box-shadow:0 4px 15px #0006;transition:opacity .12s}.help:hover::after,.help:focus::after{visibility:visible;opacity:1}@media(max-width:760px){.grid,.split{grid-template-columns:1fr}}</style></head><body>
<h1>Моделирование облучения солнечного элемента</h1><p>Локальный интерфейс Geant4. Выберите частицу и структуру, затем запустите один воспроизводимый расчёт. <a href="#theory">Краткая теория ниже</a>.</p><p><a class="manual-link" href="/manual" target="_blank">Открыть большой технический отчёт: весь код и все расчёты</a></p>
<div class="note"><b>Научное ограничение:</b> TID и NIEL — результаты транспорта. Они не являются автоматическим прогнозом PCE; статус работоспособности появляется только после отдельной экспериментальной калибровки.</div>
<form id="form" class="grid"><label>Частица <span class="help" tabindex="0" data-tip="Тип первичной частицы. Протоны и электроны проходят разный набор процессов; протонную PCE-калибровку нельзя автоматически переносить на электроны.">?</span><select id="particle"></select></label><label>Структура <span class="help" tabindex="0" data-tip="Можно выбрать одинаковый 500-нм поглотитель для сравнения составов либо полный литературный стек устройства.">?</span><select id="structure"></select></label><label>Энергия, МэВ <span class="help" tabindex="0" data-tip="Кинетическая энергия каждой первичной частицы на входе в стек. Это не fluence и не суммарная доза.">?</span><input id="energy" type="number" min="0.01" step="0.01"></label><label>Fluence, частиц/см² <span class="help" tabindex="0" data-tip="Число частиц, пересёкших 1 см². Geant4 рассчитывает отклик одной частицы, после чего TID/DDD линейно масштабируются на указанную fluence.">?</span><select id="fluence"></select></label><label>Coverglass SiO₂, мкм <span class="help" tabindex="0" data-tip="Защитное стекло добавляется первым слоем перед выбранной структурой. У тандема уже есть опубликованный кварцевый слой, поэтому дополнительное стекло отключено.">?</span><select id="cover"></select></label><label>Число первичных частиц <span class="help" tabindex="0" data-tip="Статистика Monte Carlo. 100–1000 частиц подходит для просмотра; для приёмочной валидации требуется не менее 100000 на точку.">?</span><input id="events" type="number" min="100" max="100000" value="1000" step="100"></label><label>Потоки Geant4 <span class="help" tabindex="0" data-tip="Число worker threads. Ограничено восемью; один поток удобен для точной повторяемости треков.">?</span><input id="threads" type="number" min="1" max="8" value="1"></label><label>Максимальный шаг, нм <span class="help" tabindex="0" data-tip="Строгий верхний предел шага во всех слоях. Он сохраняет одинаковое численное разрешение, но стекло в сотни микрометров делает расчёт долгим.">?</span><input id="step" type="number" min="0.5" max="100000" value="10" step="0.5"></label><label>Ускоренная сетка толстых слоёв <span class="help" tabindex="0" data-tip="Опциональный предварительный режим: в стекле/подложке используется до одной десятой 100-bin глубинного интервала. Он уменьшает число шагов, но пока не прошёл полную сходимость по поглотителю; не включайте его для итоговой валидации или дипломных чисел."><span><input id="adaptive" type="checkbox"> включить только для чернового просмотра</span></span></label><button id="run" type="submit">Запустить моделирование</button></form>
<p id="status"></p><div id="progress" class="progress" aria-live="polite"><div class="progress-track"><div id="progress-fill" class="progress-fill"></div></div><div id="progress-label" class="progress-label"></div></div><div class="split"><section class="panel"><h2>Стопка пластин и траектории <span class="help" tabindex="0" data-tip="Каждая цветная параллелограммная пластина — один физический слой из run.json. Это вид только с передней стороны: боковые и нижние грани намеренно не рисуются. Пластины разнесены исключительно для читабельности.">?</span></h2><label>Окраска слоёв <span class="help" tabindex="0" data-tip="Выберите рассчитанную величину. Светлый цвет означает большее значение в данном слое только для выбранного запуска; это не сравнение разных запусков.">?</span><select id="metric" disabled><option value="tid">TID, Гр</option><option value="edep">Полное энерговыделение</option><option value="ion">Ионизирующее энерговыделение</option><option value="niel">Diagnostic NIEL</option><option value="niel_transport">Transport NIEL</option></select></label><div class="scene-wrap"><canvas id="scene" class="scene" width="600" height="410"></canvas><div class="source-badge">ИСТОЧНИК <b>→ +Z</b><small>вход в первый слой</small></div></div><div id="layer-key" class="layer-key"></div><div id="scene-stats" class="note"><span class="outcome passed">Зелёный — прошёл</span>; <span class="outcome stopped">красный — остановился</span>; <span class="outcome reflected">оранжевый — отразился</span>; <span class="outcome side">голубой — вышел сбоку</span>. <span class="help" tabindex="0" data-tip="Исход фиксируется Geant4 для первичной частицы после её выхода из расчётного мира или остановки. Вторичные треки показаны оранжевым. До запуска отображается только геометрия.">?</span></div><p class="legend">Луч входит слева и проходит пластины строго по порядку: первая пластина — входной слой, например coverglass. Толщины показаны в подписи; визуальное расстояние между пластинами не является масштабом толщины.</p></section><section class="panel"><h2>Структура выбранного элемента <span class="help" tabindex="0" data-tip="Состав, плотность, толщина и источник показаны для каждого слоя. Это те же параметры, которые передаются в Geant4, а не художественная схема.">?</span></h2><p id="structure-text"></p><div id="layer-preview" class="layer-list"></div></section></div>
<section class="panel" id="theory"><details open><summary><b>Теория: что делает модель и как читать результат</b> <span class="help" tabindex="0" data-tip="Это краткая методика именно данной программы: от одного события Geant4 до дозы при заданной fluence.">?</span></summary><p><b>1. Геометрия.</b> Выбранная структура превращается в последовательность реальных слоёв с составом, плотностью и толщиной. Частица входит слева в первый слой (при выбранном coverglass — сначала в SiO₂), затем пересекает остальные слои.</p><p><b>2. Монте‑Карло транспорт.</b> Geant4 генерирует заданное число одинаковых первичных протонов или электронов с энергией <i>E</i>. Для каждого шага моделируются электромагнитные и ядерные взаимодействия из physics list <code>QGSP_BIC_AllHP</code>. Программа суммирует, сколько энергии осталось в каждом слое и какие вторичные частицы возникли.</p><p><b>3. Почему «прошёл» не значит «панель не повреждена».</b> Тонкий перовскитный поглотитель обычно имеет толщину порядка 0,3–0,8 мкм. Протон 1–10 МэВ и электрон 1 МэВ имеют пробег существенно больше такой толщины, поэтому они закономерно выходят с другой стороны. При этом по пути они всё равно передают энергию и могут создавать радиационные дефекты. Статус «остановился» — характеристика траектории, а не критерий работоспособности панели.</p><p><b>4. Переход от одного события к облучению.</b> Geant4 считает отклик на одну частицу. Затем он линейно пересчитывается на выбранную fluence Φ (частиц/см²). Поверхностная плотность слоя: <code>σ = ρ·t·10⁻⁷</code>, где ρ в г/см³, t в нм. Это позволяет сравнивать тонкие и толстые слои корректно по массе.</p><p><b>5. Что означает таблица.</b> <code>Edep</code> — вся переданная энергия; <code>Eion</code> — её ионизирующая часть; <code>TID</code> — поглощённая ионизирующая доза в Гр; <code>Transport NIEL</code> и <code>Diagnostic NIEL</code> — два раздельных счётчика неионизирующей энергии; <code>DDD</code> — NIEL, нормированная на массу слоя и fluence. Глубинный профиль показывает, в какой части конкретного слоя эта энергия выделилась.</p><p><b>6. На что можно делать вывод.</b> TID/NIEL/DDD — физический отклик материала. Для вывода «панель работает» нужна отдельная экспериментальная калибровка зависимости <code>DDD → PCE</code> для той же архитектуры, частицы и энергии. Поэтому сайт не подменяет расчёт дозы автоматическим прогнозом КПД.</p></details></section>
<section class="panel"><h2>Что рассчитано и как это интерпретировать</h2><table><tr><th>Величина</th><th>Как получается</th><th>Что отражает / на что влияет</th></tr><tr><td>Полное энерговыделение <code>Edep</code>, МэВ</td><td>Σ <code>G4Step::GetTotalEnergyDeposit()</code> в слое.</td><td>Полная передача энергии; после массовой нормировки даёт полную поглощённую дозу.</td></tr><tr><td>Ионизирующее энерговыделение, МэВ</td><td><code>Eion = Edep − Enonion,transport</code>.</td><td>Ионизация, нагрев и возможные эффекты в интерфейсах; исходная величина для TID, но не число дефектов.</td></tr><tr><td>Diagnostic NIEL, МэВ</td><td>Σ <code>G4NIELCalculator</code> с ICRU49 nuclear-stopping model.</td><td>Диагностическая оценка энергии смещения; требует benchmark с SRIM/экспериментом.</td></tr><tr><td>Transport non-ionizing energy, МэВ</td><td>Σ <code>G4Step::GetNonIonizingEnergyDeposit()</code>.</td><td>Независимый транспортный счётчик неионизирующей энергии; показывается отдельно от diagnostic NIEL.</td></tr><tr><td>TID, Гр</td><td><div class="formula">σ = ρ·t·10⁻⁷ [г/см²]<br>TID = Eion/primary · Φ · 1.602176634·10⁻¹³ /(σ·10⁻³)</div></td><td>Ионизационная поглощённая доза конкретного слоя. Полная absorbed dose из Edep сохраняется отдельно.</td></tr><tr><td>DDD, МэВ/г</td><td><div class="formula">DDD = NIEL/primary · Φ / σ</div></td><td>Массово-нормированная повреждающая энергия. Не равна PCE и не превращается в PCE без калибровки. Для электронов намеренно «—».</td></tr></table></section>
<div id="result"></div><p class="legend">Для быстрых запусков raw CSV содержит выборку реальных шагов первого события для 3D. Все события без потери суммируются Geant4 в таблицах по слоям и глубинном профиле.</p>
<script>
let opts,geo=null,yaw=-.72,pitch=.48,drag=null;const el=id=>document.getElementById(id),fmt=x=>Number(x).toExponential(4),nfmt=(x,k)=>x===null||x===undefined||Number.isNaN(Number(x))?'—':(k==='exp'?Number(x).toExponential(3):Number(x).toPrecision(6));
function option(s,v,t){let x=document.createElement('option');x.value=v;x.textContent=t;s.append(x)}
function esc(x){return String(x).replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]))}
function color(i,intensity=1){let h=(i*57+195)%360;return `hsla(${h},72%,${35+intensity*25}%,.82)`}
function selected(){return opts.structures.find(x=>x.id===el('structure').value)}
function showStructure(s){el('structure-text').textContent=s.description_ru;let h='<table><tr><th>Слой</th><th>Материал / состав</th><th>Толщина</th><th>Источник параметра</th></tr>';s.layers.forEach(l=>h+=`<tr><td>${esc(l.name)}</td><td><b>${esc(l.material)}</b><br>${esc(Object.entries(l.atoms).map(x=>x[0]+': '+x[1]).join(', '))}<br>ρ=${l.density_g_cm3} г/см³</td><td>${nfmt(l.thickness_nm,'num')} нм</td><td>${esc(l.source)}</td></tr>`);el('layer-preview').innerHTML=h+'</table>';drawScene({layers:s.layers,tracks:[]})}
async function init(){opts=await(await fetch('/api/options')).json();opts.particles.forEach(p=>option(el('particle'),p.id,p.label));opts.structures.forEach(s=>option(el('structure'),s.id,s.label));opts.fluence_cm2.forEach(x=>option(el('fluence'),x,fmt(x)));opts.limits.coverglass_um.forEach(x=>option(el('cover'),x,x));el('particle').onchange=setEnergy;el('structure').onchange=structureChanged;setEnergy();structureChanged();bindScene()}
function setEnergy(){let p=opts.particles.find(x=>x.id===el('particle').value);el('energy').value=p.default_energy;el('energy').min=p.min_energy;el('energy').max=p.max_energy}
function structureChanged(){let s=selected();el('cover').disabled=s.embedded_cover;if(s.embedded_cover){el('cover').value='0';el('step').value='1000'}else if(el('step').value==='1000')el('step').value='10';el('metric').disabled=true;showStructure(s)}
function project(p){let[x,y,z]=p,cy=Math.cos(yaw),sy=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);let xr=x*cy-z*sy,zr=x*sy+z*cy,yr=y*cp-zr*sp;zr=y*sp+zr*cp;let q=2.9+zr;return [300+210*xr/q,205-210*yr/q]}
function face(ctx,pts,fill,stroke){ctx.beginPath();pts.forEach((p,i)=>{let q=project(p);i?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.stroke()}
function outcomeColor(x){return x==='прошёл'?'#39f59b':x==='остановился'?'#ff5364':x==='отразился'?'#ffae3d':x==='вышел сбоку'?'#55a8ff':'#fff'}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d');ctx.clearRect(0,0,c.width,c.height);ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let layers=g.layers||[],weights=layers.map(l=>Math.max(.07,Math.log10(Number(l.thickness_nm)+1)));let sum=weights.reduce((a,b)=>a+b,0),z=-1;let vals=(g.metric||{});layers.forEach((l,i)=>{let dz=2*weights[i]/sum,z1=z+dz,v=vals[l.name]||0,max=Math.max(1,...Object.values(vals)),int=.25+.75*Math.log10(1+v)/Math.log10(1+max);let a=[[-.82,-.55,z],[.82,-.55,z],[.82,.55,z],[-.82,.55,z]],b=a.map(p=>[p[0],p[1],z1]);face(ctx,[a[0],a[1],b[1],b[0]],color(i,int*.8),'#9bb0c3');face(ctx,[a[1],a[2],b[2],b[1]],color(i,int),'#9bb0c3');face(ctx,[b[0],b[1],b[2],b[3]],color(i,int*1.1),'#d8e7f3');let q=project([.88,.58,z+dz/2]);ctx.fillStyle='#eaf3fb';ctx.font='12px system-ui';ctx.fillText(l.name,q[0],q[1]);z=z1});let tracks=g.tracks||[];let maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>[.65*p[0]/maxxy,.45*p[1]/maxxy,-1+2*p[2]/Math.max(1,...tracks.flatMap(q=>q.points.map(r=>r[2])))]);ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:2.8;ctx.stroke();if(!i&&pts.length){let q=project(pts[pts.length-1]);ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Primary: цвет соответствует исходу; оранжевые: вторичные/выборка':'Предпросмотр геометрии — запустите расчёт для треков',12,24)}
function plateThickness(l){let n=Number(l.thickness_nm)||0;return n>=1000?`${(n/1000).toPrecision(4)} мкм`:`${n.toPrecision(4)} нм`}
function plateName(l){return l.name==='coverglass'?'CoverGlass (SiO₂)':l.name}
function polygon(ctx,points,fill){ctx.beginPath();points.forEach((p,i)=>i?ctx.lineTo(p[0],p[1]):ctx.moveTo(p[0],p[1]));ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.lineWidth=1.4;ctx.strokeStyle='#b8d0e5';ctx.stroke()}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{};ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let n=Math.max(1,layers.length),left=105,right=45,step=n===1?0:(c.width-left-right-115)/(n-1),w=Math.min(120,Math.max(58,n===1?210:step*.9)),h=Math.min(190,Math.max(112,280-n*7)),skew=Math.min(24,w*.18),baseY=216,max=Math.max(1,...Object.values(vals).map(Number));let centers=[],starts=[],total=layers.reduce((a,l)=>a+(Number(l.thickness_nm)||0),0),acc=0;layers.forEach((l,i)=>{let x=n===1?195:left+i*step,y=baseY+(i-(n-1)/2)*8,v=Number(vals[l.name])||0,int=.25+.75*Math.log10(1+v)/Math.log10(1+max),points=[[x,y-h/2],[x+w,y-h/2-skew],[x+w,y+h/2-skew],[x,y+h/2]];polygon(ctx,points,color(i,int));let text=plateName(l),text2=plateThickness(l);ctx.fillStyle='#f6fbff';ctx.textAlign='center';ctx.font='700 12px system-ui';ctx.fillText(text,x+w/2,y-5);ctx.font='11px system-ui';ctx.fillText(text2,x+w/2,y+13);centers.push([x+w/2,y-skew/2]);starts.push(acc);acc+=Number(l.thickness_nm)||0});let key=layers.map((l,i)=>`<span><i style="background:${color(i,.72)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');el('layer-key').innerHTML=key;let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');if(layers.length){ctx.strokeStyle='#eaf3fb';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,baseY);ctx.lineTo(centers[0][0]-w*.58,baseY);ctx.stroke();ctx.fillStyle='#eaf3fb';ctx.beginPath();ctx.moveTo(centers[0][0]-w*.58,baseY);ctx.lineTo(centers[0][0]-w*.58-10,baseY-5);ctx.lineTo(centers[0][0]-w*.58-10,baseY+5);ctx.fill();ctx.fillStyle='#eaf3fb';ctx.textAlign='left';ctx.font='12px system-ui';ctx.fillText('пучок',20,baseY-10)}let tracks=g.tracks||[],maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let depth=Math.max(0,Math.min(total,p[2])),layer=Math.min(layers.length-1,starts.findIndex((s,k)=>depth<s+(Number(layers[k].thickness_nm)||0)));if(layer<0)layer=layers.length-1;let thickness=Math.max(1,Number(layers[layer].thickness_nm)||1),frac=(depth-starts[layer])/thickness,center=centers[layer]||[c.width/2,baseY];return [center[0]+(frac-.5)*w*.72,center[1]+Math.max(-20,Math.min(20,p[1]/maxxy*20))]});ctx.beginPath();pts.forEach((p,k)=>k?ctx.lineTo(...p):ctx.moveTo(...p));ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke();if(!i&&pts.length){let q=pts[pts.length-1];ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.textAlign='left';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Цвет линии — исход первичной частицы; оранжевые — вторичные':'Вид спереди: пластины разнесены для понятной структуры',12,25)}
function bindScene(){el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
function drawVolumePlate(ctx,front,edge,fill){let back=front.map(p=>[p[0]+edge[0],p[1]+edge[1]]);polygon(ctx,back,fill.replace('%,.82)', '%,.20)'));polygon(ctx,[front[0],front[3],back[3],back[0]],'rgba(120,180,220,.22)');polygon(ctx,[front[2],front[3],back[3],back[2]],'rgba(80,135,185,.24)');polygon(ctx,[front[1],back[1],back[2],front[2]],'rgba(120,180,220,.35)');polygon(ctx,[front[0],front[1],back[1],back[0]],'rgba(215,235,250,.25)');polygon(ctx,front,fill)}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{};ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let n=Math.max(1,layers.length),left=105,right=45,step=n===1?0:(c.width-left-right-115)/(n-1),w=Math.min(120,Math.max(n>5?38:58,n===1?210:step*.86)),h=Math.min(190,Math.max(102,280-n*8)),slant=Math.sin(yaw)*Math.min(28,w*.22),height=h*(.82+.18*Math.cos(pitch)),edge=[10*Math.cos(yaw),-9*Math.sin(pitch)],baseY=216,max=Math.max(1,...Object.values(vals).map(Number)),centers=[],starts=[],total=layers.reduce((a,l)=>a+(Number(l.thickness_nm)||0),0),acc=0;layers.forEach((l,i)=>{let x=n===1?195:left+i*step,y=baseY+(i-(n-1)/2)*8,v=Number(vals[l.name])||0,int=.25+.75*Math.log10(1+v)/Math.log10(1+max),front=[[x,y-height/2],[x+w,y-height/2-slant],[x+w,y+height/2-slant],[x,y+height/2]];drawVolumePlate(ctx,front,edge,color(i,int));let label=n>5?String(i+1):plateName(l),sub=n>5?'':plateThickness(l);ctx.fillStyle='#f6fbff';ctx.textAlign='center';ctx.font='700 12px system-ui';ctx.fillText(label,x+w/2,y-5);ctx.font='11px system-ui';ctx.fillText(sub,x+w/2,y+13);centers.push([x+w/2+edge[0]/2,y-slant/2+edge[1]/2]);starts.push(acc);acc+=Number(l.thickness_nm)||0});el('layer-key').innerHTML=layers.map((l,i)=>`<span><i style="background:${color(i,.72)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');if(layers.length){ctx.strokeStyle='#eaf3fb';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,baseY);ctx.lineTo(centers[0][0]-w*.58,baseY);ctx.stroke();ctx.fillStyle='#eaf3fb';ctx.beginPath();ctx.moveTo(centers[0][0]-w*.58,baseY);ctx.lineTo(centers[0][0]-w*.58-10,baseY-5);ctx.lineTo(centers[0][0]-w*.58-10,baseY+5);ctx.fill();ctx.font='12px system-ui';ctx.textAlign='left';ctx.fillText('пучок',20,baseY-10)}let tracks=g.tracks||[],maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),layer=starts.findIndex((s,k)=>d<s+(Number(layers[k].thickness_nm)||0));if(layer<0)layer=layers.length-1;let frac=(d-starts[layer])/Math.max(1,Number(layers[layer].thickness_nm)||1),center=centers[layer]||[c.width/2,baseY];return [center[0]+(frac-.5)*w*.72,center[1]+Math.max(-20,Math.min(20,p[1]/maxxy*20))]});ctx.beginPath();pts.forEach((p,k)=>k?ctx.lineTo(...p):ctx.moveTo(...p));ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke();if(!i&&pts.length){let q=pts[pts.length-1];ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.textAlign='left';ctx.fillText(tracks.length?'Перетащите сцену: объёмный вид пластин поворачивается':'Перетащите сцену для объёмного поворота пластин',12,25)}
function bindScene(){let c=el('scene');c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.012;pitch=Math.max(-1.15,Math.min(1.15,pitch+(e.clientY-drag[1])*.01));drag=[e.clientX,e.clientY];if(geo)drawScene(geo)};c.onpointerup=()=>drag=null;c.onpointercancel=()=>drag=null;el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{},weights=layers.map(l=>Math.max(.08,Math.log10(Number(l.thickness_nm)+1))),sum=weights.reduce((a,b)=>a+b,0),z=-.72,faces=[],hue=i=>(i*57+195)%360,shade=(i,a)=>`hsla(${hue(i)},72%,52%,${a})`;ctx.clearRect(0,0,c.width,c.height);ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);layers.forEach((l,i)=>{let dz=1.44*weights[i]/sum,z1=z+dz,a=[[-.9,-.55,z],[.9,-.55,z],[.9,.55,z],[-.9,.55,z]],b=a.map(p=>[p[0],p[1],z1]);faces.push({p:a,f:shade(i,.18)},{p:b,f:shade(i,.23)},{p:[a[0],a[1],b[1],b[0]],f:shade(i,.30)},{p:[a[1],a[2],b[2],b[1]],f:shade(i,.38)},{p:[a[2],a[3],b[3],b[2]],f:shade(i,.28)},{p:[a[3],a[0],b[0],b[3]],f:shade(i,.22)});z=z1});faces.sort((a,b)=>a.p.reduce((s,p)=>s+project(p)[2],0)-b.p.reduce((s,p)=>s+project(p)[2],0));faces.forEach(f=>face(ctx,f.p,f.f,'#b8d5ee'));let total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),starts=[],acc=0;layers.forEach(l=>{starts.push(acc);acc+=Number(l.thickness_nm)||0});let tracks=g.tracks||[],primaryEnd=null;tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),k=starts.findIndex((s,j)=>d<s+(Number(layers[j].thickness_nm)||0));if(k<0)k=layers.length-1;let frac=(d-starts[k])/Math.max(1,Number(layers[k].thickness_nm)||1),vz=-.72+weights.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*weights[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]});if(!i&&pts.length)primaryEnd=pts[pts.length-1];ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.strokeStyle=i?'#ffb13b':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke()});let source=project([0,0,-1.25]),entry=project([0,0,-.72]);ctx.beginPath();ctx.moveTo(source[0],source[1]);ctx.lineTo(entry[0],entry[1]);ctx.strokeStyle='#45f3a5';ctx.lineWidth=3;ctx.stroke();if(primaryEnd&&g.first_outcome==='прошёл'){let a=project(primaryEnd),b=project([primaryEnd[0],primaryEnd[1],1.05]);ctx.setLineDash([6,4]);ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.strokeStyle='#45f3a5';ctx.stroke();ctx.setLineDash([])}else if(primaryEnd&&g.first_outcome==='остановился'){let q=project(primaryEnd);ctx.fillStyle='#ff5662';ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}el('layer-key').innerHTML=layers.map((l,i)=>`<span><i style="background:${shade(i,.8)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Та же 3D-геометрия, что на полноэкранной странице':'Предпросмотр: единая полупрозрачная многослойная пластина',12,24)}
function bindScene(){let c=el('scene');c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.008;pitch=Math.max(-1.2,Math.min(1.2,pitch+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];if(geo)drawScene(geo)};c.onpointerup=()=>drag=null;c.onpointercancel=()=>drag=null;el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
el('form').onsubmit=async e=>{e.preventDefault();el('run').disabled=true;el('status').textContent='Создаётся задача…';el('result').innerHTML='';let p={particle:el('particle').value,structure:el('structure').value,energy_MeV:el('energy').value,fluence_cm2:el('fluence').value,coverglass_um:el('cover').value,events:el('events').value,threads:el('threads').value,max_step_nm:el('step').value,adaptive_step_by_depth_bin:el('adaptive').checked};let r=await fetch('/api/run',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(p)}),j=await r.json();if(!r.ok){el('status').innerHTML='<span class="bad">'+j.error+'</span>';el('run').disabled=false;return}poll(j.id)};
function showProgress(j){let active=j.status==='моделирование Geant4'||j.status==='обработка результатов',box=el('progress');box.classList.toggle('visible',active);if(!active)return;let percent=Math.max(0,Math.min(100,Number(j.progress_percent)||0));el('progress-fill').style.width=percent+'%';let seconds=Number(j.elapsed_seconds)||0;if(j.status==='обработка результатов'){el('progress-label').textContent='Geant4 завершён (100 %). Формируются компактные таблицы и HTML-отчёт…';return}el('progress-label').textContent=`Geant4: ${percent.toFixed(1)} % — обработано ${j.events_completed||0} из ${j.events_total||0} первичных частиц; прошло ${seconds.toFixed(1)} с.`}
async function poll(id){let j=await(await fetch('/api/jobs/'+id)).json();el('status').textContent='Статус: '+j.status;showProgress(j);if(j.status==='готово'){el('run').disabled=false;el('progress').classList.remove('visible');show(j);return}if(j.status==='ошибка'){el('run').disabled=false;el('progress').classList.remove('visible');el('status').innerHTML='<span class="bad">Ошибка: '+j.error+'</span>';return}setTimeout(()=>poll(id),1000)}
function outcomeClass(k){return k==='прошёл'?'passed':k==='остановился'?'stopped':k==='отразился'?'reflected':'side'}
function tip(t){return `<span class="help" tabindex="0" data-tip="${t}">?</span>`}
function show(j){let rows=j.fluence||[],s=j.request,g=j.geometry;el('structure-text').textContent=s.structure_description;let sums={};(j.summary||[]).forEach(x=>sums[x.layer_name]=x);let metricSets={tid:{},edep:{},ion:{},niel:{},niel_transport:{}};rows.forEach(r=>metricSets.tid[r.layer_name]=Number(r.tid_Gy)||0);Object.values(sums).forEach(x=>{metricSets.edep[x.layer_name]=Number(x.edep_MeV)||0;metricSets.ion[x.layer_name]=Number(x.edep_ionizing_MeV)||0;metricSets.niel[x.layer_name]=Number(x.niel_diagnostic_MeV)||0;metricSets.niel_transport[x.layer_name]=Number(x.niel_transport_MeV)||0});el('metric').disabled=false;drawScene({layers:s.layers,tracks:g.tracks,first_outcome:g.first_outcome,metric:metricSets[el('metric').value],metrics:metricSets});let o=g.outcomes||{},stat=['прошёл','остановился','отразился','вышел сбоку'].map(k=>`<span class="outcome ${outcomeClass(k)}">${k}: ${o[k]||0}</span>`).join(' · ');el('scene-stats').innerHTML=`Исходы первичных: ${stat}. Вторичных треков: ${g.secondary_tracks||0}. Цвет primary-трека первого события: ${g.first_outcome}. ${tip('Исход показывает транспортную судьбу первичной частицы. Он не означает автоматически сохранение или потерю эффективности фотоэлемента.')}`;let h='<h2>Все сохранённые величины Geant4 и производные дозы '+tip('Все численные значения ниже сохранены для текущего запуска. Окончательная работоспособность/PCE требует отдельной экспериментальной DDD→PCE калибровки.')+'</h2><p class="note">Физический отклик рассчитан. Работоспособность/PCE не определена без отдельной экспериментальной калибровки. Выберите величину над 3D-моделью: светлее = больше значение в этом слое.</p><table><tr><th>Слой '+tip('Logical volume и материал, для которого собраны отдельные значения.')+'</th><th>Edep, МэВ '+tip('Полная энергия, отданная частицей в слое.')+'</th><th>Eion, МэВ '+tip('Ионизирующая часть энерговыделения: Edep минус transport non-ionizing energy.')+'</th><th>NIEL diagnostic, МэВ '+tip('Оценка G4NIELCalculator; используйте после проверки с SRIM/экспериментом.')+'</th><th>NIEL transport, МэВ '+tip('GetNonIonizingEnergyDeposit: независимый транспортный счётчик.')+'</th><th>Шаги '+tip('Число Geant4 шагов, попавших в слой.')+'</th><th>σ, г/см² '+tip('Поверхностная плотность слоя: плотность × толщина. Нужна для нормировки TID и DDD.')+'</th><th>Полная доза, Гр '+tip('Полный Edep, нормированный на массу и fluence.')+'</th><th>TID, Гр '+tip('Ионизирующая Eion, нормированная на массу и выбранную fluence.')+'</th><th>DDD diagnostic, МэВ/г '+tip('Diagnostic NIEL, нормированный по поверхностной плотности и fluence.')+'</th><th>DDD transport, МэВ/г '+tip('Transport non-ionizing energy, нормированная по поверхностной плотности и fluence.')+'</th></tr>';rows.forEach(r=>{let x=sums[r.layer_name]||{};h+=`<tr><td>${esc(r.layer_name)}</td><td>${nfmt(x.edep_MeV,'exp')}</td><td>${nfmt(x.edep_ionizing_MeV,'exp')}</td><td>${nfmt(x.niel_diagnostic_MeV,'exp')}</td><td>${nfmt(x.niel_transport_MeV,'exp')}</td><td>${nfmt(x.steps,'num')}</td><td>${nfmt(r.areal_density_g_cm-2,'exp')}</td><td>${nfmt(r.absorbed_dose_total_Gy,'num')}</td><td>${nfmt(r.tid_Gy,'num')}</td><td>${nfmt(r.ddd_MeV_g,'exp')}</td><td>${nfmt(r.ddd_transport_MeV_g,'exp')}</td></tr>`});h+='</table><h3>Выборка реальных треков '+tip('Показывается ограниченная выборка шагов Geant4 первого события, чтобы HTML оставался лёгким. Полный CSV доступен по ссылке ниже.')+'</h3><table><tr><th>Track ID</th><th>Частица</th><th>Точек</th><th>Кинетическая энергия: начало → конец, МэВ</th></tr>';(g.tracks||[]).forEach(t=>{let a=t.points[0],b=t.points[t.points.length-1];h+=`<tr><td>${t.track}</td><td>${esc(t.particle)}</td><td>${t.points.length}</td><td>${nfmt(a[3],'exp')} → ${nfmt(b[3],'exp')}</td></tr>`});h+='</table><p>Полный набор значений каждого шага (<code>event, track, layer, particle, depth, step, Edep, обе NIEL, Eion, pre/post kinetic energy, x, y</code>): <a href="/files/'+j.id+'/transport_nt_steps.csv" target="_blank">raw CSV Geant4</a>. Также: <a href="/files/'+j.id+'/run.json" target="_blank">run.json</a> · <a href="/files/'+j.id+'/manifest.json" target="_blank">manifest</a> · <a href="/files/'+j.id+'/depth_profile.csv" target="_blank">глубинный профиль</a>.</p>';if(j.report)h+=`<p><a href="${j.report}" target="_blank">Открыть подробный русский HTML-отчёт</a></p>`;el('result').innerHTML=h}
function energyText(x){let e=Number(x);return !Number.isFinite(e)?'—':e<1?`${(e*1000).toPrecision(4)} кэВ`:`${e.toPrecision(4)} МэВ`}
const showBase=show;show=function(j){showBase(j);let s=j.request||{},cover=Number(s.coverglass_um),coverText=Number.isFinite(cover)?`${cover.toPrecision(4)} мкм${cover>=1000?` (${(cover/1000).toPrecision(4)} мм)`:''}`:'—';el('result').insertAdjacentHTML('afterbegin',`<div class="note"><b>Фактически сохранённые параметры запуска:</b> ${esc(s.particle||'—')}, ${energyText(s.energy_MeV)}, ${s.events||'—'} первичных частиц, coverglass: ${coverText}. Эти значения прочитаны из <code>run.json</code>; 50 кэВ = 0,05 МэВ, а 150 мкм = 0,15 мм.</div><p><a href="/visualization/${j.id}" target="_blank">Открыть отдельную полноэкранную 3D-визуализацию этого запуска</a></p>`)};
init();</script></body></html>"""


def serve(host: str, port: int, binary: str) -> None:
    if host not in {"127.0.0.1", "localhost"}:
        raise ValueError("По соображениям безопасности интерфейс разрешено запускать только на 127.0.0.1/localhost.")
    resolved_binary = Path(binary)
    if not resolved_binary.is_absolute():
        resolved_binary = (ROOT / resolved_binary).resolve()
    if not resolved_binary.exists():
        raise FileNotFoundError(f"Не найден Geant4 executable: {resolved_binary}")
    jobs = Jobs(resolved_binary)

    class Handler(BaseHTTPRequestHandler):
        def _json(self, status: int, payload: dict[str, Any]) -> None:
            encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False).encode("utf-8")
            self.send_response(status); self.send_header("Content-Type", "application/json; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded)

        def do_GET(self) -> None:  # noqa: N802
            if self.path == "/":
                encoded = PAGE.encode("utf-8")
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/manual":
                manual = ROOT / "docs" / "technical-manual-ru.html"
                if manual.exists():
                    encoded = manual.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Большой технический отчёт не найден."}); return
            if self.path == "/api/options": self._json(200, options()); return
            if self.path.startswith("/visualization/"):
                run_id = self.path.rsplit("/", 1)[-1]
                if run_id.isalnum() and (ROOT / "results" / "interface" / run_id / "run.json").exists():
                    encoded = VIS_PAGE.encode("utf-8")
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Визуализация запуска не найдена."}); return
            if self.path.startswith("/api/visualization/"):
                run_id = self.path.rsplit("/", 1)[-1]
                root = ROOT / "results" / "interface" / run_id
                if run_id.isalnum() and (root / "run.json").exists():
                    try:
                        self._json(200, _visualization_data(root))
                    except (OSError, ValueError, json.JSONDecodeError) as error:
                        self._json(500, {"error": str(error)})
                    return
                self._json(404, {"error": "Данные запуска не найдены."}); return
            if self.path.startswith("/api/jobs/"):
                job = jobs.get(self.path.rsplit("/", 1)[-1])
                self._json(200, job) if job else self._json(404, {"error": "Задача не найдена."})
                return
            if self.path.startswith("/files/"):
                parts = self.path.split("/")
                allowed = {"report-ru.html", "run.json", "manifest.json", "layer_summary.csv", "depth_profile.csv", "fluence_response.csv", "transport_nt_steps.csv", "geant4.log"}
                if len(parts) == 4 and parts[2].isalnum() and parts[3] in allowed:
                    report = ROOT / "results" / "interface" / parts[2] / parts[3]
                    if report.exists():
                        data = report.read_bytes()
                        content_type = "text/html; charset=utf-8" if report.suffix == ".html" else "text/plain; charset=utf-8"
                        self.send_response(200); self.send_header("Content-Type", content_type); self.send_header("Content-Length", str(len(data))); self.end_headers(); self.wfile.write(data); return
                self._json(404, {"error": "Файл не найден."}); return
            self._json(404, {"error": "Неизвестный адрес."})

        def do_POST(self) -> None:  # noqa: N802
            if self.path != "/api/run": self._json(404, {"error": "Неизвестный адрес."}); return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if length <= 0 or length > 65536: raise ValueError("Некорректный размер запроса.")
                job = jobs.start(json.loads(self.rfile.read(length).decode("utf-8")))
                self._json(202, {"id": job["id"], "status": job["status"]})
            except (ValueError, json.JSONDecodeError) as error:
                self._json(400, {"error": str(error)})

        def log_message(self, _format: str, *_args: Any) -> None:  # noqa: D401
            return

    server = ThreadingHTTPServer((host, port), Handler)
    print(f"Интерфейс запущен: http://{host}:{port}/")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("Интерфейс остановлен.")
    finally:
        server.server_close()
