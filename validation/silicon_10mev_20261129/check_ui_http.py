"""Exercise actual local HTTP UI + Geant4 in a sandbox without history writes."""
import json
import socket
import sys
import threading
import time
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "python"))
from pvspace import webui  # noqa: E402


def main():
    sandbox = HERE / "ui_http_sandbox"
    sandbox.mkdir(exist_ok=False)
    for name in ("config", "data", "docs"):
        (sandbox / name).symlink_to(ROOT / name, target_is_directory=True)
    webui.ROOT = sandbox
    # The same request handler and job worker are used, but this diagnostic
    # must not update or reindex the user's normal experiment history.
    webui.record_history = lambda *args, **kwargs: None
    webui.reindex_existing_runs = lambda: None
    webui.list_runs = lambda *args, **kwargs: []
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    binary = str(HERE / "app_build/perovskite-sim")
    server = threading.Thread(target=webui.serve, args=("127.0.0.1", port, binary), daemon=True)
    server.start()
    base = f"http://127.0.0.1:{port}"
    for _ in range(100):
        try:
            page = urlopen(base + "/", timeout=5).read().decode("utf-8")
            break
        except URLError:
            time.sleep(.1)
    else:
        raise RuntimeError("Isolated local server did not start")
    for text in ('id="silicon-niel-mode"', 'si_proton_hybrid_v1',
                 "silicon_niel_mode:el('silicon-niel-mode').value", "Контроль Si: отдельная оценка NIEL"):
        if text not in page:
            raise AssertionError(f"Missing control in served page: {text}")
    options = json.load(urlopen(base + "/api/options"))
    if not any(x["id"] == "screen_si_control" for x in options["structures"]):
        raise AssertionError("Silicon control missing from live options")
    payload = {"particle": "proton", "structure": "screen_si_control", "energy_MeV": 10,
               "fluence_cm2": 1e12, "coverglass_um": 0, "events": 100000,
               "threads": 2, "max_step_nm": 100, "silicon_niel_mode": "si_proton_hybrid_v1"}
    request = Request(base + "/api/run", json.dumps(payload).encode(),
                      {"Content-Type": "application/json"}, method="POST")
    job = json.load(urlopen(request))
    print("UI job", job["id"], flush=True)
    while True:
        job = json.load(urlopen(base + "/api/jobs/" + job["id"], timeout=20))
        if job["status"] in {"готово", "ошибка", "отменено"}:
            break
        time.sleep(1)
    if job["status"] != "готово":
        raise RuntimeError(f"UI job failed: {job}")
    layer = job["silicon_niel"]["layers"][0]
    if not layer["energy_coverage_complete"] or layer["combined_effective_MeV_cm2_g"] <= 0:
        raise AssertionError("Missing valid non-zero Si result in UI job")
    if job.get("ranking") is not None:
        raise AssertionError("Si validation was ranked with application history")
    path = base + "/files/" + job["id"] + "/silicon_niel.json"
    exported = json.load(urlopen(path))
    if exported["layers"][0] != layer:
        raise AssertionError("HTTP export does not match live UI result")
    output = {"url_tested": base, "request": payload, "job_id": job["id"],
              "status": job["status"], "silicon_niel": job["silicon_niel"],
              "ranking": job.get("ranking"), "legacy_ddd": job["fluence"][0].get("ddd_transport_MeV_g"),
              "sandbox_run_dir": job["run_dir"]}
    if output["legacy_ddd"] is not None:
        raise AssertionError("Legacy DDD should not be presented for Si hybrid mode")
    (sandbox / "http_validation.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(output, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
