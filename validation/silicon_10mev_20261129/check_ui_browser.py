"""Headless Firefox end-to-end UI check, isolated from real experiment history."""
import base64
import json
import socket
import subprocess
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


def free_port():
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return probe.getsockname()[1]


def call(url, payload=None, method=None):
    body = json.dumps(payload).encode() if payload is not None else None
    req = Request(url, body, {"Content-Type": "application/json"}, method=method)
    return json.load(urlopen(req, timeout=60))


def main():
    label = sys.argv[1] if len(sys.argv) > 1 else "ui_browser_sandbox"
    if not label.replace("_", "").isalnum():
        raise ValueError("sandbox label must be alphanumeric/underscore")
    sandbox = HERE / label
    sandbox.mkdir(exist_ok=False)
    for name in ("config", "data", "docs"):
        (sandbox / name).symlink_to(ROOT / name, target_is_directory=True)
    webui.ROOT = sandbox
    webui.record_history = lambda *args, **kwargs: None
    webui.reindex_existing_runs = lambda: None
    webui.list_runs = lambda *args, **kwargs: []
    ui_port, driver_port = free_port(), free_port()
    base = f"http://127.0.0.1:{ui_port}"
    threading.Thread(target=webui.serve,
                     args=("127.0.0.1", ui_port, str(ROOT / "build/perovskite-sim")),
                     daemon=True).start()
    log = (sandbox / "geckodriver.log").open("w", encoding="utf-8")
    driver = subprocess.Popen(["geckodriver", "--host", "127.0.0.1", "--port", str(driver_port)],
                              stdout=log, stderr=subprocess.STDOUT)
    endpoint = f"http://127.0.0.1:{driver_port}"
    session = None
    try:
        for _ in range(300):
            try:
                call(endpoint + "/status")
                break
            except URLError:
                if driver.poll() is not None:
                    raise RuntimeError("geckodriver exited during startup")
                time.sleep(.1)
        else:
            raise RuntimeError("geckodriver did not start")
        created = call(endpoint + "/session", {"capabilities": {"alwaysMatch": {
            "browserName": "firefox", "moz:firefoxOptions": {"args": ["-headless"]}}}}, "POST")
        session = created["value"]["sessionId"]
        prefix = endpoint + "/session/" + session
        call(prefix + "/window/rect", {"width": 1440, "height": 1000}, "POST")
        call(prefix + "/url", {"url": base + "/"}, "POST")

        def js(script):
            return call(prefix + "/execute/sync", {"script": script, "args": []}, "POST")["value"]

        for _ in range(200):
            ready = js("return [...document.getElementById('structure').options].some(x=>x.value==='screen_si_control')")
            if ready:
                break
            time.sleep(.1)
        else:
            raise AssertionError("Silicon option did not load in browser")
        checks = js("""return {thin:[...document.getElementById('structure').options].some(x=>x.value==='screen_si_thin_control'),
                       method:!!document.querySelector('a[href="/silicon-niel-method"]')};""")
        if not checks["thin"] or not checks["method"]:
            raise AssertionError(f"Silicon thin target or source link missing: {checks}")
        js("""let e=id=>document.getElementById(id);
          e('structure').value='screen_si_control'; e('structure').dispatchEvent(new Event('change'));
          e('particle').value='proton'; e('particle').dispatchEvent(new Event('change'));
          e('energy').value='10'; e('cover').value='0'; e('fluence').value='1000000000000';
          e('threads').value='2'; e('step').value='100'; e('silicon-niel-mode').value='si_proton_hybrid_v1';
          e('form').requestSubmit(); return true;""")
        print("Browser submitted a 100000-proton Si calculation", flush=True)
        for _ in range(1800):
            state = js("return {status:document.getElementById('status').textContent,result:document.getElementById('result').textContent}")
            if "ошибка" in state["status"].lower():
                raise RuntimeError(state["status"])
            if "Контроль Si: отдельная оценка NIEL" in state["result"]:
                break
            time.sleep(.5)
        else:
            raise RuntimeError("Browser did not display completed silicon result")
        for text in ("Адронная модель SR-NIEL", "Кулоновский вклад", "покрытие энергии полное",
                     "ноль в старых колонках не означает нулевое повреждение"):
            if text not in state["result"]:
                raise AssertionError(f"Result missing {text}")
        js("[...document.querySelectorAll('h2')].find(x=>x.textContent.includes('Контроль Si: отдельная оценка NIEL')).scrollIntoView();return true;")
        screenshot = call(prefix + "/screenshot")["value"]
        (sandbox / "browser_result.png").write_bytes(base64.b64decode(screenshot))
        output = {"status": state["status"], "result_text": state["result"],
                  "url_tested": base, "browser": "headless Firefox via W3C WebDriver"}
        (sandbox / "browser_validation.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
        print("Browser rendered Si result successfully", flush=True)
    finally:
        if session:
            try:
                call(endpoint + "/session/" + session, method="DELETE")
            except Exception:
                pass
        driver.terminate()
        try:
            driver.wait(timeout=10)
        except subprocess.TimeoutExpired:
            driver.kill()
        log.close()


if __name__ == "__main__":
    main()
