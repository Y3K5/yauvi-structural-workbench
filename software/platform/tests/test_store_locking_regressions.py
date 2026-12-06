"""Regressions for the Sept 2026 review's locking and upload findings (#3 to #6).

#3  a long run held the store lock, so every other case and process waited on it;
#4  preflight wrote PREFLIGHT.json and the case manifest without the lock;
#5  two uploads begun while a single-file role was empty could both fill it;
#6  the store and job manager imported fcntl, which does not exist on Windows.

No scientific engine runs here: `_run_registered` is replaced by a gate the test
opens when it is ready.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

from yauvi_platform.structural_workbench import AnalysisError, StructuralAnalysisStore
from yauvi_platform.structural_workbench import store as store_module

ROOT = Path(__file__).resolve().parents[3]
EXAMPLES = ROOT / "software/structqc/examples"


def qc_case(store: StructuralAnalysisStore, analysis_id: str = "qc") -> None:
    store.create(analysis_id, analysis_type="structure_qc", question="What evidence is available?")
    for role, name in [("structure", "model.pdb"), ("provenance", "provenance.json"),
                       ("validation_report", "validation.json")]:
        store.add_file(analysis_id, role=role, path=EXAMPLES / name)


def start_gated_run(store, monkeypatch, analysis_id="qc"):
    """Start a run in the background that stays inside the engine until released."""
    entered, release, result = threading.Event(), threading.Event(), {}

    def engine(*args, **kwargs):
        entered.set()
        assert release.wait(timeout=10), "test never released the engine"
        return [], 0

    monkeypatch.setattr(store, "_run_registered", engine)
    monkeypatch.setattr(store, "_render_report", lambda *a, **k: None)

    def target():
        try:
            result["record"] = store.run(analysis_id)
        except Exception as exc:  # surfaced by the test, not swallowed
            result["error"] = exc

    worker = threading.Thread(target=target, daemon=True)
    worker.start()
    assert entered.wait(timeout=10), "run never reached the engine"
    return release, worker, result


def run_in_thread(fn, timeout=3.0):
    """Call fn on another thread; fail instead of hanging if it is blocked."""
    box = {}
    thread = threading.Thread(target=lambda: box.update(value=fn()), daemon=True)
    thread.start()
    thread.join(timeout)
    assert not thread.is_alive(), "call was blocked by a run in progress"
    return box.get("value")


def test_long_run_does_not_hold_the_store_lock(tmp_path, monkeypatch):
    """#3: while an engine runs, other cases and other processes can still write."""
    store = StructuralAnalysisStore(tmp_path)
    qc_case(store)
    release, worker, result = start_gated_run(store, monkeypatch)
    try:
        # Same process, another thread (the server's request handlers).
        run_in_thread(lambda: store.create("other", analysis_type="structure_qc", question="Another question"))
        # Another process on the same workspace (a CLI next to the server).
        second = StructuralAnalysisStore(tmp_path)
        run_in_thread(lambda: second.update_parameters("other", {}))
    finally:
        release.set()
        worker.join(10)
    assert "error" not in result, result.get("error")
    manifest = store.load("qc")
    assert manifest["latest_run_id"] == result["record"]["run_id"]
    assert manifest["state"] == "completed"


def test_case_edited_during_a_run_is_not_given_that_run_as_its_result(tmp_path, monkeypatch):
    """#3 follow-on: with the lock released, an edit can land mid-run."""
    store = StructuralAnalysisStore(tmp_path)
    qc_case(store)
    release, worker, result = start_gated_run(store, monkeypatch)
    try:
        run_in_thread(lambda: store.update_parameters("qc", {"chain": "A"}))
    finally:
        release.set()
        worker.join(10)
    run_id = result["record"]["run_id"]
    manifest = store.load("qc")
    assert [r["run_id"] for r in manifest["runs"]] == [run_id]  # history keeps it
    assert manifest["latest_run_id"] is None  # but it is not the edited case's result
    assert manifest["state"] == "draft"


def test_validating_during_a_run_does_not_orphan_the_run(tmp_path, monkeypatch):
    """Preflight only changes the case's state, not what the run measured."""
    store = StructuralAnalysisStore(tmp_path)
    qc_case(store)
    monkeypatch.setattr(store, "_render_report", lambda *a, **k: None)
    release, worker, result = start_gated_run(store, monkeypatch)
    try:
        run_in_thread(lambda: store.preflight("qc"))
    finally:
        release.set()
        worker.join(10)
    assert store.load("qc")["latest_run_id"] == result["record"]["run_id"]


def test_run_refuses_a_case_changed_since_submission(tmp_path):
    store = StructuralAnalysisStore(tmp_path)
    qc_case(store)
    with pytest.raises(AnalysisError, match="changed after submission"):
        store.run("qc", expected_revision_sha256="0" * 64)
    assert not (store.cases_root / "qc" / "runs").exists()


def test_preflight_takes_the_store_lock(tmp_path, monkeypatch):
    """#4: preflight writes the manifest, so it must wait for another writer."""
    store = StructuralAnalysisStore(tmp_path)
    qc_case(store)
    before = store.load("qc")
    monkeypatch.setattr(store_module, "LOCK_WAIT_SECONDS", 0.2)
    other_process = StructuralAnalysisStore(tmp_path)
    holding, done = threading.Event(), threading.Event()

    def hold():
        with other_process._transaction():
            holding.set()
            done.wait(10)

    holder = threading.Thread(target=hold, daemon=True)
    holder.start()
    assert holding.wait(5)
    try:
        with pytest.raises(AnalysisError, match="another process is updating"):
            store.preflight("qc")
    finally:
        done.set()
        holder.join(5)
    assert store.load("qc") == before
    assert not (store.cases_root / "qc" / "PREFLIGHT.json").exists()
    assert store.preflight("qc")["valid"]


def test_single_file_role_cannot_be_filled_by_two_uploads(tmp_path):
    """#5: both uploads begin while the slot is empty; only the first may finish."""
    store = StructuralAnalysisStore(tmp_path)
    store.create("qc", analysis_type="structure_qc", question="What evidence is available?")
    model = (EXAMPLES / "model.pdb").read_bytes()
    variant = model + b"REMARK second upload\n"
    uploads = []
    for name, content in (("model.pdb", model), ("other.pdb", variant)):
        record = store.begin_ingest("qc", role="structure", file_name=name, size=len(content),
                                    expected_sha256=hashlib.sha256(content).hexdigest())
        store.ingest_chunk(record["upload_id"], 0, content)
        uploads.append(record["upload_id"])
    store.finalize_ingest(uploads[0])
    with pytest.raises(AnalysisError, match="accepts only one file: structure"):
        store.finalize_ingest(uploads[1])
    structures = [item for item in store.load("qc")["inputs"] if item["role"] == "structure"]
    assert [item["file_name"] for item in structures] == ["model.pdb"]
    assert not (store.ingests_root / uploads[1]).exists()


WINDOWS_SCRIPT = r"""
import importlib, json, sys, types, tempfile, threading, subprocess, shutil, signal
from pathlib import Path
held, calls = set(), []
def locking(fd, mode, nbytes):
    calls.append(mode)
    key = Path(f"/proc/self/fd/{fd}").resolve()
    if mode == msvcrt.LK_NBLCK:
        if key in held: raise OSError("locked")
        held.add(key)
    elif mode == msvcrt.LK_UNLCK:
        held.discard(key)
msvcrt = types.ModuleType("msvcrt"); msvcrt.LK_NBLCK, msvcrt.LK_UNLCK = 2, 0; msvcrt.locking = locking
sys.modules["msvcrt"] = msvcrt
sys.modules["fcntl"] = None  # `import fcntl` now raises ImportError, as on Windows
from yauvi_platform.structural_workbench import store as store_module, AnalysisError
from yauvi_structural_workbench.jobs import JobManager
assert store_module.fcntl is None
workspace = Path(sys.argv[1])
store = store_module.StructuralAnalysisStore(workspace)
store.create("qc", analysis_type="structure_qc", question="A research question")
jobs = JobManager(store)
try:
    JobManager(store)
    second = "started"
except AnalysisError as exc:
    second = str(exc)
jobs.close()
print(json.dumps({"second": second, "calls": calls}))
"""


def test_store_and_job_manager_work_without_fcntl(tmp_path):
    """#6: Windows has no fcntl; locking falls back to msvcrt and still excludes."""
    if not Path("/proc/self/fd").exists():
        pytest.skip("the msvcrt stand-in identifies files through /proc")
    completed = subprocess.run([sys.executable, "-c", WINDOWS_SCRIPT, str(tmp_path)],
                               capture_output=True, text=True, timeout=60)
    assert completed.returncode == 0, completed.stderr
    result = json.loads(completed.stdout.strip().splitlines()[-1])
    assert "already owns this workspace" in result["second"]
    assert 2 in result["calls"] and 0 in result["calls"]


def test_cancellation_stops_the_engine_tree_without_process_groups(monkeypatch):
    """#6 follow-on: os.killpg does not exist on Windows either."""
    monkeypatch.delattr(store_module.os, "killpg", raising=False)
    commands = []
    monkeypatch.setattr(store_module.subprocess, "run", lambda command, **kw: commands.append(command))
    killed = []
    process = SimpleNamespace(pid=4321, poll=lambda: None, kill=lambda: killed.append(True))
    store_module._stop_process_tree(process, force=False)
    assert commands == [["taskkill", "/T", "/F", "/PID", "4321"]]
    assert killed == [True]
