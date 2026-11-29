"""Shared set-up for every Geynius Research Colab notebook.

Usage (first code cell of a notebook, after mounting Drive):

    import sys
    sys.path.insert(0, "/content/drive/MyDrive/geynius-research/code/notebooks/colab")
    import _common
    ctx = _common.setup("01_embed_bulk_fm")          # mounts, installs, logs, status.json
    log = ctx.log
    ...
    ctx.finish(summary={...})                         # status -> finished

What `setup` does
-----------------
* mounts Google Drive (Colab) and sets GEYNIUS_DRIVE=/content/drive/MyDrive;
* creates MyDrive/geynius-research/{code,data,results,logs,inputs,outputs,models,checkpoints};
* `pip install -e MyDrive/geynius-research/code` (the repo mirror written by
  scripts/sync_to_drive.sh; no GitHub credentials needed) and reads its GIT_COMMIT file;
* logs to the cell output AND to MyDrive/geynius-research/logs/<notebook>_<timestamp>.log;
* writes MyDrive/geynius-research/logs/<notebook>_<timestamp>.status.json (and a copy named
  <notebook>.status.json that always holds the latest run): state started / running / finished /
  failed, heartbeat progress, environment (versions, GPU), and on failure the full traceback.
  Uncaught exceptions in any later cell are caught by an IPython hook and recorded as "failed".

Runs locally too (no Colab): set GEYNIUS_DRIVE to any folder; nothing is mounted or installed.
"""
from __future__ import annotations

import datetime as _dt
import json
import logging
import os
import platform
import subprocess
import sys
import traceback
from dataclasses import dataclass, field
from pathlib import Path

SUBDIRS = ["code", "data", "results", "logs", "inputs", "outputs", "models", "checkpoints"]


def in_colab() -> bool:
    return "google.colab" in sys.modules or os.path.exists("/content") and \
        os.environ.get("COLAB_RELEASE_TAG") is not None


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def gpu_info() -> dict:
    info: dict = {}
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version",
                              "--format=csv,noheader"], capture_output=True, text=True, timeout=20)
        if out.returncode == 0 and out.stdout.strip():
            name, mem, drv = [s.strip() for s in out.stdout.strip().splitlines()[0].split(",")]
            info = {"name": name, "memory": mem, "driver": drv}
    except Exception:  # noqa: BLE001
        pass
    try:
        import torch
        info["torch_cuda_available"] = torch.cuda.is_available()
        if torch.cuda.is_available():
            info["torch_device"] = torch.cuda.get_device_name(0)
            info["capability"] = ".".join(map(str, torch.cuda.get_device_capability(0)))
            info["cuda"] = torch.version.cuda
    except Exception:  # noqa: BLE001
        pass
    return info or {"name": "none (CPU runtime)"}


def versions(extra: tuple[str, ...] = ()) -> dict:
    from importlib.metadata import PackageNotFoundError, version
    names = ["geynius-research", "torch", "numpy", "pandas", "pyarrow", "scipy", "scikit-learn",
             "scikit-survival", "lifelines", "cobra", "bulkformer", "decoupler", "gdown",
             "transformers", *extra]
    out = {"python": platform.python_version()}
    for n in names:
        try:
            out[n] = version(n)
        except PackageNotFoundError:
            pass
    return out


def resources() -> dict:
    r = {}
    try:
        import shutil
        du = shutil.disk_usage("/content" if os.path.exists("/content") else "/")
        r["disk_free_gb"] = round(du.free / 1e9, 1)
        with open("/proc/meminfo") as fh:
            mem = {l.split(":")[0]: l.split(":")[1].strip() for l in fh}
        r["ram_total"] = mem.get("MemTotal")
        r["ram_available"] = mem.get("MemAvailable")
    except Exception:  # noqa: BLE001
        pass
    return r


@dataclass
class Context:
    notebook: str
    drive: Path                    # .../MyDrive
    root: Path                     # .../MyDrive/geynius-research
    code: Path
    run_id: str
    log_path: Path
    status_path: Path
    latest_status_path: Path
    git_commit: str
    log: logging.Logger
    env: dict = field(default_factory=dict)
    _status: dict = field(default_factory=dict)

    def path(self, sub: str) -> Path:
        return self.root / sub

    # -- status -------------------------------------------------------------------------
    def _write_status(self) -> None:
        txt = json.dumps(self._status, indent=2, default=str) + "\n"
        for p in (self.status_path, self.latest_status_path):
            tmp = p.with_name(p.name + ".tmp")
            tmp.write_text(txt)
            os.replace(tmp, p)

    def update(self, **progress) -> None:
        """Heartbeat: record progress (e.g. chunks done, ETA) in status.json."""
        self._status.update(state="running", updated=_now())
        self._status.setdefault("progress", {}).update(progress)
        self._write_status()

    def finish(self, summary: dict | None = None) -> None:
        self._status.update(state="finished", finished=_now(), summary=summary or {})
        self._write_status()
        self.log.info("FINISHED. Log: %s", self.log_path)
        _flush_handlers(self.log)

    def fail(self, exc: BaseException) -> None:
        tb = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
        self._status.update(state="failed", failed=_now(), error=repr(exc), traceback=tb)
        self._write_status()
        self.log.error("FAILED: %r\n%s", exc, tb)
        _flush_handlers(self.log)


def _flush_handlers(logger: logging.Logger) -> None:
    for h in logging.getLogger().handlers + logger.handlers:
        try:
            h.flush()
        except Exception:  # noqa: BLE001
            pass


def _pip(*args: str) -> None:
    cmd = [sys.executable, "-m", "pip", "install", "-q", *args]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"pip failed: {' '.join(args)}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")


def setup(notebook: str, *, pip: tuple[str, ...] = (), install_code: bool = True,
          mount: bool = True, level: int = logging.INFO) -> Context:
    """Prepare the runtime. `pip` = extra pip requirement strings for this notebook."""
    if in_colab() and mount:
        from google.colab import drive
        if not os.path.ismount("/content/drive"):
            drive.mount("/content/drive")
        os.environ["GEYNIUS_DRIVE"] = "/content/drive/MyDrive"
    drive_dir = Path(os.environ.get("GEYNIUS_DRIVE", "")).expanduser()
    if not str(drive_dir) or not drive_dir.exists():
        raise RuntimeError("Google Drive is not available: set GEYNIUS_DRIVE or run on Colab")
    root = drive_dir / "geynius-research"
    for s in SUBDIRS:
        (root / s).mkdir(parents=True, exist_ok=True)
    code = root / "code"

    run_id = f"{notebook}_{_dt.datetime.now().strftime('%Y%m%d-%H%M%S')}"
    log_path = root / "logs" / f"{run_id}.log"
    status_path = root / "logs" / f"{run_id}.status.json"
    latest = root / "logs" / f"{notebook}.status.json"

    fmt = logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s", "%H:%M:%S")
    rootlog = logging.getLogger()
    for h in list(rootlog.handlers):  # re-running the cell must not duplicate output
        if getattr(h, "_geynius", False):
            rootlog.removeHandler(h)
    fh = logging.FileHandler(log_path)
    sh = logging.StreamHandler(sys.stdout)
    for h in (fh, sh):
        h.setFormatter(fmt)
        h._geynius = True  # type: ignore[attr-defined]
        rootlog.addHandler(h)
    rootlog.setLevel(level)
    logging.captureWarnings(True)
    log = logging.getLogger(notebook)

    git_commit = (code / "GIT_COMMIT").read_text().strip() if (code / "GIT_COMMIT").exists() \
        else "unknown (GIT_COMMIT file missing: run scripts/sync_to_drive.sh)"
    ctx = Context(notebook, drive_dir, root, code, run_id, log_path, status_path, latest,
                  git_commit, log)
    ctx._status = {"notebook": notebook, "run_id": run_id, "state": "started", "started": _now(),
                   "git_commit": git_commit, "log": str(log_path)}
    ctx._write_status()

    try:
        if in_colab() and install_code:
            if not (code / "pyproject.toml").exists():
                raise FileNotFoundError(
                    f"{code} has no pyproject.toml. On the laptop run: "
                    "GEYNIUS_DRIVE=\"<My Drive path>\" scripts/sync_to_drive.sh")
            log.info("Installing project code from %s (commit %s)", code, git_commit)
            _pip("-e", str(code))
        if pip:
            log.info("Installing: %s", " ".join(pip))
            _pip(*pip)
        if str(code / "src") not in sys.path:  # editable install is not seen until restart
            sys.path.insert(0, str(code / "src"))
        ctx.env = {"versions": versions(), "gpu": gpu_info(), "resources": resources(),
                   "colab": in_colab(), "platform": platform.platform()}
        ctx._status["environment"] = ctx.env
        ctx._write_status()
        log.info("Run %s | commit %s | GPU %s", run_id, git_commit, ctx.env["gpu"].get("name"))
        log.info("Versions: %s", json.dumps(ctx.env["versions"]))
    except BaseException as e:
        ctx.fail(e)
        raise

    try:  # record failures of later cells too
        from IPython import get_ipython
        ip = get_ipython()
        if ip is not None:
            def _handler(shell, etype, evalue, tb, tb_offset=None):
                evalue.__traceback__ = tb
                ctx.fail(evalue)
                shell.showtraceback((etype, evalue, tb), tb_offset=tb_offset)
            ip.set_custom_exc((Exception,), _handler)
    except ImportError:
        pass
    return ctx
