# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""
HTTP wrapper around the PeriLab binary baked into this image.

Replaces workflows like:
    docker exec <container> PeriLab /app/simulations/model.yaml -v

with:
    POST /jobs                       (upload model.yaml + mesh files)
    GET  /jobs/{id}                  (poll status)
    GET  /jobs/{id}/log?tail=200     (see output)
    GET  /jobs/{id}/files            (list results)
    GET  /jobs/{id}/files/{path}     (download a result file)
    GET  /schema                   (JSON Schema of the input deck)
    POST /validate                 (dry run: validate a deck without running it)
    POST /inspect                  (facts about a toolpath program: layers, print time, paths)

Shared memory: MPI ranks on one host communicate through /dev/shm. Docker's default of
64 MB is exhausted by a few parallel 16-rank jobs (the ranks die with SIGBUS), so start the
container with e.g. ``docker run --shm-size=8g ...`` (docker-compose: ``shm_size: 8gb``).
/health reports the size.
"""

from __future__ import annotations

import asyncio
import json
import os
import secrets
import shutil
import subprocess
import tempfile
import threading
import time
import uuid
from functools import lru_cache
from pathlib import Path
from typing import List, Optional

from fastapi import Depends, FastAPI, File, Form, Header, HTTPException, UploadFile
from fastapi.responses import FileResponse, PlainTextResponse, StreamingResponse

from .jobs import Job, JobManager, JobStatus, _safe_relative_path, parse_summary

# --------------------------------------------------------------------------- #
# Configuration (override via environment variables / docker-compose)
# --------------------------------------------------------------------------- #
PERILAB_BIN = os.environ.get("PERILAB_BIN", "/app/PeriLab/bin/PeriLab")
PERILAB_VERSION_FILE = os.environ.get("PERILAB_VERSION_FILE", "/app/Project.toml")
JOBS_DIR = Path(os.environ.get("PERILAB_JOBS_DIR", "/app/simulations"))
MAX_CONCURRENT_JOBS = int(os.environ.get("MAX_CONCURRENT_JOBS", "10"))
# Days to keep finished jobs; unset = keep forever
RETENTION_DAYS = float(os.environ.get("PERILAB_JOB_RETENTION_DAYS", "inf"))
# The image provides mpiexec (bundled MPICH); override to use another launcher.
MPI_LAUNCHER = os.environ.get("PERILAB_MPI_LAUNCHER") or (
    shutil.which("mpiexecjl") or shutil.which("mpiexec")
)

# Decks can contain Julia code, so whoever reaches this API can run code. Set this when others can
# reach the port - any website open in a browser on the same machine can, even at 127.0.0.1.
API_TOKEN = os.environ.get("PERILAB_API_TOKEN", "")

manager = JobManager(
    JOBS_DIR, PERILAB_BIN, MAX_CONCURRENT_JOBS, MPI_LAUNCHER, RETENTION_DAYS
)



def _require_token(x_perilab_token: str = Header(default="", include_in_schema=False)) -> None:
    """401 without the PERILAB_API_TOKEN in X-PeriLab-Token; open if none is configured."""
    if API_TOKEN and not secrets.compare_digest(x_perilab_token.encode(), API_TOKEN.encode()):
        raise HTTPException(status_code=401, detail="missing or wrong X-PeriLab-Token")


def _license_env(x_license_key: str = Header(default="", include_in_schema=False),
                 x_content_signing_secret: str = Header(default="", include_in_schema=False)) -> dict:
    """Environment for PeriLab processes of this request: the license in its headers (PeriHub sends the one an admin
    entered there), else empty, i.e. LICENSE_KEY and CONTENT_SIGNING_SECRET of this server apply."""
    if not x_license_key and not x_content_signing_secret:
        return {}
    if not x_license_key or not x_content_signing_secret:
        raise HTTPException(status_code=400,
                            detail="X-License-Key and X-Content-Signing-Secret are only valid together")
    return {"LICENSE_KEY": x_license_key, "CONTENT_SIGNING_SECRET": x_content_signing_secret}


app = FastAPI(
    title="PeriLab Simulation API",
    description="HTTP wrapper for running PeriLab peridynamic simulations.",
    version="1.0.0",
    dependencies=[Depends(_require_token)],
)


@app.on_event("startup")
def _startup() -> None:
    manager.load_existing()


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def _get_or_404(job_id: str) -> Job:
    job = manager.jobs.get(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="job not found")
    return job


def _parse_perilab_version() -> Optional[str]:
    """Read the PeriLab version from its Project.toml."""
    try:
        for line in Path(PERILAB_VERSION_FILE).read_text().splitlines():
            line = line.strip()
            if line.startswith("version") and "=" in line:
                return line.split("=", 1)[1].strip().strip('"')
    except OSError:
        pass
    return None


def _resolve_within_job(job: Job, rel_path: str) -> Path:
    base = job.dir.resolve()
    target = (job.dir / rel_path).resolve()
    if base != target and base not in target.parents:
        raise HTTPException(status_code=400, detail="invalid path")
    return target

# --------------------------------------------------------------------------- #
# Health
# --------------------------------------------------------------------------- #
LICENSE_PROBE_TIMEOUT = 30  # s, PeriLab startup + license check
LICENSE_RETRY_S = 60  # a failed license check is retried at most this often
_LICENSE_PENDING = {"modules": [], "error": "license check pending", "checked": float("-inf")}
_licenses: dict[tuple, dict] = {}  # last check per license; () is this server's own
_license_probe = threading.Lock()  # held while the single probe runs


def _probe_license(env: dict) -> None:
    """``PeriLab --version`` for the licensed modules; stores the result in ``_licenses``."""
    modules, error = [], None
    try:
        r = subprocess.run([PERILAB_BIN, "--version"], capture_output=True, text=True,
                           timeout=LICENSE_PROBE_TIMEOUT, env={**os.environ, **env})
        for item in (r.stdout.strip().splitlines() or [""])[-1].split():
            if item.startswith("licensed_modules="):
                modules = [m for m in item.partition("=")[2].split(",") if m]
        if r.returncode != 0:
            error = next((l.partition(":")[2].strip() for l in reversed(r.stderr.splitlines())
                          if l.startswith("license_error:")),
                         r.stderr.strip()[-500:] or f"PeriLab --version exited {r.returncode}")
    except subprocess.TimeoutExpired:
        error = f"PeriLab --version timed out ({LICENSE_PROBE_TIMEOUT} s)"
    except OSError as e:
        error = str(e)
    finally:
        for old in [k for k in _licenses if k and k != tuple(env.values())]:
            del _licenses[old]  # a replaced license
        _licenses[tuple(env.values())] = {"modules": modules, "error": error, "checked": time.monotonic()}
        _license_probe.release()


def _license_state(env: dict) -> dict:
    """Last license check; never blocks. Starts one background probe if none succeeded and
    the last failure is older than LICENSE_RETRY_S (a success holds for the container)."""
    state = _licenses.get(tuple(env.values()), _LICENSE_PENDING)
    if (state["error"] is not None and time.monotonic() - state["checked"] > LICENSE_RETRY_S
            and _license_probe.acquire(blocking=False)):
        threading.Thread(target=_probe_license, args=(env,), daemon=True).start()
    return state


def _shm() -> dict:
    """Size of /dev/shm, which limits the MPI ranks that can run at the same time."""
    try:
        st = os.statvfs("/dev/shm")
        return {"shm_bytes": st.f_blocks * st.f_frsize, "shm_free_bytes": st.f_bavail * st.f_frsize}
    except (OSError, AttributeError):  # no os.statvfs on Windows
        return {"shm_bytes": None, "shm_free_bytes": None}


@app.get("/health", operation_id="health")
def health(license_env: dict = Depends(_license_env)):
    """Report service health, the PeriLab commit and the shared memory for MPI."""
    binary_found = Path(PERILAB_BIN).exists()
    license = _license_state(license_env) if binary_found else {"modules": [], "error": "binary not found"}
    shm = _shm()
    # Docker's default 64 MB /dev/shm is too small for parallel MPI jobs (SIGBUS)
    # (Windows has no /dev/shm, MPI uses other shared memory there)
    shm_ok = os.name == "nt" or (shm["shm_bytes"] is not None and shm["shm_bytes"] >= 1 << 30)
    return {
        "status": "ok" if binary_found and shm_ok else "degraded",
        "perilab_binary": PERILAB_BIN,
        "binary_found": binary_found,
        "perilab_version": _parse_perilab_version(),
        "perilab_commit": os.environ.get("PERILAB_COMMIT"),
        "licensed_modules": license["modules"],
        "license_error": license["error"],
        "max_concurrent_jobs": MAX_CONCURRENT_JOBS,
        "mpi_launcher": MPI_LAUNCHER,
        "max_ranks_per_job": os.cpu_count(),
        **shm,
        "shm_ok": shm_ok,
        "active_jobs": sum(1 for j in manager.jobs.values() if j.status == JobStatus.RUNNING),
        "active_ranks": sum(_num_procs(j) for j in manager.jobs.values()
                            if j.status == JobStatus.RUNNING),
    }


def _num_procs(job: Job) -> int:
    """MPI ranks of a job: [launcher, "-n", N, ...] or 1."""
    cmd = job.command
    return int(cmd[2]) if len(cmd) > 2 and cmd[1] == "-n" else 1


@app.get("/version", operation_id="version")
def version():
    """Return the periLab runtime version this API serves."""
    return {"perilab_version": _parse_perilab_version()}


@lru_cache(maxsize=1)
def _schema() -> dict:
    """The binary is fixed per container, so its schema is computed once (failures are not cached)."""
    result = subprocess.run(
        [PERILAB_BIN, "--json_schema"], capture_output=True, text=True, check=True, timeout=600
    )
    return json.loads(result.stdout)


@app.get("/schema", operation_id="schema")
def schema():
    """JSON Schema of the input deck accepted by the PeriLab binary this API serves."""
    try:
        return _schema()
    except (OSError, subprocess.SubprocessError, json.JSONDecodeError) as error:
        detail = getattr(error, "stderr", None) or str(error)
        raise HTTPException(status_code=503, detail=f"PeriLab could not produce its schema: {detail}")


# --------------------------------------------------------------------------- #
# Job submission
# --------------------------------------------------------------------------- #
@app.post("/jobs", operation_id="submit_job", summary="Submit a job")
async def submit_job(
    input_file: UploadFile = File(..., description="Main YAML input deck for PeriLab"),
    extra_files: List[UploadFile] = File(
        default=[], description="Any mesh / auxiliary files referenced by the YAML deck"
    ),
    args: Optional[str] = Form(
        default="", description="Extra CLI flags for PeriLab, e.g. '-v --dryrun'"
    ),
    num_procs: int = Form(default=1, description="MPI ranks, at most the number of CPUs of the container"),
    num_threads: int = Form(
        default=1, description="Julia threads per process (JULIA_NUM_THREADS), at most the number of CPUs"
    ),
    user_id: Optional[str] = Form(
        default=None, description="Owner id; jobs are tagged with it for filtering"
    ),
    license_env: dict = Depends(_license_env),
):
    """Submit a new PeriLab simulation job with upload files and CLI args."""
    if not input_file.filename:
        raise HTTPException(status_code=400, detail="input_file must have a filename")

    files = {input_file.filename: await input_file.read()}
    for f in extra_files:
        if f.filename:
            files[f.filename] = await f.read()

    extra_args = args.split() if args else []

    try:
        job = manager.create_job(input_file.filename, files, extra_args, num_procs, user_id,
                                 num_threads, license_env)
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e)) from e
    except RuntimeError as e:
        raise HTTPException(status_code=400, detail=str(e)) from e

    return job.to_dict()


# --------------------------------------------------------------------------- #
# Job status / listing
# --------------------------------------------------------------------------- #
@app.get("/jobs", operation_id="list_jobs")
def list_jobs(user_id: Optional[str] = None):
    """List all jobs, optionally filtered by `user_id`."""
    jobs = sorted(manager.jobs.values(), key=lambda j: j.created_at, reverse=True)
    if user_id:
        jobs = [j for j in jobs if j.user_id == user_id]
    return [j.to_dict() for j in jobs]


@app.get("/jobs/{job_id}", operation_id="get_job")
def get_job(job_id: str):
    """Return a single job by id (with PeriLab's run summary once it finished), or 404."""
    job = _get_or_404(job_id)
    d = job.to_dict()
    if job.status not in (JobStatus.QUEUED, JobStatus.RUNNING):
        d["summary"] = parse_summary(manager.log_path(job))
    return d


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #
@app.post("/validate", operation_id="validate", summary="Validate a deck (dry run)")
async def validate(
    input_file: UploadFile = File(..., description="Main YAML input deck for PeriLab"),
    extra_files: List[UploadFile] = File(
        default=[], description="Any mesh / auxiliary files referenced by the YAML deck"
    ),
    timeout: int = Form(default=600, description="Seconds before the dry run is stopped"),
    license_env: dict = Depends(_license_env),
):
    """Runs ``PeriLab --dry_run`` on the deck (strict validation, model initialization and a
    few steps, runtime and file size estimate) in a scratch folder and returns whether it
    passed, the errors and the run summary. Nothing is kept."""
    if not input_file.filename:
        raise HTTPException(status_code=400, detail="input_file must have a filename")
    work = Path(tempfile.mkdtemp(prefix="validate_", dir=JOBS_DIR))
    try:
        try:
            for f in [input_file, *extra_files]:
                if f.filename:
                    dest = work / _safe_relative_path(f.filename)
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(await f.read())
        except ValueError as e:
            raise HTTPException(status_code=400, detail=str(e)) from e
        deck = _safe_relative_path(input_file.filename)
        try:
            result = await asyncio.to_thread(
                subprocess.run, [PERILAB_BIN, str(deck), "--dry_run", "-s"],
                cwd=work, capture_output=True, text=True, timeout=timeout,
                env={**os.environ, **license_env})
            exit_code = result.returncode
        except subprocess.TimeoutExpired:
            exit_code = None
        logs = sorted(work.rglob(f"{deck.stem}_*.log"), key=lambda p: p.name)
        log = logs[-1].read_text(errors="replace") if logs else ""
        errors = [line[len("[Error] "):] for line in log.splitlines() if line.startswith("[Error] ")]
        estimates = [line[len("[Info] "):] for line in log.splitlines()
                     if line.startswith("[Info] Estimated")]
        return {
            "valid": exit_code == 0,
            "exit_code": exit_code,
            "timed_out": exit_code is None,
            "errors": errors,
            "warnings": [line[len("[Warn] "):] for line in log.splitlines()
                         if line.startswith("[Warn] ")],
            "estimates": estimates,
            "summary": parse_summary(logs[-1]) if logs else None,
        }
    finally:
        shutil.rmtree(work, ignore_errors=True)


INSPECT_TYPES = {"Gcode", "Kuka", "Sinumerik"}
INSPECT_TIMEOUT = 120  # s


@app.post("/inspect", operation_id="inspect", summary="Inspect a toolpath program")
async def inspect(
    program: UploadFile = File(..., description="Toolpath program (G-code or KUKA KRL)"),
    type: str = Form(default="Gcode", description="Toolpath type: Gcode, Kuka or Sinumerik (licensed)"),
    start_command: Optional[str] = Form(default=None, description="Start Command as in the deck"),
    stop_command: Optional[str] = Form(default=None, description="Stop Command as in the deck"),
    end_command: Optional[str] = Form(default=None, description="End Command as in the deck"),
    license_env: dict = Depends(_license_env),
):
    """Runs ``PeriLab --inspect`` on the program in a scratch folder and returns its JSON:
    layer_heights, layer_count, strand_width_hint, path_length, print_time, max_print_speed
    (fastest extruding / laser-on move, length per s; null without timed moves), print_speeds
    ([{speed, path_length}], slowest first), bbox, paths.
    400 with PeriLab's error text if the program can't be read; nothing is kept."""
    if type not in INSPECT_TYPES:
        raise HTTPException(status_code=400,
                            detail=f"type must be one of {sorted(INSPECT_TYPES)}, not {type!r}")
    try:
        name = _safe_relative_path(program.filename or "")
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e)) from e
    work = Path(tempfile.mkdtemp(prefix="inspect_", dir=JOBS_DIR))
    try:
        path = work / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(await program.read())
        # --key=value: a command starting with '-' is not taken for a flag
        cmd = [PERILAB_BIN, f"--inspect={name}", f"--type={type}"]
        for key, value in (("start_command", start_command), ("stop_command", stop_command),
                           ("end_command", end_command)):
            if value:
                cmd.append(f"--{key}={value}")
        try:
            result = await asyncio.to_thread(subprocess.run, cmd, cwd=work, capture_output=True,
                                             text=True, timeout=INSPECT_TIMEOUT,
                                             env={**os.environ, **license_env})
        except subprocess.TimeoutExpired:
            raise HTTPException(status_code=504,
                                detail=f"PeriLab --inspect timed out ({INSPECT_TIMEOUT} s)")
        lines = result.stdout.strip().splitlines()
        if result.returncode != 0 or not lines:
            detail = result.stderr.strip() or result.stdout.strip() or "PeriLab --inspect failed"
            # the license server (licensed importers) failed, not the program
            license_failed = "/api/v1/" in detail or "license check failed" in detail
            raise HTTPException(status_code=502 if license_failed else 400, detail=detail)
        try:
            return json.loads(lines[-1])
        except json.JSONDecodeError as e:
            raise HTTPException(status_code=400, detail=f"unexpected PeriLab output: {e}") from e
    finally:
        shutil.rmtree(work, ignore_errors=True)


@app.post("/jobs/{job_id}/cancel", operation_id="cancel_job")
def cancel_job(job_id: str):
    """Cancel a running job, or 400 if it is not currently running."""
    job = _get_or_404(job_id)
    if not manager.cancel(job_id):
        raise HTTPException(status_code=400, detail="job is not currently running")
    return job.to_dict()


@app.delete("/jobs/{job_id}", operation_id="delete_job")
def delete_job(job_id: str):
    """Delete a job and its working directory."""
    _get_or_404(job_id)
    manager.delete(job_id)
    return {"deleted": job_id}


# --------------------------------------------------------------------------- #
# Logs
# --------------------------------------------------------------------------- #
@app.get("/jobs/{job_id}/log", response_class=PlainTextResponse, operation_id="get_log")
def get_log(job_id: str, tail: Optional[int] = None):
    """Fetch the job's log text, optionally the last `tail` lines."""
    job = _get_or_404(job_id)
    log_path = manager.log_path(job)
    if not log_path:
        return ""
    text = log_path.read_text(errors="replace")
    if tail:
        text = "\n".join(text.splitlines()[-tail:])
    return text


@app.get("/jobs/{job_id}/log/stream", operation_id="stream_log")
async def stream_log(job_id: str):
    """Server-sent, append-only tail of the log until the job finishes."""
    job = _get_or_404(job_id)

    async def generator():
        pos = 0
        log_path = None
        # PeriLab's log appears partway through the run. It's append-only
        # once created, so resolve it until found, then only tail it.
        while True:
            done = job.status not in (JobStatus.QUEUED, JobStatus.RUNNING)
            log_path = log_path or manager.log_path(job)
            if log_path is not None:
                with open(log_path, "r", errors="replace") as f:
                    f.seek(pos)
                    chunk = f.read()
                    pos = f.tell()
                if chunk:
                    yield chunk
            if done:
                break
            await asyncio.sleep(1)

    return StreamingResponse(generator(), media_type="text/plain")


# --------------------------------------------------------------------------- #
# Result files
# --------------------------------------------------------------------------- #
@app.get("/jobs/{job_id}/files", operation_id="list_files")
def list_files(job_id: str):
    job = _get_or_404(job_id)
    return sorted(p.relative_to(job.dir).as_posix() for p in job.dir.rglob("*") if p.is_file())


@app.get("/jobs/{job_id}/files/{file_path:path}", operation_id="download_file")
def download_file(job_id: str, file_path: str):
    job = _get_or_404(job_id)
    target = _resolve_within_job(job, file_path)
    if not target.is_file():
        raise HTTPException(status_code=404, detail="file not found")
    return FileResponse(target, filename=target.name)
