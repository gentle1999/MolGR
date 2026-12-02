"""Machine and software metadata for comparing benchmark runs."""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from contextlib import suppress
from importlib import metadata
from pathlib import Path


THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


def worker_cpus(workers):
    """Use one allowed logical CPU per physical core before using its siblings."""
    affinity = sorted(os.sched_getaffinity(0))
    cores = {}
    for cpu in affinity:
        siblings = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
        core = siblings.read_text().strip() if siblings.is_file() else str(cpu)
        cores.setdefault(core, cpu)
    first = list(cores.values())
    remaining = sorted(set(affinity) - set(first))
    return (first + remaining)[:workers]


def runtime_environment():
    try:
        raw = subprocess.check_output(
            ["lscpu", "--json"],
            env={**os.environ, "LC_ALL": "C"},
            text=True,
            stderr=subprocess.DEVNULL,
        )
        # Instantaneous clocks vary while a run is in progress or resumed.
        cpu = {
            row["field"].rstrip(":"): row["data"]
            for row in json.loads(raw)["lscpu"]
            if row["field"].rstrip(":") not in {"CPU MHz", "CPU(s) scaling MHz"}
        }
    except (OSError, subprocess.CalledProcessError):
        cpu = {"model": platform.processor(), "logical_cpus": os.cpu_count()}
    memory = Path("/proc/meminfo")
    total_ram = None
    if memory.is_file():
        for line in memory.read_text().splitlines():
            if line.startswith("MemTotal:"):
                total_ram = int(line.split()[1]) * 1024
                break
    os_release = Path("/etc/os-release")
    limits = {}
    for name in ("cpu.max", "memory.max", "cpuset.cpus.effective"):
        path = Path("/sys/fs/cgroup") / name
        if path.is_file():
            limits[name] = path.read_text().strip()
    if not limits:
        for name in (
            "cpu/cpu.cfs_quota_us",
            "cpu/cpu.cfs_period_us",
            "memory/memory.limit_in_bytes",
            "cpuset/cpuset.cpus",
        ):
            path = Path("/sys/fs/cgroup") / name
            if path.is_file():
                limits[name] = path.read_text().strip()
    packages = {}
    for dist in metadata.distributions():
        name = dist.metadata["Name"]
        if name:
            packages.setdefault(name, dist.version)
    root = Path(__file__).resolve().parents[1]
    commit = os.environ.get("MOLGR_BENCHMARK_COMMIT")
    if (root / ".git").exists():
        with suppress(OSError, subprocess.CalledProcessError):
            commit = subprocess.check_output(
                ["git", "-C", str(root), "rev-parse", "HEAD"], text=True
            ).strip()
    return {
        "source_commit": commit,
        "native_build": os.environ.get("MOLGR_BENCHMARK_NATIVE_BUILD"),
        "xyz2mol_tm_revision": os.environ.get("MOLGR_BENCHMARK_XYZ2MOL_REVISION"),
        "hostname": platform.node(),
        "platform": platform.platform(),
        "os_release": os_release.read_text().splitlines() if os_release.is_file() else None,
        "libc": list(platform.libc_ver()),
        "cpu": cpu,
        "affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "memory_bytes": total_ram,
        "cgroup_limits": limits,
        "python": sys.version,
        "python_executable": sys.executable,
        "packages": packages,
        "thread_environment": {key: os.environ.get(key) for key in THREAD_VARIABLES},
        "container_image": os.environ.get("MOLGR_BENCHMARK_IMAGE_ID"),
    }
