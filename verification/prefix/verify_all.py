"""Rebuild and replay the prefix and exchange certificates locally, without network access or Python packages.

Run with Python 3.10+ and a C++17 compiler:
    python3 -B verification/prefix/verify_all.py
All stages run serially. Temporary executables are removed on exit.
"""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import resource
import shlex
import signal
import shutil
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parent
LIMIT = 1_500_000_000


def cap():
    name = resource.RLIMIT_AS
    soft, hard = resource.getrlimit(name)
    requested = 1_250_000_000
    if soft != resource.RLIM_INFINITY:
        requested = min(requested, soft)
    if hard != resource.RLIM_INFINITY:
        requested = min(requested, hard)
    resource.setrlimit(name, (requested, hard))


def measured(command, work, name, *, expected=None):
    output = work/(name+".stdout")
    errors = work/(name+".stderr")
    start = time.monotonic()
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONOPTIMIZE", None)
    with output.open("wb") as out, errors.open("wb") as err:
        child = subprocess.Popen(command, cwd=ROOT, env=env, stdout=out, stderr=err,
                                 start_new_session=True,
                                 preexec_fn=cap if sys.platform.startswith("linux") else None)
        if sys.platform == "darwin":
            # macOS does not enforce an address-space limit in the same way as Linux.
            # PROC_PIDTASKINFO returns the virtual size followed by resident bytes.
            proc_info = ctypes.CDLL("/usr/lib/libproc.dylib").proc_pidinfo
            buf = ctypes.create_string_buffer(96)
            while True:
                finished, status, usage = os.wait4(child.pid, os.WNOHANG)
                if finished:
                    break
                if proc_info(child.pid, 4, 0, buf, len(buf)) >= 16:
                    resident = int.from_bytes(buf.raw[8:16], sys.byteorder)
                    if resident >= 1_250_000_000:
                        os.killpg(child.pid, signal.SIGKILL)
                time.sleep(0.25)
        else:
            _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.monotonic()-start
    rss = usage.ru_maxrss if sys.platform == "darwin" else usage.ru_maxrss*1024
    if child.returncode or rss >= LIMIT:
        raise RuntimeError(f"{name} exited {child.returncode}, RSS {rss}\n{errors.read_text()}")
    raw = output.read_bytes()
    if expected is not None:
        known = expected.read_bytes()
        if expected.suffix == ".json":
            valid = json.loads(raw) == json.loads(known)
        else:
            valid = raw == known
        if not valid:
            raise RuntimeError(f"computed result differs from {expected.name}\n{raw[:2000]!r}")
    print(f"PASS {name:22} peak RSS {rss/1_000_000:7.2f} MB", flush=True)
    return dict(stage=name, elapsed_seconds=round(elapsed, 3), peak_rss_bytes=rss,
                stdout_sha256=hashlib.sha256(raw).hexdigest())


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, help="write the machine-readable resource measurements")
    parser.add_argument("--short", action="store_true", help="omit only the GF(5) rank-five census")
    args = parser.parse_args()
    if sys.version_info < (3, 10) or sys.flags.optimize:
        raise SystemExit("Use Python 3.10 or newer with assertions enabled.")
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    if not shutil.which(cxx[0]):
        raise SystemExit("A C++17 compiler is required.")
    steps = []
    with tempfile.TemporaryDirectory(prefix=".check-", dir=ROOT) as tmp:
        work = Path(tmp)
        for stage in ("burnside", "algebra", "field_checks", "matroid_prefix", "switches", "distance", "opening4", "saturation"):
            steps.append(measured([sys.executable, "-B", str(ROOT/(stage+".py"))],
                                  work, stage, expected=ROOT/(stage+".json")))
        for n, q, name in ((7, 0, "graphic7"), (5, 3, "ternary5"), (5, 4, "quaternary5"),
                           (7, 2, "binary7"), (5, 5, "prime5")):
            if args.short and q == 5:
                continue
            src = ROOT/("projective.cpp" if q else "graphic7.cpp")
            options = [f"-DN={n}", f"-DQ={q}"] if q else []
            target = work/name
            steps.append(measured(cxx+["-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic"]
                                  + options+[str(src), "-o", str(target)], work, "build_"+name))
            steps.append(measured([str(target)], work, name, expected=ROOT/(name+".log")))
    summary = dict(all_passed=True, full=not args.short, limit_bytes=LIMIT,
                   stages=steps, maximum_rss_bytes=max(v["peak_rss_bytes"] for v in steps))
    if args.record:
        args.record.write_text(json.dumps(summary, indent=2)+"\n")
    print(f"{len(steps)} stages passed; largest observed RSS {summary['maximum_rss_bytes']:,} bytes.")


if __name__ == "__main__":
    run()
