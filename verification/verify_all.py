#!/usr/bin/env python3
"""Serial local replay. Run with Python 3.10+, a C++17 compiler and cached Tectonic."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
MARKED = BASE / "marked"
LIMIT = 400_000_000
EPOCH = "1796601600"
DIAG = re.compile(
    r"^\s*(?:warnings?:|(?:LaTeX(?: Font)?|Package \S+|Class \S+) Warning\b)|(?:Over|Under)full \\[hv]box|undefined references|multiply defined|Missing character:",
    re.I | re.M,
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def child_peak():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return usage if sys.platform == "darwin" else 1024 * usage


def source_check():
    s = (ROOT / "paper/main.tex").read_text("ascii")
    require(s.count(r"\date{7 December 2026}") == 1, "version")
    byline = s.split(r"\author{", 1)[1].split(r"\date{", 1)[0]
    require(byline.index("Qian Peng") < byline.index("Peiwei Wu"), "byline")
    for word in [
        "Corresponding author.",
        "qianpeng@student.unimelb.edu.au",
        "0009-0009-2486-2485",
        "0009-0008-3096-1669",
    ]:
        require(word in byline, "author metadata")
    require(
        not re.search(r"(?i)\\affil|university|independent researcher", byline),
        "empty affiliations",
    )
    disclosure = (
        s.split(r"\section*{Author contributions and use of AI}")[1]
        .split(r"\begin{thebibliography}")[0]
        .strip()
    )
    require(
        " ".join(disclosure.split())
        == "Qian Peng and Peiwei Wu conceived the research program, posed the single-defect repair and three-row-type Rota basis array problems, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.",
        "disclosure",
    )
    require(
        not re.search(
            r"(?i)\bround\s*\d+\b|(?<![\w\d])\.\d|/home/|"
            + re.escape("/" + "Users" + "/"),
            s,
        ),
        "source style",
    )
    labels = re.findall(r"\\label\{([^}]+)\}", s)
    require(
        len(set(labels)) == len(labels)
        and set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", s)) <= set(labels),
        "references",
    )
    keys = set(re.findall(r"\\bibitem\{([^}]+)\}", s))
    refs = {
        k
        for row in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", s)
        for k in row.split(",")
    }
    require(keys == refs, "references to literature")
    proof = json.loads((MARKED / "prefix.json").read_text())
    block = s.split(r"\label{tab:marked}", 1)[1].split(r"\bottomrule", 1)[0]
    words = []
    for match in re.finditer(r"^([\d& ]+)\\\\", block, re.M):
        nums = [int(x.strip()) for x in match[1].split("&")]
        require(len(nums) == 14, "printed word")
        words.extend([nums[:7], nums[7:]])
    require(sorted(words) == sorted(proof["targets"]), "printed orbit representatives")
    return dict(
        labels=len(labels),
        bibliographic_entries=len(keys),
        ascii=True,
        disclosure_sentences=2,
    )


def main():
    if sys.version_info < (3, 10):
        for cmd in ("python3.13", "python3.12", "python3.11", "python3.10"):
            other = shutil.which(cmd)
            if other:
                os.execv(other, [other, "-B", __file__, *sys.argv[1:]])
        raise SystemExit("Python 3.10 or later is required")
    require(not sys.flags.optimize, "Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--short",
        action="store_true",
        help="check the main certificates and tables; omit expensive repeat enumerations",
    )
    ap.add_argument("--full", action="store_true", help="replay every suite (default)")
    ap.add_argument("--record", type=Path)
    args = ap.parse_args()
    require(not (args.short and args.full), "Choose one replay mode")
    py = [sys.executable, "-B"]
    cc = [os.environ.get("CXX", "c++"), "-std=c++17", "-O3"]
    start = time.monotonic()
    stages = []
    with tempfile.TemporaryDirectory(prefix="rota-replay-") as d:
        work = Path(d)
        env = dict(
            os.environ,
            TMPDIR=d,
            TEMP=d,
            TMP=d,
            PYTHONDONTWRITEBYTECODE="1",
            PYTHONHASHSEED="0",
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            RAYON_NUM_THREADS="1",
            MAKEFLAGS="-j1",
            SOURCE_DATE_EPOCH=EPOCH,
            FORCE_SOURCE_DATE="1",
        )
        env.pop("PYTHONOPTIMIZE", None)

        def execute(name, cmd, inp=None, parse=False, cwd=None):
            output = work / "stdout.txt"
            t0 = time.monotonic()
            peak = 0
            with (
                output.open("wb") as out,
                (inp or Path(os.devnull)).open("rb") as source,
            ):
                with subprocess.Popen(
                    cmd,
                    stdout=out,
                    stderr=subprocess.STDOUT,
                    stdin=source,
                    cwd=cwd or work,
                    env=env,
                    start_new_session=True,
                ) as job:
                    while job.poll() is None:
                        rows = subprocess.check_output(
                            ["ps", "-axo", "pid=,ppid=,rss="], text=True
                        )
                        children = {}
                        resident = {}
                        for line in rows.splitlines():
                            pid, parent, kib = map(int, line.split())
                            children.setdefault(parent, []).append(pid)
                            resident[pid] = kib * 1024
                        # Include this driver, all descendants and nested replays.
                        tree = [os.getpid()]
                        for pid in tree:
                            tree.extend(children.get(pid, ()))
                        peak = max(peak, sum(resident.get(pid, 0) for pid in tree))
                        if peak >= LIMIT:
                            for pid in reversed(tree):
                                if pid == os.getpid():
                                    continue
                                try:
                                    os.kill(pid, signal.SIGKILL)
                                except ProcessLookupError:
                                    pass
                            raise RuntimeError(name + " approached the RSS cap")
                        time.sleep(0.12)
                    require(
                        job.returncode == 0,
                        name + " failed\n" + output.read_text(errors="replace")[-2000:],
                    )
            result = output.read_text()

            def portable(arg):
                if str(arg) == sys.executable:
                    return "python"
                for directory, label in ((ROOT, "."), (work, "$WORK")):
                    if Path(arg).is_relative_to(directory):
                        return label + "/" + str(Path(arg).relative_to(directory))
                return str(arg)

            record = dict(
                stage=name,
                command=[portable(arg) for arg in cmd],
                cwd=portable(cwd) if cwd else "$WORK",
                stdin=portable(inp) if inp else None,
                seconds=round(time.monotonic() - t0, 2),
                sampled_tree_bytes=peak,
            )
            if parse:
                record["result"] = json.loads(result)
            else:
                record["output"] = result.strip()
            if not parse and result.strip():
                print(result.strip(), flush=True)
            stages.append(record)
            print(
                f"PASS {name} ({record['seconds']:.2f} s, {peak:,} bytes)", flush=True
            )
            return result

        def script(folder, file, *arguments):
            execute(
                file.removesuffix(".py")
                + (" " + " ".join(arguments) if arguments else ""),
                py + [str(BASE / folder / file), *arguments],
                cwd=BASE / folder,
            )

        for file in ("rank11_certificate.py", "verify_transfer.py", "probes.py"):
            script("odd", file)
        script("odd", "verify_certificate.py", "5", "--raw")
        script("odd", "rank7_lift.py")
        for file in (
            "singleton_sign.py",
            "sign_pairs.py",
            "grouped_forms.py",
            "distinct.py",
            "replay.py",
            "bounds.py",
            "matroid_bundles.py",
        ):
            script("groups", file)
        script("flows", "verify.py")
        if not args.short:
            script("odd", "pair_reduction.py")
            script("odd", "verify_certificate.py", "7", "--raw")
            script("odd", "rank11_dense.py")
            for file in (
                "weighted.py",
                "even_last.py",
                "extra_checks.py",
                "pair_check.py",
                "field_replay.py",
            ):
                script("groups", file)
            script("groups", "singleton_bits.py", "3", "4", "0", "2")
            script("groups", "singleton_ordinary.py")
            executable = work / "binary_planes"
            execute(
                "compile binary coefficient check",
                cc + [str(BASE / "groups/singleton_dense.cpp"), "-o", str(executable)],
            )
            for q in ("4", "16"):
                execute(
                    "fixed singleton coefficients GF(" + q + ")",
                    [str(executable), q, "0", "3"],
                )
            for stem, title in [
                ("orbit_rank", "compressed exterior image"),
                ("prefix", "labelled image and polynomial transvection"),
                ("higher_prefix", "rank-nine individual examples"),
                ("dilation", "Frobenius block specializations"),
            ]:
                execute(title, py + [str(MARKED / (stem + ".py"))], parse=True)
            execute(
                "integer and extension-field coefficients",
                py + [str(MARKED / "check_coefficients.py")],
                parse=True,
            )
            extra = BASE / "placements"
            execute(
                "signed placement sums in ranks seven and nine",
                py + [str(extra / "alternants.py")],
                parse=True,
            )
            for mode, title in [
                ("matchings", "signed mixed coefficients by perfect matchings"),
                ("minors", "complementary minors and characteristic-two reduction"),
            ]:
                execute(
                    title,
                    py
                    + [
                        str(extra / "check_witnesses.py"),
                        mode,
                        str(ROOT / "paper/main.tex"),
                    ],
                    parse=True,
                )
            execute(
                "rank-five Hall tree and outside elements",
                py + [str(extra / "sparse_paving.py")],
                parse=True,
            )
            execute(
                "dominance, dilation residues and initial rank conductors",
                py
                + [str(extra / "block_ranges.py"), str(MARKED / "coefficients.json")],
                parse=True,
            )
            execute(
                "rank-nine integral permanent and sharper rank conductors",
                py + [str(extra / "further_bounds.py"), str(ROOT / "paper/main.tex")],
                parse=True,
            )
            for src, name in [
                ("matrix_test", "matrix checks"),
                ("band", "coefficient cross-check"),
            ]:
                execute(
                    "compile " + name,
                    cc + [str(MARKED / (src + ".cpp")), "-o", str(work / src)],
                )
            # The preceding symbolic proof does not depend on these point evaluations.
            sys.path.insert(0, str(MARKED))
            from prefix import read_certificate

            xs, ys = read_certificate()
            packet = work / "input.txt"
            with packet.open("w") as f:
                print(len(xs), *min(ys), file=f)
                for x in sorted(xs):
                    print(*x, file=f)
            execute(
                "compound matrices and raw placement sums",
                [str(work / "matrix_test")],
                packet,
                True,
            )
            execute(
                "independent modular coefficient replay",
                py
                + [
                    str(MARKED / "check_coefficients.py"),
                    "--binary",
                    str(work / "band"),
                ],
                parse=True,
            )
            archive = work / "baseline.pyz"
            shutil.copyfile(BASE / "historical.pyz", archive)
            require(
                digest(archive)
                == "4b7b9c7e5abf591e1a5066e9d33c024d725546d838705daffcae1f56b35d6ecb",
                "archived inputs",
            )
            path = work / "baseline.json"
            execute(
                "accepted fast suites",
                py + [str(archive), "--short", "--record", str(path)],
            )
            previous = json.loads(path.read_text())
            require(
                previous["passed"]
                and previous["version"] == "3.0.0"
                and len(previous["stages"]) == 12,
                "accepted suite",
            )
            old = next(
                z for z in previous["stages"] if z["stage"] == "accepted fast suites"
            )["result"]
            require(old["stage_counts"] == [26, 16], "legacy subchecks")
            stages[-1]["result"] = dict(
                stages=12,
                legacy=old["stage_counts"],
                peak_bytes=previous["peak_bytes"],
            )
        manuscript = source_check()
        shutil.copyfile(ROOT / "paper/main.tex", work / "main.tex")
        out = execute(
            "manuscript and reproducible PDF",
            ["tectonic", "-X", "compile", "--only-cached", "--keep-logs", "main.tex"],
        )
        log = (work / "main.log").read_text(errors="replace")
        require(not DIAG.search(out + "\n" + log), "TeX diagnostic")
        require(
            digest(work / "main.pdf") == digest(ROOT / "paper/main.pdf"),
            "PDF reproducibility",
        )
        pages = int(re.search(r"Output written on .+? \((\d+) pages?", log)[1])
        stages[-1]["result"] = dict(
            **manuscript,
            pages=pages,
            warnings=0,
            overfull=0,
            underfull=0,
            source_sha256=digest(work / "main.tex"),
            pdf_sha256=digest(work / "main.pdf"),
        )
    rss = max(
        child_peak(),
        *[s["sampled_tree_bytes"] for s in stages],
        *[s.get("result", {}).get("peak_bytes", 0) for s in stages],
    )
    require(rss < LIMIT, "RSS cap")
    record = dict(
        version="5.0.0",
        passed=True,
        mode="short" if args.short else "full",
        elapsed_seconds=round(time.monotonic() - start, 2),
        peak_bytes=rss,
        limit_bytes=LIMIT,
        stages=stages,
    )
    if args.record:
        path = args.record.resolve()
        path.write_text(json.dumps(record, indent=2) + "\n")
    print(
        f"PASS {len(stages)} stages in {record['elapsed_seconds']:.2f} s; peak {rss:,} bytes"
    )


if __name__ == "__main__":
    main()
