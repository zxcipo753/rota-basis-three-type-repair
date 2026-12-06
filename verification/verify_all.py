#!/usr/bin/env python3
"""Verify the article locally with Python 3.10+, a C++17 compiler and cached Tectonic.

Run python3 verification/verify_all.py for every census. With --short, only the
rank-five GF(5) witness census and its compilation are skipped. Its reference
output and independent Burnside count are still checked. Use --record FILE
to keep the completed verification. All computational stages run serially.
If a different Tectonic build changes the PDF bytes, Poppler can compare
the page text and rendered pages. A matching rebuild needs no PDF utilities.
"""
import argparse
import hashlib
import json
import math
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


ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
PREFIX = ROOT / "verification" / "prefix"
LIMIT = 1_500_000_000
BYLINE = r"""\author{Qian Peng\thanks{Corresponding author. \href{mailto:qianpeng@student.unimelb.edu.au}{qianpeng@student.unimelb.edu.au}.
ORCID \href{https://orcid.org/0009-0009-2486-2485}{0009-0009-2486-2485}}
\qquad Peiwei Wu\thanks{ORCID \href{https://orcid.org/0009-0008-3096-1669}{0009-0008-3096-1669}}}"""
DISCLOSURE = r"""\section*{Author contributions and use of AI}
Qian Peng and Peiwei Wu conceived the research program, posed the
single-defect repair and three-row-type Rota basis array problems,
directed the proof strategy, and take full responsibility for the
mathematical content of the paper. AI assistants (Codex and
Antigravity) contributed substantially to proof exploration,
verification scripting, and manuscript drafting."""
DIAGNOSTICS = re.compile(
    r"^\s*(?:warning(?:s)?:|(?:LaTeX|LaTeX Font|Package \S+|Class \S+) Warning\b)"
    r"|(?:Over|Under)full \\[hv]box|undefined references|multiply defined|Missing character:",
    re.I | re.M,
)


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def rss_tree():
    snapshot = subprocess.check_output(["ps", "-axo", "pid=,ppid=,rss="], text=True)
    children, sizes = {}, {}
    for line in snapshot.splitlines():
        pid, parent, kb = map(int, line.split())
        children.setdefault(parent, []).append(pid)
        sizes[pid] = kb * 1024
    stack, total = [os.getpid()], 0
    while stack:
        pid = stack.pop()
        total += sizes.get(pid, 0)
        stack.extend(children.get(pid, ()))
    return total


def run(command, cwd, env, log):
    peak = 0
    with log.open("wb") as stream:
        with subprocess.Popen(command, cwd=cwd, env=env, stdout=stream,
                              stderr=subprocess.STDOUT, start_new_session=True) as job:
            while job.poll() is None:
                peak = max(peak, rss_tree())
                if peak >= LIMIT - 100_000_000:
                    os.killpg(job.pid, signal.SIGKILL)
                    raise RuntimeError("Process tree approached the RSS limit")
                time.sleep(0.35)
            if job.returncode:
                raise RuntimeError(log.read_text(errors="replace")[-6000:])
    return peak


def census_reference():
    ref = json.loads((PREFIX / "verification.json").read_text())
    name = "prime5"
    saved = next(s for s in ref["stages"] if s["stage"] == name)
    log = PREFIX / (name + ".log")
    require(ref["full"] and ref["all_passed"], "Missing full reference census")
    require(saved["stdout_sha256"] == digest(log), "GF(5) reference log changed")
    for source in ("projective.cpp", "burnside.py"):
        require(digest(PREFIX / source) == ref["source_sha256"][source],
                f"GF(5) reference does not match {source}")
    data = log.read_text().split()
    require(data[:10] == "field 5 rank 5 group 30720 orbits 60315159 mass 1844197265625".split(),
            "Unexpected GF(5) witness coverage")
    return saved["stdout_sha256"]


def table_rows(tex, label):
    table = tex.split(r"\label{" + label + "}", 1)[1]
    body = table.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    rows = []
    for line in body.strip().splitlines():
        row = line.replace("{,}", "").replace(r"\(", "").replace(r"\)", "")
        rows.append(tuple(int(x.strip()) for x in row.removesuffix(r"\\").split("&")))
    return rows


def printed_counts(tex):
    burnside = json.loads((PREFIX / "burnside.json").read_text())
    rows = []
    for name in ("binary7", "ternary5", "quaternary5", "prime5"):
        fields = (PREFIX / (name + ".log")).read_text().split()
        q, n, group, orbits, mass = map(int, fields[1:10:2])
        types = burnside[f"rank{n}_field{q}"]
        require(types["double_cosets"] == orbits and
                types["monomial_order_in_GL"] == group * (q - 1),
                f"Orbit or group order mismatch in {name}")
        expected = math.prod(q**n - q**i for i in range(n)) // ((q-1)**n * math.factorial(n))
        require(mass == expected, f"Projective mass mismatch in {name}")
        rows.append((q, n, group, orbits, mass))
    require(table_rows(tex, "tab:orbits") == rows, "Incorrect projective counts in manuscript")

    opening = json.loads((PREFIX / "opening4.json").read_text())["census"]
    stalls = [(k, opening[f"orbits_F{k}"], opening[f"stalls_F{k}"],
               opening.get(f"failed_openings_F{k}", 0)) for k in (1, 2, 3)]
    require(table_rows(tex, "tab:opening") == stalls, "Incorrect opening counts in manuscript")
    trees = [list(map(int, line.split())) for line in (PREFIX / "graphic7.log").read_text().splitlines()]
    require([row[:2] for row in trees] == [[i, 8**6] for i in range(23)],
            "Incomplete graphic tree census")
    plain = tex.replace("{,}", "").replace(",", "")
    require(str(sum(row[1] for row in trees)) in plain, "Missing graphic census size in manuscript")
    return dict(projective_fields=len(rows), graphic_tree_pairs=sum(row[1] for row in trees),
                strict_opening_rows=len(stalls))


def check_source():
    tex = (PAPER / "main.tex").read_text(encoding="ascii")
    require(tex.count(DISCLOSURE) == 1 and
            re.search(re.escape(DISCLOSURE) + r"\s*\\begin\{thebibliography\}", tex),
            "The required disclosure must immediately precede the bibliography")
    require(tex.count(r"\author{") == 1 and
            re.search(re.escape(BYLINE) + r"\s*\\date\{Version 2\.0\.0\b", tex),
            "Incorrect byline, contact, ORCIDs, or author block")
    require("mailto:qianpeng@student.unimelb.edu.au" in tex and "Version 2.0.0" in tex,
            "Missing version or corresponding email")
    require(not re.search(r"\\affil|Independent researcher|(?<![\w/:])/(?:[\w.~ -]+/){2,}|"
                          r"\bround\s+[1-5]\b|\bv1(?:\.\d+)*\b|verify_all\.py|"
                          r"(?<![\w.])\.\d+", tex, re.I), "Unexpected prose or leading decimal")
    refs = re.findall(r"\\(?:ref|eqref)\{([^}]+)\}", tex)
    labels = re.findall(r"\\label\{([^}]+)\}", tex)
    cites = {c for s in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", tex) for c in s.split(",")}
    bib = re.findall(r"\\bibitem\{([^}]+)\}", tex)
    require(len(labels) == len(set(labels)) and set(refs) <= set(labels), "Cross-reference mismatch")
    require(len(bib) == len(set(bib)) and cites == set(bib), "Citation mismatch")
    return len(labels), len(bib), printed_counts(tex)


def compare_pdf_pages(left, right, work, env):
    peak, fingerprints = 0, []
    require(shutil.which("pdftotext") and shutil.which("pdftoppm"),
            "PDF bytes differ. Install Poppler or use the same Tectonic bundle to check the pages.")
    for name, pdf in (("delivered", left), ("rebuilt", right)):
        dest = work / name
        dest.mkdir()
        commands = (["pdftotext", "-layout", str(pdf), "text.txt"],
                    ["pdftoppm", "-gray", "-r", "144", "-png", str(pdf), "page"])
        for command in commands:
            peak = max(peak, run(command, dest, env, dest / (command[0] + ".log")))
        images = sorted(dest.glob("page-*.png"))
        require(images, "The PDF renderer produced no pages")
        fingerprints.append([digest(dest / "text.txt")] + [digest(page) for page in images])
    require(fingerprints[0] == fingerprints[1], "Typeset text or rendered pages differ")
    return peak


def paper_check(work, env):
    refs, citations, tables = check_source()
    build = work / "article"
    build.mkdir()
    shutil.copyfile(PAPER / "main.tex", build / "main.tex")
    log = work / "tectonic.txt"
    peak = run(["tectonic", "-X", "compile", "--only-cached", "--keep-logs", "main.tex"],
               build, env, log)
    diagnostics = log.read_text() + "\n" + (build / "main.log").read_text(errors="replace")
    match = DIAGNOSTICS.search(diagnostics)
    require(match is None, "TeX diagnostic: " + (match.group() if match else ""))
    pdf = build / "main.pdf"
    with pdf.open("rb") as stream:
        require(stream.read(5) == b"%PDF-", "Tectonic did not produce a PDF")
    shipped = PAPER / "main.pdf"
    rebuilt_hash, shipped_hash = digest(pdf), digest(shipped)
    identical = rebuilt_hash == shipped_hash
    if not identical:
        peak = max(peak, compare_pdf_pages(shipped, pdf, work, env))
    pages = re.search(r"Output written on .+? \((\d+) pages?", diagnostics)
    require(pages is not None, "The page count is absent from the TeX log")
    return dict(source_sha256=digest(PAPER / "main.tex"), pdf_sha256=shipped_hash,
                rebuilt_pdf_sha256=rebuilt_hash, byte_identical=identical,
                equivalent_rendering=True, ascii=True, tex_warnings=0, box_diagnostics=0,
                pages=int(pages[1]), cross_reference_labels=refs, bibliography_entries=citations,
                printed_counts=tables), peak


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--short", action="store_true", help="omit the GF(5) witness enumeration")
    ap.add_argument("--record", type=Path, help="save detailed results as JSON")
    args = ap.parse_args()
    if sys.version_info < (3, 10):
        for name in ("python3.14", "python3.13", "python3.12", "python3.11", "python3.10"):
            candidate = shutil.which(name)
            if candidate:
                os.execv(candidate, [candidate, "-B", __file__, *sys.argv[1:]])
        raise SystemExit("Python 3.10 or newer is required")
    require(not sys.flags.optimize, "Python assertions must be enabled")
    old = [ROOT / "verification" / "repairs"]
    require((old[0] / "checks" / "catalogue_l1.cpp").is_file(),
            "Could not identify the catalogue and repair suite")
    env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1",
               SOURCE_DATE_EPOCH="1796515200", FORCE_SOURCE_DATE="1")
    env.pop("PYTHONOPTIMIZE", None)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="rota-verification-") as directory:
        work = Path(directory)
        stages = []
        for name, script, opts in (
            ("Repairs and block constructions", old[0] / "verify_all.py",
             ["--math-only", "--output", str(work / "repair.json")]),
            ("Prefix and exchange certificates", PREFIX / "verify_all.py",
             (["--short"] if args.short else []) + ["--record", str(work / "prefix.json")]),
        ):
            print(f"Running {name} ...", flush=True)
            peak = run([sys.executable, "-B", str(script), *opts], ROOT, env, work / "suite.txt")
            result = json.loads(Path(opts[-1]).read_text())
            ok = result.get("all_passed") or result.get("status") == "pass"
            require(ok, f"{name} failed")
            if script.parent == PREFIX:
                require(result["full"] == (not args.short), "Unexpected finite-field scope")
            stages.append(dict(suite=name, peak_tree_bytes=peak, results=result))
            print(f"PASS {name} ({len(result['stages'])} stages)", flush=True)
        reference = census_reference()
        paper, peak = paper_check(work, env)
        usage = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        child_peak = usage if sys.platform == "darwin" else usage * 1024
        peaks = [peak, child_peak] + [s["peak_tree_bytes"] for s in stages]
        require(max(peaks) < LIMIT, "Memory budget exceeded")
        record = dict(version="2.0.0", passed=True, mode="short" if args.short else "full",
                      elapsed_seconds=round(time.monotonic()-start, 2),
                      peak_rss_bytes=max(peaks), limit_bytes=LIMIT, suites=stages,
                      gf5_reference_sha256=reference, manuscript=paper)
        if args.record:
            tmp = args.record.with_suffix(args.record.suffix + ".tmp")
            tmp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
            tmp.replace(args.record)
        match = "identical PDF bytes" if paper["byte_identical"] else "identical page text and rendering"
        print(f"PASS manuscript and bibliography; {match}; maximum observed RSS {max(peaks):,} bytes")


if __name__ == "__main__":
    main()
