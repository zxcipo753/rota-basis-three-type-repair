#!/usr/bin/env python3
"""Rebuild and validate the mathematical supplement, sequentially and offline."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time

if sys.version_info < (3, 10):
    for candidate in ("python3.13", "python3.12", "python3.11", "python3.10", "/opt/miniconda3/bin/python3"):
        newer = shutil.which(candidate)
        if newer and subprocess.call([newer, "-c", "import sys; sys.exit(sys.version_info < (3, 10))"]) == 0:
            os.execv(newer, [newer, "-B", __file__, *sys.argv[1:]])
    sys.exit("Use Python 3.10 or newer.")

HERE = Path(__file__).resolve().parent
CHECKS = HERE / "checks"
DATA = CHECKS / "data"
PAPER = HERE.parent / "paper"
LIMIT = 1_500_000_000
HASHES = {
    "rank3_on9.txt": "0eb643c482565c18e5e4f8762416c0e39b1984d9746080153d269c789869fbd5",
    "rank4_on8.txt": "b3ec15f4f776cc1e32469af15d112e144392d577f22173f5e640e0c8f02488c7",
    "flag_samples.json": "dcddcaad4d8da230175e2b33a89022d2bb4cb30138d8a9b728b0ef12b3633f92",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tree_rss(root):
    # ps reports KiB on both Darwin and Linux. Include the verifier process itself.
    rows = subprocess.check_output(["ps", "-axo", "pid=,ppid=,rss="])
    children = {}
    sizes = {}
    for line in rows.splitlines():
        pid, parent, kib = map(int, line.split())
        children.setdefault(parent, []).append(pid)
        sizes[pid] = kib * 1024
    stack = [root]
    total = sizes.get(os.getpid(), 0)
    while stack:
        pid = stack.pop()
        total += sizes.get(pid, 0)
        stack.extend(children.get(pid, ()))
    return total


class Suite:
    def __init__(self, temp):
        self.temp = temp
        self.stages = []
        self.tree_peak = 0
        self.env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0",
                        SOURCE_DATE_EPOCH="1796515200", FORCE_SOURCE_DATE="1")
        self.env.pop("PYTHONOPTIMIZE", None)

    def run(self, name, command, *, cwd=None):
        start = time.monotonic()
        peak = 0
        with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
            child = subprocess.Popen(list(map(str, command)), cwd=cwd or self.temp, env=self.env,
                                     stdout=out, stderr=err, start_new_session=True)
            try:
                while child.poll() is None:
                    peak = max(peak, tree_rss(child.pid))
                    require(peak < LIMIT, f"Memory budget exceeded in {name}: {peak} bytes")
                    try:
                        child.wait(timeout=0.2)
                    except subprocess.TimeoutExpired:
                        pass
            finally:
                if child.poll() is None:
                    os.killpg(child.pid, signal.SIGKILL)
                    child.wait()
            out.seek(0)
            err.seek(0)
            contents = out.read().decode(errors="replace")
            errors = err.read().decode(errors="replace")
        require(child.returncode == 0, f"{name} exited {child.returncode}\n{errors[-3500:]}\n{contents[-1800:]}")
        self.tree_peak = max(self.tree_peak, peak)
        elapsed = round(time.monotonic() - start, 2)
        self.stages.append(dict(name=name, seconds=elapsed, sampled_tree_rss_bytes=peak))
        print(f"  {name} ({elapsed:.2f} s)", flush=True)
        return contents

    def compare(self, name, command, reference, *, cwd=None):
        result = self.run(name, command, cwd=cwd)
        expected = (DATA / reference).read_text(encoding="utf-8")
        if reference.endswith(".json"):
            require(json.loads(result) == json.loads(expected), f"JSON differs: {reference}")
        else:
            require(result.splitlines() == expected.splitlines(), f"Transcript differs: {reference}")

    def python(self, script, *args):
        return [sys.executable, "-B", CHECKS / (script + ".py"), *args]


def extract_slices(temp):
    for name, hash_value in HASHES.items():
        raw = gzip.decompress((DATA / (name + ".gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == hash_value, f"Input checksum mismatch: {name}")
        (temp / name).write_bytes(raw)


def check_holes(suite, n, instances, seed):
    output = suite.run(f"Fixed-hole samples, rank {n}", [suite.temp / "holes_check", n, instances, seed])
    values = dict(re.findall(r"(\w+)=(\d+)", output))
    baseline = dict(re.findall(r"(\w+)=(\d+)", (DATA / f"holes{n}.txt").read_text()))
    # std::shuffle can sample different instances with different C++ standard libraries.
    for key in ("n", "instances", "arrangements", "unreachable"):
        require(values.get(key) == baseline[key], f"Fixed-hole result differs for {key}")
    require(int(values["solutions"]) > 0 and int(values["defect_one"]) > 0, "Empty fixed-hole test")
    suite.stages[-1]["matches_all_reference_counts"] = (values == baseline)


def build_manuscript(suite):
    manifest = json.loads((DATA / "manuscript.json").read_text())
    for name in ("main.tex", "main.pdf"):
        require(digest(PAPER / name) == manifest[name], f"Manuscript checksum differs: {name}")
    build = suite.temp / "paper"
    build.mkdir()
    shutil.copyfile(PAPER / "main.tex", build / "main.tex")
    if shutil.which("tectonic"):
        suite.run("Typeset manuscript with cached Tectonic", ["tectonic", "--keep-logs", "main.tex"], cwd=build)
    elif shutil.which("pdflatex"):
        for i in (1, 2):
            suite.run(f"Typeset manuscript with pdfLaTeX, pass {i}",
                      ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"], cwd=build)
    else:
        raise ValueError("Full verification needs cached Tectonic or pdfLaTeX. Use --math-only to check only the mathematics.")
    log = (build / "main.log").read_text(errors="replace")
    require(not re.search(r"undefined references|Citation .+ undefined|Reference .+ undefined|Overfull \\[hv]box", log, re.I),
            "Unresolved references or overfull boxes in the rebuilt manuscript")
    pdf = build / "main.pdf"
    require(pdf.read_bytes().startswith(b"%PDF-"), "Invalid rebuilt PDF")
    match = digest(pdf) == manifest["main.pdf"]
    details = {"delivered_hashes_verified": True, "rebuilt_pdf_byte_identical": match}
    try:
        import fitz
    except ImportError:
        fitz = None
    if fitz is not None:
        with fitz.open(pdf) as rebuilt, fitz.open(PAPER / "main.pdf") as shipped:
            require(len(rebuilt) == len(shipped), "Page count differs from the delivered PDF")
            normalize = lambda doc: re.sub(r"\s+", "", "".join(p.get_text() for p in doc))
            equivalent = normalize(rebuilt) == normalize(shipped)
            require(equivalent, "Rebuilt and delivered PDF text differs")
            details.update(pages=len(rebuilt), same_extracted_text=True)
    return details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--math-only", action="store_true", help="skip the manuscript build")
    parser.add_argument("--legacy-source", type=Path, help="also regenerate the flag corpus from an external archived source")
    parser.add_argument("--refresh-catalogue", action="store_true", help="also stream the original published catalogue and compare both slices")
    parser.add_argument("--output", type=Path, help="write the completed run report to this JSON file")
    args = parser.parse_args()
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="rota-verify-") as folder:
        suite = Suite(Path(folder))
        extract_slices(suite.temp)
        if args.refresh_catalogue:
            fresh = suite.temp / "download"
            suite.compare("Published catalogue provenance", suite.python("catalogue_fetch", fresh), "catalogue_source.json")
            for name in ("rank3_on9.txt", "rank4_on8.txt"):
                require(digest(fresh / name) == HASHES[name], f"Public catalogue slice differs: {name}")
        if args.legacy_source:
            reconstructed = suite.temp / "replayed.json.gz"
            suite.run("Regenerate archived flag inputs and compare archived results",
                      suite.python("regenerate_flag_corpus", args.legacy_source.resolve(), reconstructed))
            require(gzip.decompress(reconstructed.read_bytes()) == (suite.temp / "flag_samples.json").read_bytes(),
                    "Regenerated flag corpus differs")
        compiler = os.environ.get("CXX", "c++")
        for stem in ("catalogue_l1", "binary_small", "binary5", "blind_prefix", "marked_low", "holes_check"):
            suite.run("Compile " + stem, [compiler, "-O3", "-std=c++17", CHECKS / (stem + ".cpp"), "-o", suite.temp / stem])
        for n, support in ((3, 9), (4, 8)):
            suite.compare(f"All matroid restrictions, rank {n}", [suite.temp / "catalogue_l1", n, suite.temp / f"rank{n}_on{support}.txt"], f"catalogue{n}.txt")
            suite.compare(f"Binary hyperplane restrictions, rank {n}", [suite.temp / "binary_small", n], f"binary{n}.txt")
        for stem, name in (("binary5", "All binary rank-five L1 cases"), ("blind_prefix", "Search for rank-five four-row prefixes"),
                           ("marked_low", "Minimal marked-transfer obstruction")):
            suite.compare(name, [suite.temp / stem], stem + ".txt")
        suite.compare("Independent finite-rank witnesses and hyperplane replays",
                      suite.python("independent_verify", suite.temp), "independent_verify.json", cwd=DATA)
        for script, title, ref in (
            ("flag_corpus", "Real-matroid full-flag paths", "flag_check"), ("triangle_cycle", "Sharp graphic width-one examples", "triangle_check"),
            ("exceptional_row", "One-exceptional-row examples", "exceptional_check"), ("positive_checks", "Block assembly and frozen completion", "positive_checks"),
            ("prefix_verify", "Independent prefix orbit cover, weak flats and multiplicities", "prefix_checks"),
            ("asymmetric", "Unequal multiplicity induction and actual binary prefixes", "asymmetric"),
            ("field_prefix", "Unequal prefixes over odd finite fields", "field_prefix"),
            ("degenerate", "One exceptional pair and the protected path", "degenerate"), ("dynamic", "Static and dynamic paths on the explicit graphs", "dynamic"),
            ("revisit", "Complete marked-transfer tree and graphic lifts", "revisit")):
            suite.compare(title, suite.python(script), ref + ".json", cwd=DATA)
        check_holes(suite, 6, 600, 610206)
        check_holes(suite, 7, 150, 710206)
        manuscript = None if args.math_only else build_manuscript(suite)
        rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        child_peak = rss if sys.platform == "darwin" else rss * 1024
        require(child_peak < LIMIT, "Kernel-reported child RSS exceeded the memory budget")
        result = dict(status="pass", platform=platform.system(), python=platform.python_version(),
                      seconds=round(time.monotonic() - start, 2), checks=len(suite.stages),
                      sampled_tree_peak_bytes=suite.tree_peak, child_peak_rss_bytes=child_peak,
                      limit_bytes=LIMIT, catalogue_download_checked=args.refresh_catalogue,
                      archived_source_regenerated=bool(args.legacy_source), manuscript=manuscript, stages=suite.stages)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"PASS  {result['checks']} stages, {result['seconds']:.2f} s, observed tree peak {suite.tree_peak / 1e6:.1f} MB")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"FAIL  {exc}")
