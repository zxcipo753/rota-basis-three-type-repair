"""Build the portable verifier deterministically from the release sources."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
ENTRY = """from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

with TemporaryDirectory(prefix='rota-verifier-') as tmp:
    with ZipFile(sys.argv[0]) as bundle:
        bundle.extractall(tmp)
    runpy.run_path(str(Path(tmp)/'verification'/'verify_all.py'), run_name='__main__')
"""


def main():
    paths = [ROOT / "paper" / name for name in ("main.tex", "main.pdf")]
    paths += [BASE / "verify_all.py", BASE / "historical.pyz"]
    for folder in ("marked", "placements", "odd", "groups", "flows"):
        paths += [
            p for p in (BASE / folder).iterdir() if p.suffix in {".cpp", ".json", ".py"}
        ]
    target = ROOT / "verify.pyz"
    temporary = target.with_suffix(".tmp")
    try:
        with ZipFile(temporary, "w") as archive:

            def add(name, content):
                entry = ZipInfo(name, (2026, 12, 7, 0, 0, 0))
                entry.external_attr = 0o100644 << 16
                entry.create_system = 3
                archive.writestr(
                    entry, content, compress_type=ZIP_DEFLATED, compresslevel=9
                )

            add("__main__.py", ENTRY.encode("ascii"))
            for path in sorted(paths):
                add(path.relative_to(ROOT).as_posix(), path.read_bytes())
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
