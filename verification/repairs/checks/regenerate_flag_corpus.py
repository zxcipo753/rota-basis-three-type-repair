"""Regenerate the compact flag corpus from the original, read-only experiment."""
import gzip
import json
import sys
from pathlib import Path

import replay


def generate(source, destination):
    rows_by_group = []
    groups = {}
    plain_verify = replay.verify

    def capture(start, rows, rank):
        key = (rank.__name__, tuple(map(tuple, rows)))
        if key not in groups:
            groups[key] = len(rows_by_group)
            rows_by_group.append(dict(oracle=rank.__name__, vectors=rows, starts=[]))
        rows_by_group[groups[key]]["starts"].append([list(col) for col in start])
        return plain_verify(start, rows, rank)

    replay.verify = capture
    try:
        result = replay.run(source.resolve())
    finally:
        replay.verify = plain_verify
    expected = json.loads((Path(__file__).parent/"data"/"verification.json").read_text())
    assert json.loads(json.dumps(result)) == expected
    assert sum(len(x["starts"]) for x in rows_by_group) == 920
    packed = json.dumps(rows_by_group, separators=(",", ":")).encode()
    destination.write_bytes(gzip.compress(packed, mtime=0))


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))

