"""Check the catalog files and their full matrix multiplication identities over Q."""

import argparse
import gzip
import hashlib
import json
import math
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_index():
    index = json.loads((ROOT / "matmulcatalog-index.json").read_bytes())
    require(index["spec"] == "matmulcatalog-index/1", "unsupported index")
    require(index["layout"] == "sparse-rows" and index["c_order"] == "column-major",
            "unexpected coefficient layout")
    require(index["citation"] and index["licence"], "missing citation or licence")

    paths = set()
    for item in index["schemes"]:
        n, m, p = item["format"]
        rank, kind = item["rank"], item["class"]
        require(all(type(x) is int and x > 0 for x in (n, m, p, rank)), "invalid dimensions or rank")
        require(kind in ("ZT", "Z", "Q"), "unknown coefficient class")
        name = f"schemes/{n}x{m}x{p}_m{rank}_{kind}.json.gz"
        require(item["path"] == name and name not in paths, f"invalid or duplicate path for {name}")
        paths.add(name)

    files = {p.relative_to(ROOT).as_posix() for p in (ROOT / "schemes").glob("*.json*")}
    require(paths and paths == files, "index and schemes directory disagree")
    return index["schemes"]


def clear_row(row, size):
    """Return integer entries, their common denominator, and the coefficient class."""
    require(isinstance(row, list) and row, "empty or invalid factor")
    entries = []
    denominator = 1
    kind = 0
    previous = -1
    for i, value in row:
        require(type(i) is int and previous < i < size, "invalid or unsorted position")
        previous = i
        if type(value) is int:
            require(value != 0, "explicit zero in sparse row")
            if abs(value) > 1:
                kind = max(kind, 1)
        else:
            require(type(value) is str, "expected an integer or fraction")
            fraction = Fraction(value)
            require(fraction.denominator > 1 and str(fraction) == value, "expected a reduced fraction")
            denominator = math.lcm(denominator, fraction.denominator)
            value = fraction
            kind = 2
        entries.append((i, value))
    if denominator != 1:
        entries = [(i, x.numerator * (denominator // x.denominator)) for i, x in entries]
    return entries, denominator, kind


def check_tensor(obj, item):
    n, m, p = item["format"]
    rank = item["rank"]
    require(obj["n"] == [n, m, p] and obj["m"] == rank, "shape or rank mismatch")
    factors = [obj[key] for key in ("u_sparse", "v_sparse", "w_sparse")]
    require(all(isinstance(f, list) and len(f) == rank for f in factors), "wrong number of rows")

    # Index products by the A entries they use. A and B are row-major.
    products = [[] for _ in range(n * m)]
    kind = 0
    for u, v, w in zip(*factors):
        a, da, ka = clear_row(u, n * m)
        b, db, kb = clear_row(v, m * p)
        c, dc, kc = clear_row(w, n * p)
        kind = max(kind, ka, kb, kc)
        for i, x in a:
            products[i].append((x, da * db * dc, b, c))
    require(("ZT", "Z", "Q")[kind] == item["class"], "wrong coefficient class")

    # Fix A[i,j] and compare every coefficient of B against every output.
    # Clear denominators separately for each slice. C[i,k] has index k*n+i.
    for pos, terms in enumerate(products):
        i, j = divmod(pos, m)
        scale = math.lcm(*(den for _, den, _, _ in terms))
        totals = defaultdict(int)
        for x, den, b, c in terms:
            x *= scale // den
            for col, y in b:
                weight = x * y
                offset = col * (n * p)
                for out, z in c:
                    totals[offset + out] += weight * z
        for k in range(p):
            totals[(j * p + k) * (n * p) + k * n + i] -= scale
        require(not any(totals.values()), f"incorrect tensor coefficient for A[{i},{j}]")


def check(item):
    name = item["path"]
    try:
        body = (ROOT / name).read_bytes()
        require(hashlib.sha256(body).hexdigest() == item["sha256"], "compressed hash mismatch")
        raw = gzip.decompress(body)
        require(hashlib.sha256(raw).hexdigest() == item["json_sha256"], "JSON hash mismatch")
        check_tensor(json.loads(raw), item)
    except Exception as error:
        raise ValueError(f"{name} failed to verify ({error})") from error
    return name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3, help="number of worker processes")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    schemes = read_index()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for name in pool.map(check, schemes):
            print(f"Verified {name}", flush=True)
    print(f"Verified {len(schemes)} exact matrix multiplication identities over Q.")


if __name__ == "__main__":
    main()
