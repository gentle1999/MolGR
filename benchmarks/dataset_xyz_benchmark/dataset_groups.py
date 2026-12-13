"""Group complete benchmark datasets by multiplicity, without moving any rows.

The original five use their published eligible cases. Optional new sources keep
all attempted inputs for timing and use only prequalified references for hits.
"""

import argparse
import csv
import hashlib
import io
import itertools
import sqlite3
import zipfile
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path


BASE = ("geom-qm9", "geom-drugs", "tmqmg-corrected", "borylxat", "bde")
ADDED = ("Octa-MK", "Duan")
RANKED = {"molgr_cpp", "molgr_python", "arc", "yarp"}
ALIAS = {"molgr_fallback": "molgr_python", "arc_perceive": "arc"}
GROUPS = ("singlets_only", "contains_non_singlets")


def classify(counts):
    """Unknown spin is a data error. Never infer multiplicity from radicals."""
    if not counts or any(type(m) is not int or m < 1 or n <= 0 for m, n in counts.items()):
        raise ValueError("Invalid multiplicity inventory")
    return GROUPS[0] if set(counts) == {1} else GROUPS[1]


def original_inventory(archive, root, name):
    file = "borylxat-optimized" if name == "borylxat" else name
    path = root / (file + ".sqlite")
    counts = Counter()
    sql = "select id,molecule,conformer,multiplicity from cases where reference_status='valid' order by id"
    with closing(
        sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    ) as db, archive.open(name + "/cases.csv") as src:
        for line, record in itertools.zip_longest(
            csv.DictReader(io.TextIOWrapper(src, encoding="utf8")), db.execute(sql)
        ):
            if (
                not line
                or not record
                or (int(line["case_id"]), line["molecule"], line["conformer"]) != record[:3]
            ):
                raise ValueError(f"Frozen case list and multiplicity store disagree for {name}")
            counts[record[3]] += 1
    return counts


def read(path):
    with path.open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp))


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def quantile(ordered, frac):
    if not ordered:
        return ""
    x = (len(ordered) - 1) * frac
    i = int(x)
    return round(ordered[i] + (x - i) * (ordered[min(i + 1, len(ordered) - 1)] - ordered[i]), 6)


def pool(method, rows, times):
    """Use structure-level denominators and individual timed calls."""
    valid = sum(int(row["eligible"]) for row in rows)
    attempted = sum(int(row["attempted"]) for row in rows)
    times = sorted(times)
    if sum(int(row["timed"]) for row in rows) != len(times):
        raise ValueError(f"{method} inconsistent timing denominator")
    result = {
        "method": method,
        "attempted": attempted,
        "eligible": valid,
        "unresolved": attempted - valid,
    }
    for k in (1, 3, 5, 10):
        available = k == 1 or method in RANKED
        count = sum(int(row[f"hits_at_{k}"]) for row in rows) if available else ""
        if available and not 0 <= count <= valid:
            raise ValueError("Invalid hits")
        result[f"hits_at_{k}"] = count
        result[f"percent_at_{k}"] = round(100 * count / valid, 6) if available and valid else ""
    result.update(
        timeout_no_graph=sum(int(row["timeout_no_graph"]) for row in rows),
        timed=len(times),
        p50_ms=quantile(times, 0.5),
        p95_ms=quantile(times, 0.95),
    )
    return result


def export(archive, case_dir, out, spin=None):
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        sums = {
            file: sha
            for sha, file in (
                line.split(None, 1) for line in z.read("SHA256SUMS").decode().splitlines()
            )
        }
        for f in ("summary.csv", *(s + "/cases.csv" for s in BASE)):
            if hashlib.sha256(z.read(f)).hexdigest() != sums[f]:
                raise ValueError(f"Frozen data digest mismatch {f}")
        rows = list(csv.DictReader(io.StringIO(z.read("summary.csv").decode())))
        methods = [r["method"] for r in rows if r["dataset"] == "all"]
        inventory = {name: original_inventory(z, case_dir, name) for name in BASE}
        data = {
            (r["dataset"], r["method"]): dict(
                r, attempted=r["eligible"], timeout_no_graph=r["timeout"]
            )
            for r in rows
            if r["dataset"] in BASE
        }
        if spin:
            new = read(spin / "cases.csv")
            if {r["source"] for r in new} != set(ADDED):
                raise ValueError("Expected complete Octa-MK and Duan sources")
            for name in ADDED:
                inventory[name] = Counter(
                    int(r["multiplicity"]) for r in new if r["source"] == name
                )
            for r in read(spin / "summary.csv"):
                if r["group"] not in ADDED:
                    continue
                key = r["group"], ALIAS.get(r["method"], r["method"])
                if key in data:
                    raise ValueError("Duplicate method row")
                data[key] = dict(
                    r,
                    eligible=r["valid"],
                    timeout_no_graph=int(r["timeout"]) - int(r["timeout_with_graph"]),
                )
        groups = {k: classify(v) for k, v in inventory.items()}
        membership = []
        for name, counts in inventory.items():
            denominators = {
                (int(data[name, m]["attempted"]), int(data[name, m]["eligible"])) for m in methods
            }
            if len(denominators) != 1 or sum(counts.values()) != next(iter(denominators))[0]:
                raise ValueError(f"Method denominator mismatch for {name}")
            attempted, eligible = denominators.pop()
            membership.append(
                {
                    "group": groups[name],
                    "dataset": name,
                    "attempted": attempted,
                    "eligible": eligible,
                    "unresolved": attempted - eligible,
                    "multiplicities": " ".join(str(m) for m in sorted(counts)),
                }
            )
        write(out / "datasets.csv", membership)
        table = []
        sources = []
        for m in methods:
            times = defaultdict(list)
            for name in BASE:
                with z.open(name + "/" + m + ".csv") as raw:
                    csvrows = csv.reader(io.TextIOWrapper(raw, encoding="utf8", newline=""))
                    header = next(csvrows)
                    j = header.index("ms" if "ms" in header else "method_ms")
                    times[name] = [float(r[j]) for r in csvrows if r[j]]
            if spin:
                new_id = next((mid for mid, alias in ALIAS.items() if alias == m), m)
                for r in read(spin / (new_id + ".csv")):
                    if r["method_ms"]:
                        times[r["source"]].append(float(r["method_ms"]))
            for name in inventory:
                sources.append(
                    {
                        "group": groups[name],
                        "dataset": name,
                        **pool(m, [data[name, m]], times[name]),
                    }
                )
            for group in GROUPS:
                names = [n for n in inventory if groups[n] == group]
                metrics = pool(
                    m,
                    [data[n, m] for n in names],
                    itertools.chain.from_iterable(times[n] for n in names),
                )
                table.append({"group": group, **metrics})
        write(out / "groups.csv", sorted(table, key=lambda r: GROUPS.index(r["group"])))
        write(
            out / "methods.csv", sorted(sources, key=lambda r: list(inventory).index(r["dataset"]))
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("case_dir", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--spin", type=Path, help="Verified spin_summary export folder")
    export(**vars(cli.parse_args()))
