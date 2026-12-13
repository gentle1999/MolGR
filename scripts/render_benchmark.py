"""Render the 3 + 4 benchmark tables and figures from case records or the public CSV."""

import argparse
import csv
import hashlib
import io
import json
import math
import sqlite3
import zipfile
import zlib
from collections import Counter
from contextlib import closing
from pathlib import Path


HERE = Path(__file__).resolve().parent
# The downloadable bundle places this script alongside its manifest.
BUNDLED = (HERE / "versions.csv").is_file()
MANIFEST = (HERE if BUNDLED else HERE.parent / "benchmarks") / "versions.csv"
REPORT = HERE / "tables/summary.csv" if BUNDLED else HERE.parent / "docs/benchmarks/summary.csv"
OUTPUT = HERE / "figures" if BUNDLED else HERE.parent / "docs/assets"
GROUPS = {
    "singlets_only": ("geom-qm9", "geom-drugs", "tmqmg-corrected"),
    "contains_non_singlets": ("borylxat", "bde", "Octa-MK", "Duan"),
}
TITLES = {
    "singlets_only": ("singlets", "Singlet-only datasets", "All inputs have M = 1"),
    "contains_non_singlets": (
        "nonsinglets",
        "Datasets containing non-singlets",
        "Each dataset includes inputs with M > 1",
    ),
}
SYSTEMS = {
    "geom-qm9": ("GEOM-QM9", "Small organic molecules with up to nine heavy atoms (C, N, O or F)"),
    "geom-drugs": ("GEOM-Drugs", "Drug-like molecules, one conformer per sampled compound"),
    "tmqmg-corrected": (
        "tmQMg-Corrected",
        "Transition-metal complexes with singlet input multiplicity",
    ),
    "borylxat": (
        "BorylXAT-DB",
        "Chlorine transfer to boryl radicals, including reactants and products",
    ),
    "bde": ("BDE", "Carbon-containing doublet radicals from homolytic bond cleavage"),
    "Octa-MK": ("Octa-MK", "Octahedral metal complexes in paired spin states"),
    "Duan": ("Duan", "Metal complexes with paired singlet and quintet geometries"),
}
TMC = "tmqmg-corrected"
# Released reference revision 55fe3f2. The historical bundle contains older results.
RESCORED_SHA256 = "6b65772d41e0663d362785b8d6c18bf7ef6a6a06d65dbf92b766a2fe974636e8"
CUTS = (1, 3, 5, 10)
RANKED = ("molgr_cpp", "molgr_fallback", "yarp", "arc_perceive")
PERCENTILES = (5, 25, 50, 75, 95, 99)
OUTCOMES = (
    ("match", "Match", "#0072b2"),
    ("no_match", "No match", "#d55e00"),
    ("timeout", "Timeout", "#252a31"),
)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def best_values(rows):
    """Return column maxima eligible for emphasis, comparing exact counts within a panel."""
    if len({int(row["eligible"]) for row in rows}) != 1:
        raise ValueError("Methods must share one scoring denominator per panel.")
    winners = {}
    for k in CUTS:
        key = f"hits_at_{k}"
        maximum = max((int(r[key]) for r in rows if r[key] != ""), default=None)
        if k == 1 or (maximum is not None and maximum > winners[1]):
            winners[k] = maximum
    return winners


def quantiles(times):
    values = sorted(times)
    result = {}
    for p in PERCENTILES:
        position = (len(values) - 1) * p / 100
        lo = int(position)
        value = values[lo] + (position - lo) * (values[math.ceil(position)] - values[lo])
        result[f"p{p:02}_ms"] = value
    return result


def case_metrics(archive, bundle, method, runner):
    """Keep all timed calls, but count only eligible timeouts in the outcome bars."""
    times = {name: [] for name in SYSTEMS}
    timeouts = Counter()
    for name in SYSTEMS:
        if name in ("Octa-MK", "Duan", TMC):
            continue
        with archive.open(f"{name}/{method}.csv") as f:
            rows = csv.reader(io.TextIOWrapper(f, encoding="utf-8"))
            header = next(rows)
            col = header.index("ms" if "ms" in header else "method_ms")
            times[name] = [float(r[col]) for r in rows if r[col]]
    for r in read_csv(bundle / "results" / f"{runner}.csv"):
        name = r["source"]
        if r["method_ms"]:
            times[name].append(float(r["method_ms"]))
        if (
            r["reference_status"] == "valid"
            and r["status"] == "timeout"
            and r["interrupted_phase"] == "method"
            and r["graph_returned"] == "0"
        ):
            timeouts[name] += 1
    return times, timeouts


def rescored_metrics(directory, methods):
    """Recount the frozen decisions, including partial output before a timeout."""
    path = directory / "rescored.csv"
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != RESCORED_SHA256:
        raise ValueError("Unexpected tmQMg rescore file. Verify the extracted rescore archive.")
    times = {m: [] for m in methods}
    counts = {m: Counter() for m in methods}
    with path.open(encoding="utf-8", newline="") as stream:
        for record in csv.DictReader(stream):
            method = record["method"]
            row = counts[method]
            row["eligible"] += 1
            if record["ms"]:
                times[method].append(float(record["ms"]))
            if record["status"] == "timeout" and int(record["graphs"]) == 0:
                row["timeout_no_graph"] += 1
            rank = int(record["first_hit"] or 0)
            if rank:
                for k in CUTS:
                    if rank <= k:
                        row[f"hits_at_{k}"] += 1
    return times, counts


def from_bundle(bundle, manifest, rescore):
    """Combine six archived datasets with the tmQMg re-evaluation."""
    members = read_csv(bundle / "datasets.csv")
    mapping = {name: group for group, names in GROUPS.items() for name in names}
    if {r["dataset"]: r["group"] for r in members} != mapping or len(members) != len(mapping):
        raise ValueError("Expected the seven complete datasets in their original groups.")
    sources = {(r["dataset"], r["method"]): r for r in read_csv(bundle / "methods.csv")}
    updated_times, counts = rescored_metrics(rescore, [r["method"] for r in manifest])
    output = []
    with zipfile.ZipFile(bundle / "original-five/benchmark.zip") as archive:
        for entry in manifest:
            method = entry["method"]
            times, timeouts = case_metrics(archive, bundle, method, entry["runner_id"])
            times[TMC] = updated_times[method]
            tm = sources[TMC, method]
            updated = counts[method]
            tm.update(
                attempted=updated["eligible"],
                eligible=updated["eligible"],
                timed=len(times[TMC]),
                timeout_no_graph=updated["timeout_no_graph"],
                **{
                    f"hits_at_{k}": updated[f"hits_at_{k}"]
                    for k in CUTS
                    if tm[f"hits_at_{k}"] != ""
                },
            )
            for group, datasets in GROUPS.items():
                # Pool raw times, including calls that returned no graph or lacked a target.
                for name in datasets:
                    row = sources[name, method]
                    if int(row["unresolved"]) == 0:
                        timeouts[name] = int(row["timeout_no_graph"])
                for name in (group, *datasets):
                    panels = datasets if name == group else (name,)
                    rows = [sources[n, method] for n in panels]
                    values = [v for n in panels for v in times[n]]
                    q = quantiles(values)

                    def total(field, records=rows):
                        return sum(int(r[field]) for r in records)

                    if len(values) != total("timed") or (
                        name not in (group, TMC)
                        and any(
                            abs(q[key] - float(rows[0][key])) > 1e-6 for key in ("p50_ms", "p95_ms")
                        )
                    ):
                        raise ValueError(f"Timing mismatch for {name}, {method}")
                    item = {
                        "group": group,
                        "dataset": name,
                        "method": entry["name"],
                        "attempted": total("attempted"),
                        "eligible": total("eligible"),
                    }
                    for k in CUTS:
                        key = f"hits_at_{k}"
                        available = [r[key] != "" for r in rows]
                        if any(available) != all(available):
                            raise ValueError(f"Inconsistent Top-{k} support for {method}")
                        # Keep zeros distinct from unreported higher cutoffs.
                        item[key] = str(total(key)) if all(available) else ""
                        item[f"percent_at_{k}"] = (
                            100 * int(item[key]) / item["eligible"] if item[key] else ""
                        )
                    match = int(item["hits_at_10"] or item["hits_at_1"])
                    timeout = sum(timeouts[n] for n in panels)
                    item.update(
                        match=match,
                        no_match=item["eligible"] - match - timeout,
                        timeout=timeout,
                        all_timeout_no_graph=total("timeout_no_graph"),
                        timed=len(values),
                        **q,
                    )
                    output.append(item)
    return output


def from_run(results, cases, manifest):
    """Recount a full run from the saved decisions and original input partitions."""
    stores = ("geom-qm9", "geom-drugs", TMC, "borylxat", "bde", "spin-wbo")
    counts = {name: {} for name in SYSTEMS}
    times = {name: {} for name in SYSTEMS}
    runtime = None
    for store in stores:
        source = cases / f"{store}.sqlite"
        with source.open("rb") as stream:
            digest = hashlib.sha256()
            for block in iter(lambda: stream.read(1 << 20), b""):
                digest.update(block)
        spin = store == "spin-wbo"
        with closing(sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            sql = "SELECT id, reference_status, " + ("evidence" if spin else "NULL")
            sql += " FROM cases WHERE reference_status='valid'"
            if spin:
                sql += " OR reference_status='unresolved'"
            inputs = {
                i: (json.loads(extra)["source"] if spin else store, status == "valid")
                for i, status, extra in db.execute(sql)
            }
        for entry in manifest:
            runner = entry["runner_id"]
            folder = results / ("spin" if spin else store) / runner
            report = json.loads((folder / "summary.json").read_text())
            p = report["provenance"]
            ranked = runner in RANKED
            current = (p["python"], p["packages"], p["native_binary_sha256"], p["code_sha256"])
            policy = {
                "use_chirality": False,
                "ignore_metal_coordination_bonds": True,
                "max_resonance": 100000 if spin or store == TMC else 5000,
                "comparison_timeout_seconds": 5,
            }
            if runtime is None:
                runtime = current
            if (
                runtime != current
                or p["comparison_policy"] != policy
                or p["method"] != runner
                or report["dataset"] != store
                or report["pilot"]
                or not report["complete"]
                or p["case_store_sha256"] != digest.hexdigest()
                or p.get("top_k") != (10 if ranked else None)
                or (ranked and p.get("python_hash_seed") != "0")
                or p["timeout_seconds"] != 10
                or p["comparison_timeout_seconds"] != 5
            ):
                raise ValueError(f"Inconsistent or incomplete run in {folder}")
            partitions = ("Octa-MK", "Duan") if spin else (store,)
            for name in partitions:
                counts[name][runner] = Counter()
                times[name][runner] = []
            path = folder / f"{runner}.sqlite"
            rank = "first_hit" if ranked else "CASE WHEN decision='equivalent' THEN 1 END"
            sql = f"""SELECT case_id, method_ms, {rank},
                      CASE WHEN status='timeout' THEN detail END FROM results"""
            with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
                seen = 0
                for i, ms, hit, timeout in db.execute(sql):
                    name, eligible = inputs[i]
                    seen += 1
                    row = counts[name][runner]
                    row["attempted"] += 1
                    row["eligible"] += eligible
                    if ms is not None:
                        times[name][runner].append(ms)
                    if timeout is not None:
                        detail = json.loads(zlib.decompress(timeout))
                        delivered = (
                            detail.get("candidate_count")
                            if ranked
                            else detail.get("graph_returned")
                        )
                        if detail.get("interrupted_phase") == "method" and not delivered:
                            row["all_timeout_no_graph"] += 1
                            row["timeout"] += eligible
                    if hit is not None:
                        if not eligible or not 1 <= hit <= 10:
                            raise ValueError(f"Invalid match in {path} for case {i}")
                        row["match"] += 1
                        for k in CUTS:
                            row[f"hits_at_{k}"] += hit <= k
            totals = sum((counts[n][runner] for n in partitions), Counter())
            if (
                seen != len(inputs)
                or totals["eligible"] != report["eligible_conformers"]
                or totals["match"] != report["matched_conformers"]
                or (
                    ranked
                    and any(
                        totals[f"hits_at_{k}"] != report["top_k"][str(k)]["matches"] for k in CUTS
                    )
                )
            ):
                raise ValueError(f"Results disagree with the task summary in {folder}")

    def aggregate(entry, names):
        runner = entry["runner_id"]
        total = sum((counts[n][runner] for n in names), Counter())
        values = [v for n in names for v in times[n][runner]]
        eligible = total["eligible"]
        row = {"method": entry["name"], "attempted": total["attempted"], "eligible": eligible}
        for k in CUTS:
            available = k == 1 or runner in RANKED
            hits = total[f"hits_at_{k}"]
            row[f"hits_at_{k}"] = hits if available else ""
            row[f"percent_at_{k}"] = 100 * hits / eligible if available else ""
        row.update(
            match=total["match"],
            no_match=eligible - total["match"] - total["timeout"],
            timeout=total["timeout"],
            all_timeout_no_graph=total["all_timeout_no_graph"],
            timed=len(values),
            **quantiles(values),
        )
        return row

    rows = []
    for group, names in GROUPS.items():
        for name in (group, *names):
            for entry in manifest:
                row = aggregate(entry, names if name == group else (name,))
                rows.append(dict(group=group, dataset=name, **row))
    pooled = [aggregate(entry, SYSTEMS) for entry in manifest]
    return rows, sorted(pooled, key=lambda row: -row["hits_at_1"])


def validate(rows, methods):
    ids = {v: k for k, v in methods.items()}
    data = {(r["dataset"], ids[r["method"]]): r for r in rows}
    panels = {name: g for g, names in GROUPS.items() for name in (g, *names)}
    if len(data) != len(rows) or data.keys() != {(p, m) for p in panels for m in methods}:
        raise ValueError("Expected one row for each panel and implementation.")
    for (name, method), r in data.items():
        counts = [int(r[key]) for key, _, _ in OUTCOMES]
        eligible = int(r["eligible"])
        hits = [int(r[f"hits_at_{k}"]) for k in CUTS if r[f"hits_at_{k}"] != ""]
        if (
            r["group"] != panels[name]
            or min(counts) < 0
            or sum(counts) != eligible
            or hits != sorted(hits)
            or counts[0] != hits[-1]
            or int(r["timeout"]) > int(r["all_timeout_no_graph"])
        ):
            raise ValueError(f"Inconsistent counts for {name}, {method}")
        for k in CUTS:
            if r[f"hits_at_{k}"] != "" and not math.isclose(
                float(r[f"percent_at_{k}"]), 100 * int(r[f"hits_at_{k}"]) / eligible
            ):
                raise ValueError(f"Inconsistent Top-{k} percentage for {name}, {method}")
        if name in GROUPS:
            for field in (
                "attempted",
                "eligible",
                "timed",
                "match",
                "no_match",
                "timeout",
                "all_timeout_no_graph",
                *(f"hits_at_{k}" for k in CUTS),
            ):
                if int(r[field] or 0) != sum(
                    int(data[n, method][field] or 0) for n in GROUPS[name]
                ):
                    raise ValueError(f"Inconsistent pooled {field} for {name}, {method}")
    return data


def order(data, group, methods):
    return sorted(methods, key=lambda m: -int(data[group, m]["hits_at_1"]))


def table_body(group, methods, data):
    """Write Top-1 and Top-10 side by side with the same emphasis as the SVG."""
    panels = (*GROUPS[group], group)
    best = {name: best_values([data[name, m] for m in methods]) for name in panels}
    lines = []
    for method in order(data, group, methods):
        cells = [methods[method]]
        for name in panels:
            row = data[name, method]
            rates = []
            for k in (1, 10):
                hits = row[f"hits_at_{k}"]
                if hits == "":
                    rates.append("—")
                    continue
                value = f"{100 * int(hits) / int(row['eligible']):.3f}"
                rates.append(f"**{value}**" if int(hits) == best[name].get(k) else value)
            cells.append(" / ".join(rates))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def update_tables(path, methods, data):
    text = path.read_text(encoding="utf-8")
    for group in GROUPS:
        start = f"<!-- {group} -->"
        end = f"<!-- /{group} -->"
        if text.count(start) != 1 or text.count(end) != 1:
            raise ValueError(f"Missing table markers for {group} in {path}")
        head, table = text.split(start)
        block, tail = table.split(end)
        title, divider = block.strip().splitlines()[:2]
        text = f"{head}{start}\n\n{title}\n{divider}\n{table_body(group, methods, data)}\n\n{end}{tail}"
    path.write_text(text, encoding="utf-8")


def draw(group, methods, data, output, pdf):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams.update(
        {
            "font.family": ["Arial", "Liberation Sans", "sans-serif"],
            "font.size": 6,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "axes.unicode_minus": False,
            "svg.hashsalt": "whole-dataset-figures",
        }
    )
    suffix, title, description = TITLES[group]
    panels = (group, *GROUPS[group])
    method_order = order(data, group, methods)
    row_height = 8.7
    panel_height = 17 + row_height * len(methods)
    legend_y = 56 + panel_height * len(panels)
    width, height = 180 / 25.4 * 72, legend_y + 8
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    ink, gray = "#20262a", "#495963"

    def text(x, y, value, align="left", size=6, weight="normal", color=ink):
        return ax.text(
            x, y, value, ha=align, va="center", fontsize=size, weight=weight, color=color
        )

    def line(x1, x2, y, color="#54636a", weight=0.6):
        return ax.plot([x1, x2], [y, y], color=color, lw=weight, solid_capstyle="butt")[0]

    def box(x, y, w, h, fill, edge="none"):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, linewidth=0.5))

    left_margin, right = 3, width - 3
    rate_x = (92, 117, 142, 167)
    bar_x, bar_w = 172, 24
    count_x = (221, 251, 277)
    axis_x, axis_w = 286, 143
    time_x = (465, right)

    text(left_margin, 9, title, size=9, weight="bold")
    text(right, 9, description, "right", 6.5, color=gray)
    line(left_margin, right, 17, ink, 0.7)
    for left, end, title in [
        (68, rate_x[-1], "Top-k match rate (%)"),
        (bar_x, count_x[-1], "Reconstruction outcomes (count)"),
        (axis_x - 1, right, "End-to-end time, all timed calls (ms)"),
    ]:
        text((left + end) / 2, 24, title, "center", 6.7, "bold")
        line(left, end, 30, weight=0.45)
    text(left_margin, 37, "Method")
    for x, k in zip(rate_x, CUTS):
        text(x, 37, f"Top-{k} ↑", "right", 5.5)
    text(bar_x + bar_w / 2, 37, "Share", "center", 5.5)
    for x, (_, label, _) in zip(count_x, OUTCOMES):
        text(x, 37, label, "right", 5.5)
    minimum = min(float(row["p05_ms"]) for row in data.values() if int(row["timed"]))
    first_power = min(-1, math.floor(math.log10(minimum)))
    ticks = range(first_power, 5)

    def time_position(power):
        return axis_x + axis_w * (power - first_power) / (4 - first_power)

    for power in ticks:
        label = f"{10**power:g}" if power < 3 else f"{10 ** (power - 3)}k"
        text(time_position(power), 37, label, "center", 5.5)
    for x, label in zip(time_x, ("P50", "P95")):
        text(x, 37, f"{label} ↓", "right")
    line(left_margin, right, 43, weight=0.5)

    for panel, dataset in enumerate(panels):
        top = 46 + panel_height * panel
        records = [data[dataset, m] for m in methods]
        size = int(records[0]["eligible"])
        attempted = int(records[0]["attempted"])
        best = best_values(records)
        if dataset == group:
            name, note = (
                "Pooled",
                f"{len(GROUPS[group])} complete datasets, weighted by eligible structures",
            )
        else:
            name, note = SYSTEMS[dataset]
        box(left_margin, top, right - left_margin, 11, "#dce9ee" if not panel else "#eef2f3")
        text(5, top + 5.5, name, size=7, weight="bold")
        text(74, top + 5.5, note, size=6.2)
        count_note = (
            f"{size:,} eligible"
            if size == attempted
            else f"{size:,} eligible / {attempted:,} inputs"
        )
        text(right - 3, top + 5.5, count_note, "right", color=gray)
        for power in ticks:
            x = time_position(power)
            ax.plot([x, x], [top + 12, top + panel_height - 4], color="#c6d0d4", lw=0.35, zorder=0)
        for index, method in enumerate(method_order):
            label = methods[method]
            row = data[dataset, method]
            y = top + 17 + row_height * index
            text(
                5, y, label, weight="bold" if method in ("molgr_cpp", "molgr_python") else "normal"
            ).set_gid(f"method-{dataset}-{method}")
            for x, k in zip(rate_x, CUTS):
                hits = row[f"hits_at_{k}"]
                rate = f"{int(hits) * 100 / size:.3f}" if hits != "" else "-"
                winner = hits != "" and int(hits) == best.get(k)
                rate_label = text(x, y, rate, "right", weight="bold" if winner else "normal")
                rate_label.set_gid(f"rate-{dataset}-{method}-top{k}")
                if winner:
                    bounds = rate_label.get_window_extent(fig.canvas.get_renderer()).transformed(
                        ax.transData.inverted()
                    )
                    underline = line(bounds.xmin, bounds.xmax, y + 3, ink, 0.4)
                    underline.set_gid(f"underline-{dataset}-{method}-top{k}")
            counts = [int(row[key]) for key, _, _ in OUTCOMES]
            left = bar_x
            for x, count, (_, _, color) in zip(count_x, counts, OUTCOMES):
                w = bar_w * count / size
                if w:
                    box(left, y - 1.8, w, 3.6, color)
                left += w
                text(x, y, f"{count:,}", "right").set_gid(
                    f"count-{dataset}-{method}-{count_x.index(x)}"
                )
            if not int(row["timed"]):
                for x in time_x:
                    text(x, y, "-", "right")
                continue
            quantiles = [float(row[f"p{p:02}_ms"]) for p in PERCENTILES]
            assert quantiles == sorted(quantiles) and 0 < quantiles[0] <= quantiles[-1] <= 10000
            low, q1, middle, q3, high, tail = [time_position(math.log10(v)) for v in quantiles]
            line(low, high, y, gray, 0.5)
            for x in (low, high):
                ax.plot([x, x], [y - 1.6, y + 1.6], lw=0.45, color=gray)
            box(q1, y - 1.8, q3 - q1, 3.6, "#cedae0", gray)
            ax.plot(tail, y, marker="D", mfc="white", mec=gray, mew=0.45, ms=2.6)
            ax.plot(middle, y, marker="o", mfc="#1d3341", mec="none", ms=2.8)
            for x, value in zip(time_x, (quantiles[2], quantiles[4])):
                text(x, y, f"{value:,.2f}", "right").set_gid(
                    f"time-{dataset}-{method}-p{50 if x == time_x[0] else 95}"
                )

    line(left_margin, right, legend_y - 8, weight=0.5)
    for x, (_, label, color) in zip((5, 41, 87), OUTCOMES):
        box(x, legend_y - 2, 5, 4, color)
        text(x + 8, legend_y, label)

    ax.plot(285, legend_y, marker="o", mfc="#1d3341", mec="none", ms=2.8)
    text(290, legend_y, "P50")
    box(321, legend_y - 1.8, 8, 3.6, "#cedae0", gray)
    text(332, legend_y, "P25–P75")
    line(386, 396, legend_y, gray, 0.5)
    for x in (386, 396):
        ax.plot([x, x], [legend_y - 1.6, legend_y + 1.6], lw=0.45, color=gray)
    text(399, legend_y, "P05–P95")
    ax.plot(467, legend_y, marker="D", mfc="white", mec=gray, mew=0.45, ms=2.6)
    text(472, legend_y, "P99")

    path = output / f"benchmark-{suffix}.svg"
    fig.savefig(path, metadata={"Date": None, "Language": "en"})
    if pdf:
        fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-bundle",
        type=Path,
        help="Original seven-dataset bundle, used with --rescore.",
    )
    parser.add_argument(
        "--pdf", action="store_true", help="Also export both figures as vector PDFs."
    )
    parser.add_argument(
        "--rescore", type=Path, help="Extracted tmQMg rescore directory containing rescored.csv."
    )
    parser.add_argument(
        "--from-run", type=Path, help="Rebuild local figures and CSVs from 60 tasks."
    )
    parser.add_argument("--cases", type=Path, default=Path(".local/datasets/seven-datasets"))
    args = parser.parse_args()
    if bool(args.from_bundle) != bool(args.rescore):
        parser.error("Use --from-bundle and --rescore together for historical results.")
    if args.from_run and args.from_bundle:
        parser.error("Choose one result source.")
    manifest = read_csv(MANIFEST)
    methods = {row["method"]: row["name"] for row in manifest}
    output = OUTPUT
    if args.from_run:
        rows, pooled = from_run(args.from_run, args.cases, manifest)
        output = args.from_run / "export"
    elif args.from_bundle:
        rows = from_bundle(args.from_bundle, manifest, args.rescore)
        output = args.from_bundle / "historical-export"
    else:
        rows = read_csv(REPORT)
    data = validate(rows, methods)
    if args.from_run or args.from_bundle:
        output.mkdir(parents=True, exist_ok=True)
        if args.from_run:
            with (output / "pooled.csv").open("w", encoding="utf-8", newline="") as f:
                writer = csv.DictWriter(
                    f,
                    fieldnames=[
                        "method",
                        "attempted",
                        "eligible",
                        "match",
                        "no_match",
                        "timeout",
                        "all_timeout_no_graph",
                        "timed",
                        *(key for k in CUTS for key in (f"hits_at_{k}", f"percent_at_{k}")),
                        *(f"p{p:02}_ms" for p in PERCENTILES),
                    ],
                    lineterminator="\n",
                )
                writer.writeheader()
                writer.writerows(pooled)
        with (output / "summary.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            for group, datasets in GROUPS.items():
                for name in (group, *datasets):
                    writer.writerows(data[name, m] for m in order(data, group, methods))
    elif not BUNDLED:
        for report in ("results.md", "results.zh-CN.md"):
            update_tables(REPORT.parent / report, methods, data)
    for group in GROUPS:
        draw(group, methods, data, output, args.pdf)


if __name__ == "__main__":
    main()
