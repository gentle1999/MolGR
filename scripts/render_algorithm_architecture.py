"""Render the publication architecture figure and its editable Draw.io source.

Run with a Python environment containing matplotlib:
    python scripts/render_algorithm_architecture.py

Coordinates are millimetres at the final 180 mm publication width. The shared
scene produces native SVG text, embedded-font PDF, 300 dpi PNG, and Draw.io.
Algorithm evidence: fallback/pipeline/reconstruct_{with,without}_metals.py and
fallback/utils/{no_metals/selection,metals/scoring}.py; C++ mirrors this flow.
"""

from __future__ import annotations

import argparse
import html
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path


os.environ.setdefault("MPLCONFIGDIR", "/tmp/molgr-matplotlib")
import matplotlib  # noqa: E402


matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import fontManager  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402


WIDTH, HEIGHT = 180, 171
INK = "#272727"
BLUE = "#0F4D92"
AMBER = "#865A08"
RED = "#A34342"
PALE_BLUE = "#EDF3FA"
PALE_AMBER = "#FFF2CF"
PALE_RED = "#FBEEEC"
GRAY = "#626262"
PALE_GRAY = "#F4F4F4"


class Scene:
    def __init__(self):
        self.items = []

    def text(self, key, x, y, label, size=8, color=INK, bold=False, align="center", mask=False):
        self.items.append(
            {
                "kind": "text",
                "id": key,
                "x": x,
                "y": y,
                "label": label,
                "size": size,
                "color": color,
                "bold": bold,
                "align": align,
                "mask": mask,
            }
        )

    def box(
        self,
        key,
        x,
        y,
        w,
        h,
        label="",
        fill="white",
        stroke=GRAY,
        size=8,
        diamond=False,
        line_colors=None,
    ):
        self.items.append(
            {
                "kind": "box",
                "id": key,
                "x": x,
                "y": y,
                "w": w,
                "h": h,
                "label": label,
                "fill": fill,
                "stroke": stroke,
                "size": size,
                "diamond": diamond,
                "line_colors": line_colors,
            }
        )

    def arrow(self, key, points, color=GRAY, dashed=False):
        self.items.append(
            {"kind": "arrow", "id": key, "points": points, "color": color, "dashed": dashed}
        )

    def panel(self, key, x, y, w, h, title, color):
        self.box(key, x, y, w, h, stroke="#CECECE")
        self.text(key + "_title", x + 3, y + 5, title, 9, color, True, "left")


DETAIL_SCALE = 0.62


def compact_detail_scene(offset):
    """Reduce spacing and box heights while retaining the original type sizes."""
    scene = make_detail_scene()
    for item in scene:
        item["id"] = "detail_" + item["id"]
        if item["kind"] == "arrow":
            item["points"] = [(x, offset + y * DETAIL_SCALE) for x, y in item["points"]]
        else:
            item["y"] = offset + item["y"] * DETAIL_SCALE
            if item["kind"] == "box":
                item["h"] *= DETAIL_SCALE
    return scene


def make_scene():
    """The established detail flow with a compact end-to-end row above it."""
    s = Scene()
    s.panel("overview", 2, 2, 176, 30.5, "a   End-to-end reconstruction", INK)
    s.box("input", 5, 10, 27, 13, "XYZ coordinates\nCharge Q\nMultiplicity M")
    s.box("metal", 37, 10, 31, 13, "Metal states\ns ≤ M − 1\nGroup by (q, r)")
    s.box("search", 73, 10, 32, 13, "Ligand search (b)\nPool valid ligands\nfor each target")
    s.box("selection", 110, 10, 29, 13, "Select one ligand\nper assignment\nRank assignments", PALE_GRAY, GRAY)
    s.box("output", 144, 10, 31, 13, "Reinsert metals\nfor the winner\nFinalize in RDKit")
    for i, (left, right) in enumerate([(32, 37), (68, 73), (105, 110), (139, 144)]):
        s.arrow(f"overview_flow_{i}", [(left, 16.5), (right, 16.5)])
    s.text("metal_budget", 154, 7, "s = total metal radicals", size=7.5, color=GRAY)
    s.arrow("bypass", [(18.5, 23), (18.5, 29), (89, 29), (89, 23)], GRAY)
    s.text("bypass_label", 52, 26, "Metal-free: use Q, M − 1", size=7.5, color=GRAY)
    s.arrow("standalone", [(95, 23), (95, 27.7), (121, 27.7)], GRAY)
    s.box("standalone_result", 121, 24.7, 51, 6, "Metal-free: best ligand → RDKit", PALE_GRAY, GRAY)
    s.items.extend(compact_detail_scene(offset=34))
    return s.items


def make_detail_scene():
    """Search control and resonance internals, including conditional recovery."""
    s = Scene()
    search, preparation, resonance = "b", "c", "d"
    s.panel("a", 2, 2, 85, 216, f"{search}   Search and recovery per ligand seed", INK)
    s.box(
        "prepare",
        9,
        12,
        65,
        15,
        f"Prepare ligand connectivity and labels\nUse ordinary and geometry seeds ({preparation})",
        PALE_AMBER,
        AMBER,
    )
    s.box(
        "layer",
        9,
        35,
        65,
        15,
        "Enumerate exact discrepancy layer d\nd = number of charge-separation actions",
    )
    s.box(
        "resonance",
        9,
        58,
        65,
        14,
        f"Search + normalize + validate ({resonance})\nOne session for this seed’s primary layers",
        PALE_BLUE,
        BLUE,
    )
    s.box("found", 14, 80, 55, 15, "Valid\ncandidates?", PALE_GRAY, GRAY, diamond=True)
    s.box("more", 14, 104, 55, 15, "More d\nlayers?", diamond=True)
    s.box(
        "deeper", 9, 128, 65, 14, "Try depth, then wider traversal if empty\nFresh session for each configured retry", PALE_RED, RED
    )
    s.box(
        "pi",
        9,
        151,
        65,
        14,
        f"T1: recover deformed π bonds\nSearch in a fresh session ({resonance})",
        PALE_RED,
        RED,
        line_colors=[INK, BLUE],
    )
    s.box(
        "cleavage",
        9,
        174,
        65,
        14,
        f"T2: try bond cleavage\nSearch in a fresh session ({resonance})",
        PALE_RED,
        RED,
        line_colors=[INK, BLUE],
    )
    s.box(
        "return",
        9,
        196,
        65,
        13,
        "Keep this seed’s first successful pool\nCollect results from every prepared seed",
        PALE_GRAY,
        GRAY,
    )
    for key, y0, y1 in [("prep_layer", 27, 35), ("layer_search", 50, 58), ("search_found", 72, 80)]:
        s.arrow(key, [(41.5, y0), (41.5, y1)])
    s.arrow("found_no", [(41.5, 95), (41.5, 104)])
    s.text("no1", 47, 99.5, "no", color=GRAY)
    s.arrow("more_no", [(41.5, 119), (41.5, 128)], RED)
    s.text("no2", 47, 123.5, "no", color=RED)
    s.arrow("next_layer", [(14, 111.5), (5.5, 111.5), (5.5, 42.5), (9, 42.5)], GRAY, True)
    s.text("next_label", 7, 95, "d + 1", size=7.5, color=GRAY, mask=True)
    s.arrow("found_yes", [(69, 87.5), (81, 87.5), (81, 202.5), (74, 202.5)], GRAY)
    s.text("yes1", 76, 83.5, "yes", color=GRAY)
    for key, y in [("deeper_valid", 135), ("pi_valid", 158), ("cleavage_valid", 181)]:
        s.arrow(key, [(74, y), (81, y)], GRAY)
        s.text(key + "_label", 78, y - 3.2, "valid", size=7.5, color=GRAY)
    for key, y0, y1 in [("deeper_empty", 142, 151), ("pi_empty", 165, 174)]:
        s.arrow(key, [(41.5, y0), (41.5, y1)], RED, True)
        s.text(key + "_label", 51, y0 + 4.5, "empty", size=7.5, color=RED)
    s.arrow("all_empty", [(41.5, 188), (41.5, 192), (5.5, 192), (5.5, 214), (13, 214)], RED, True)
    s.text("failed", 44, 214, "No candidates from this seed", size=7.5, color=RED)

    s.panel("b", 93, 2, 85, 74, f"{preparation}   Metal sites in ligand preparation", AMBER)
    s.box(
        "metal_sites",
        99,
        12,
        73,
        25,
        "Optional metal elements and coordinates\nIdentify visible coordination contacts\nPrefer nearer sites for tied anion placements",
        PALE_AMBER,
        AMBER,
    )
    s.box(
        "coordination_seeds",
        99,
        45,
        73,
        23,
        "Retain ordinary and supported ligand seeds\nUse the same ligand target (q, r)\nSearch each seed independently",
        PALE_AMBER,
        AMBER,
    )
    s.arrow("sites_to_seeds", [(135.5, 37), (135.5, 45)], AMBER)

    s.panel("c", 93, 82, 85, 136, f"{resonance}   Inside resonance processing", BLUE)
    steps = [
        ("walk", 92, 14, "Bounded one-electron moves\nalong conjugated bonds"),
        ("raw", 115, 11, "Deduplicate raw electronic states"),
        ("quench", 135, 15, "Quench active centers\nBond-order + charge cleanup"),
        ("processed", 159, 11, "Deduplicate processed states"),
        (
            "validate",
            179,
            16,
            "Validate q, r and local bond geometry\nResolve deferred electron centers",
        ),
        ("score", 204, 11, "Cache topology and UFF for selection"),
    ]
    for i, (key, y, h, label) in enumerate(steps):
        result = key == "score"
        s.box(
            key, 99, y, 73, h, label, PALE_GRAY if result else PALE_BLUE, GRAY if result else BLUE
        )
        if i:
            prev = steps[i - 1]
            s.arrow("r_" + key, [(135.5, prev[1] + prev[2]), (135.5, y)], BLUE)
    return s.items


def render(scene, output, height=HEIGHT):
    available = {font.name for font in fontManager.ttflist}
    family = next(name for name in ["Arial", "Helvetica", "DejaVu Sans"] if name in available)
    plt.rcParams.update(
        {
            "font.family": family,
            "font.size": 8,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "svg.hashsalt": "molgr-algorithm-architecture",
        }
    )
    fig = plt.figure(figsize=(WIDTH / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(height, 0))
    ax.set_axis_off()
    labels = []
    for item in scene:
        if item["kind"] == "arrow":
            points = item["points"]
            path = MplPath(points, [MplPath.MOVETO] + [MplPath.LINETO] * (len(points) - 1))
            ax.add_patch(
                FancyArrowPatch(
                    path=path,
                    arrowstyle="-|>",
                    mutation_scale=7,
                    linewidth=0.8,
                    color=item["color"],
                    linestyle=(0, (3, 2)) if item["dashed"] else "-",
                    zorder=2,
                )
            )
            continue
        if item["kind"] == "box":
            if item.get("diamond"):
                x, y, w, h = (item[k] for k in ("x", "y", "w", "h"))
                patch = Polygon(
                    [(x, y + h / 2), (x + w / 2, y), (x + w, y + h / 2), (x + w / 2, y + h)],
                    closed=True,
                    linewidth=0.7,
                    facecolor=item["fill"],
                    edgecolor=item["stroke"],
                    zorder=1,
                )
            else:
                patch = FancyBboxPatch(
                    (item["x"], item["y"]),
                    item["w"],
                    item["h"],
                    boxstyle="round,pad=0,rounding_size=0.8",
                    linewidth=0.7,
                    facecolor=item["fill"],
                    edgecolor=item["stroke"],
                    zorder=1,
                )
            ax.add_patch(patch)
            x, y = item["x"] + item["w"] / 2, item["y"] + item["h"] / 2
        else:
            x, y = item["x"], item["y"]
        if item["label"]:
            is_card = item["kind"] == "box" and not item.get("diamond")
            lines = item["label"].split("\n") if is_card else [item["label"]]
            leading = item["size"] * 25.4 / 72 * 1.45
            if any("$" in line for line in lines):
                leading = max(leading, 5.5)
            for index, line in enumerate(lines):
                label = ax.text(
                    x,
                    y + (index - (len(lines) - 1) / 2) * leading,
                    line,
                    fontsize=item["size"],
                    color=item["line_colors"][index]
                    if is_card and item.get("line_colors")
                    else item.get("color", INK),
                    ha=item.get("align", "center"),
                    va="center",
                    fontweight="bold"
                    if item.get("bold") or (is_card and len(lines) > 1 and index == 0)
                    else "normal",
                    linespacing=1.45,
                    zorder=3,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5}
                    if item.get("mask")
                    else None,
                )
                labels.append((item, label))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for item, label in labels:
        bounds = label.get_window_extent(renderer).transformed(ax.transData.inverted())
        if item["kind"] == "box":
            assert bounds.width < item["w"] - 1, f"Text too wide: {item['id']}"
            assert abs(bounds.height) < item["h"] - 1, f"Text too tall: {item['id']}"
            assert min(bounds.y0, bounds.y1) >= item["y"] + 0.15, item["id"]
            assert max(bounds.y0, bounds.y1) <= item["y"] + item["h"] - 0.15, item["id"]
        assert bounds.x0 >= 0 and bounds.x1 <= WIDTH, item["id"]
        assert min(bounds.y0, bounds.y1) >= 0 and max(bounds.y0, bounds.y1) <= height, item["id"]
    for suffix in ("svg", "pdf", "png"):
        fig.savefig(output.with_suffix("." + suffix), dpi=300, facecolor="white")
    svg_path = output.with_suffix(".svg")
    svg_path.write_text(
        "\n".join(line.rstrip() for line in svg_path.read_text().splitlines()) + "\n"
    )
    plt.close(fig)


def drawio(scene, output, height=HEIGHT):
    """Serialize the same geometry as editable shapes, plain text and edges."""
    scale = 96 / 25.4
    root = ET.Element("mxfile", host="MolGR publication renderer")
    diagram = ET.SubElement(root, "diagram", id="molgr-framework", name="Architecture")
    model = ET.SubElement(
        diagram,
        "mxGraphModel",
        grid="1",
        gridSize="10",
        math="1",
        page="1",
        pageWidth=str(round(WIDTH * scale)),
        pageHeight=str(round(height * scale)),
    )
    cells = ET.SubElement(model, "root")
    ET.SubElement(cells, "mxCell", id="0")
    ET.SubElement(cells, "mxCell", id="1", parent="0")
    for item in scene:
        cell = ET.SubElement(cells, "mxCell", id=item["id"], parent="1")
        if item["kind"] == "arrow":
            cell.set("edge", "1")
            cell.set(
                "style",
                f"edgeStyle=none;rounded=0;endArrow=block;endFill=1;"
                f"strokeWidth=1;strokeColor={item['color']};"
                f"dashed={int(item['dashed'])};",
            )
            geometry = ET.SubElement(cell, "mxGeometry", relative="1", **{"as": "geometry"})
            points = item["points"]
            for p, role in [(points[0], "sourcePoint"), (points[-1], "targetPoint")]:
                ET.SubElement(
                    geometry, "mxPoint", x=str(p[0] * scale), y=str(p[1] * scale), **{"as": role}
                )
            if len(points) > 2:
                middle = ET.SubElement(geometry, "Array", **{"as": "points"})
                for x, y in points[1:-1]:
                    ET.SubElement(middle, "mxPoint", x=str(x * scale), y=str(y * scale))
            continue
        cell.set("vertex", "1")
        # Draw.io uses MathJax delimiters; the publication exports use Mathtext.
        label = html.escape(item["label"])
        label = re.sub(r"\$(.+?)\$", lambda match: r"\(" + match[1] + r"\)", label)
        lines = label.split("\n")
        if item["kind"] == "box" and len(lines) > 1 and not item.get("diamond"):
            lines[0] = "<b>" + lines[0] + "</b>"
        if item.get("line_colors"):
            lines = [
                f'<span style="color:{color}">{line}</span>'
                for line, color in zip(lines, item["line_colors"], strict=True)
            ]
        cell.set("value", "<div>" + "</div><div>".join(lines) + "</div>")
        style = (
            f"html=1;whiteSpace=wrap;fontFamily=DejaVu Sans;fontSize={item['size'] * 4 / 3};"
            "verticalAlign=middle;spacing=0;"
        )
        if item["kind"] == "box":
            x, y, w, h = (item[k] for k in ("x", "y", "w", "h"))
            style += f"rounded=1;arcSize=8;fillColor={item['fill']};strokeColor={item['stroke']};"
            if item.get("diamond"):
                style += "shape=rhombus;rounded=0;"
        else:
            w, h = (WIDTH - item["x"] if item.get("align") == "left" else 85), 8
            x = item["x"] if item.get("align") == "left" else item["x"] - w / 2
            y = item["y"] - h / 2
            style += "text;fillColor=none;strokeColor=none;"
        style += (
            f"fontColor={item.get('color', INK)};align={item.get('align', 'center')};"
            f"fontStyle={int(item.get('bold', False))};"
        )
        cell.set("style", style)
        ET.SubElement(
            cell,
            "mxGeometry",
            x=str(x * scale),
            y=str(y * scale),
            width=str(w * scale),
            height=str(h * scale),
            **{"as": "geometry"},
        )
    ET.indent(root, space="  ")
    ET.ElementTree(root).write(
        output.with_suffix(".drawio"), encoding="utf-8", xml_declaration=True
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "docs/architecture/ALGORITHM_ARCHITECTURE",
    )
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scene = make_scene()
    render(scene, args.output)
    drawio(scene, args.output)
    print(f"Rendered SVG, PDF, PNG and Draw.io: {args.output}")


if __name__ == "__main__":
    main()
