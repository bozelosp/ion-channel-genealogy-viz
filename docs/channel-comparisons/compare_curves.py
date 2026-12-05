"""Join exact source mappings to stored steady-state gate curves at matched voltages."""

import hashlib
import json
import subprocess
from collections import Counter

import numpy as np


def map_report(node, reports):
    original = node["original_model"]
    matches = set()
    for entry in original.get("ICG_entries") or []:
        info = entry.get("info") or {}
        if (entry.get("ratio") != 100 or info.get("levenshtein_ratio") != 100
                or info.get("modelDB_mod_ID") != original.get("unique_modelDB_mod_id")):
            continue
        parts = info.get("mod_filepath", "").split("/")
        for i, part in enumerate(parts[:-1]):
            if part.startswith("icg-channels-"):
                key = part.removeprefix("icg-channels-").casefold(), parts[i + 1]
                if key in reports:
                    matches.add(key)
    if len(matches) == 1:
        return reports[matches.pop()]
    return None


def curves(report):
    sections = {s["key"]: s["value"] for s in report["sections"]}
    gates = report["summary"].get("gates")
    if not isinstance(gates, dict) or not gates:
        return {}, {}
    grids, values = sections.get("RATE_VALS_V") or {}, sections.get("RATE_VALS_SS") or {}
    out = {}
    for k, data in values.items():
        names = [s for s in gates if k == s or k.startswith(s + "_")]
        if not names or not isinstance(data, list):
            continue
        state = max(names, key=len)
        grid = grids.get(k, grids.get(state))
        if not isinstance(grid, list) or len(grid) != len(data) or len(data) < 3:
            continue
        v = np.asarray(grid, dtype=float)
        if not np.all(np.isfinite(v)) or not np.all(np.diff(v) > 0):
            continue
        series = np.asarray(data, dtype=float)
        series[(series < 0) | (series > 1)] = np.nan
        out[k] = (v, series)
    return gates, out


def compare(left, right):
    if not left[0] or left[0] != right[0]:
        return None
    witness = None
    for k in sorted(left[1].keys() & right[1].keys()):
        v, a = left[1][k]
        v2, b = right[1][k]
        if not np.array_equal(v, v2):
            continue
        differences = np.abs(a - b)
        triple = np.lib.stride_tricks.sliding_window_view(differences, 3).min(axis=1)
        if not np.isfinite(triple).any():
            continue
        at = int(np.nanargmax(triple))
        value = float(triple[at])
        if witness is None or value > witness["min_difference"]:
            window = slice(at, at + 3)
            witness = {"series": k, "min_difference": value, "voltages": v[window].tolist(),
                       "left_values": a[window].tolist(), "right_values": b[window].tolist()}
    return witness


def report_band(rows):
    ordered = sorted(rows, key=lambda r: (-r["similarity"], *r["nodes"]))
    used = set()
    disjoint = []
    for r in ordered:
        if used.isdisjoint(r["accessions"]):
            used.update(r["accessions"])
            disjoint.append(r)
    counts = {}
    for channel in sorted({r["channel"] for r in ordered}):
        subset = [r for r in ordered if r["channel"] == channel]
        counts[channel] = {"pairs": len(subset), "flagged": sum(r["flag"] for r in subset)}
    return {"pairs": len(rows), "flagged": sum(r["flag"] for r in rows),
            "disjoint_pairs": len(disjoint), "disjoint_flagged": sum(r["flag"] for r in disjoint),
            "by_channel": counts, "disjoint_node_pairs": [r["nodes"] for r in disjoint],
            "example": next((r for r in ordered if r["flag"]), None), "edges": ordered}


def run(root):
    data = root / "public/data"
    graph = json.loads((data / "network_data.json").read_bytes())
    index = json.loads((data / "omnimodel-index.json").read_bytes())
    reports = {(r["channel"].casefold(), r["originalSlug"]): r for r in index}
    rev = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    listing = subprocess.check_output(["git", "-C", str(root), "ls-tree", "-r", rev, "--",
                                       "public/data/omnimodel-reports"], text=True)
    objects = {row.split("\t")[1]: row.split("\t")[0].split()[2] for row in listing.splitlines()}
    report_bytes = {}
    nodes = {}
    for node in graph["nodes"]:
        r = map_report(node, reports)
        if r:
            path = data / "omnimodel-reports" / r["channel"].casefold() / (r["routeSlug"] + ".json")
            relative = path.relative_to(root).as_posix()
            if relative not in report_bytes:
                raw = path.read_bytes()
                oid = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
                if oid != objects[relative]:
                    raise ValueError(f"Report bytes differ from selected Git revision: {relative}")
                document = json.loads(raw)
                if document["originalSlug"] != r["originalSlug"] or document["channel"] != r["channel"]:
                    raise ValueError("Report identity mismatch.")
                report_bytes[relative] = curves(document)
            nodes[node["id"]] = {"report": r["originalSlug"], "channel": r["channel"],
                                 "accession": str(node["original_model"]["modelDB_dir"]),
                                 "curves": report_bytes[relative]}
    bands = {"high": [], "comparison": []}
    considered = Counter()
    exclude = Counter()
    for edge in graph["links"]:
        weight = edge["weight"]
        if weight >= 95:
            band = "high"
        elif 80 <= weight < 90:
            band = "comparison"
        else:
            continue
        considered[band] += 1
        ids = sorted((edge["source"], edge["target"]))
        if any(i not in nodes for i in ids):
            exclude[band + "_unmapped"] += 1
            continue
        a, b = (nodes[i] for i in ids)
        if a["channel"] != b["channel"] or a["report"] == b["report"] or a["accession"] == b["accession"]:
            exclude[band + "_identity_or_class"] += 1
            continue
        witness = compare(a["curves"], b["curves"])
        if witness is None:
            exclude[band + "_incomparable_curves"] += 1
            continue
        bands[band].append({"nodes": ids, "accessions": [a["accession"], b["accession"]],
                            "reports": [a["report"], b["report"]], "channel": a["channel"],
                            "similarity": weight, "flag": witness["min_difference"] >= .20,
                            "witness": witness})
    checked = 0
    for curve in report_bytes.values():
        self_compare = compare(curve, curve)
        if self_compare is not None:
            assert self_compare["min_difference"] == 0
            checked += 1
    for band, rows in bands.items():
        pairs = {tuple(r["nodes"]) for r in rows}
        if len(pairs) != len(rows) or len(rows) + sum(v for k, v in exclude.items() if k.startswith(band)) != considered[band]:
            raise ValueError("Edge counts do not reconcile.")
    return {"graph_nodes": len(graph["nodes"]), "mapped_nodes": len(nodes), "reports_read": len(report_bytes),
            "self_checks": checked, "considered": dict(considered), "exclusions": dict(exclude),
            "bands": {name: report_band(rows) for name, rows in bands.items()}}


if __name__ == "__main__":
    from pathlib import Path
    print(json.dumps(run(Path(__file__).resolve().parents[2]), indent=2, allow_nan=False))
