"""Recompile two published mechanisms and check all saved voltage-clamp peaks."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent


def single_clamp(h, case):
    section = h.Section(name="clamp_cell")
    section.L = section.diam = 20
    section.cm, section.nseg = 1, 1
    section.insert("na3")
    seg = section(.5)
    seg.ena = 55
    mechanism = seg.na3
    if case["mode"] == "default":
        assert mechanism.sh == case["inactivation"] == case["activation"]
    elif case["model"] == "split":
        mechanism.shm = case["activation"]
        mechanism.sh = case["inactivation"]
    else:
        assert case["activation"] == case["inactivation"]
        mechanism.sh = case["inactivation"]
    hold, command, dt = case["hold"], case["command"], case["timestep"]
    clamp = h.SEClamp(seg)
    clamp.rs = .000001
    clamp.dur1, clamp.amp1 = 20, hold
    if case["duration"] > 0:
        clamp.dur2, clamp.amp2 = case["duration"], case["conditioning"]
        clamp.dur3, clamp.amp3 = 8, command
    else:
        clamp.dur2, clamp.amp2 = 8, command
    h.CVode().active(0)
    h.celsius, h.dt, h.secondorder = 37, dt, 0
    h.finitialize(hold)
    assert seg.ena == 55 and mechanism.gbar == .01 and mechanism.ar == 1
    for _ in range(round((20 + case["duration"]) / dt)):
        h.fadvance()
    peak = 0 if case["panel"] == "voltage_step" else mechanism.gbar * mechanism.m**3 * mechanism.h * mechanism.s * (55 - command)
    peak_ms = 0.
    for i in range(1, round(5 / dt) + 1):
        h.fadvance()
        h.fcurrent()
        if -seg.ina > peak:
            peak, peak_ms = -seg.ina, i * dt
    h.delete_section(sec=section)
    return peak, peak_ms


def check_conditions(path, cases):
    import neuron
    from neuron import h
    assert neuron.__version__ == "9.0.2"
    h.nrn_load_dll(str(path))
    errors = []
    for case in cases:
        peak, time = single_clamp(h, case)
        assert math.isclose(peak, case["peak_mA_cm2"], rel_tol=1e-10)
        assert math.isclose(time, case["peak_ms"], abs_tol=1e-10)
        errors.append(abs(peak - case["peak_mA_cm2"]))
    return {"conditions": len(cases), "largest_peak_error_mA_cm2": max(errors)}


def compile_and_check(study, local_sources):
    compiler = shutil.which("nrnivmodl")
    if not compiler:
        raise SystemExit("Install NEURON 9.0.2 with nrnivmodl on PATH.")
    with tempfile.TemporaryDirectory(prefix="sodium-clamps-") as work:
        for accession, source in study["sources"].items():
            if local_sources:
                raw = (local_sources / accession / "na3n.mod").read_bytes()
            else:
                url = source["modeldb_url"].replace("github.com/", "raw.githubusercontent.com/").replace("/blob/", "/")
                with urlopen(url, timeout=30) as response:
                    raw = response.read()
            assert hashlib.sha256(raw).hexdigest() == source["sha256"]
            for model in ("original", "split"):
                cases = [c for c in study["cases"] if c["mechanism"] == accession and c["model"] == model]
                if not cases:
                    continue
                folder = Path(work) / (accession + "-" + model)
                folder.mkdir()
                code = raw.decode()
                if model == "split":
                    for before, after in study["split_gate_edits"]:
                        assert code.count(before) == 1
                        code = code.replace(before, after)
                (folder / "na3n.mod").write_text(code)
                built = subprocess.run([compiler], cwd=folder, capture_output=True, text=True)
                if built.returncode:
                    raise RuntimeError(built.stdout + built.stderr)
                library = next(p for p in folder.rglob("libnrnmech.*") if p.suffix in (".dylib", ".so"))
                checked = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--library", str(library)],
                                         cwd=work, input=json.dumps(cases), capture_output=True, text=True)
                if checked.returncode:
                    raise RuntimeError(checked.stdout + checked.stderr)
                print(accession, model, checked.stdout.strip())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="Local sources arranged as ACCESSION/na3n.mod.")
    parser.add_argument("--library", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.library:
        print(json.dumps(check_conditions(args.library, json.load(sys.stdin))))
    else:
        compile_and_check(json.loads((HERE / "voltage-clamp.json").read_bytes()), args.sources)
