"""Run every brep-bench case and compare the outcomes with those of another platform.

    python -I tools/platform_test.py <runner> --write outcomes.json      (make a reference)
    python -I tools/platform_test.py <runner> --compare outcomes.json    (and report deviations)
    --filter REGEX: only the cases whose name matches (e.g. a subset under sanitizers)

Two runs per case, like the harness: with STL ("measurement") and with STL + STEP ("step"). Stored is the
JSON answer without "seconds", plus a SHA-256 of the STL and STEP file. Equal hashes = bit for bit the same
output. The recipes come from --cases (a directory with <category>/<case>.json, as in the public repository) or
else from the banks (cases.py).

Measures (volume, area, centroid, inertia) must agree within --tolerance, a mesh measurement
(mesh_measurement) within --tolerance-mesh. Error estimates (*_error, mesh_delta) and the number of mesh
triangles depend on adaptive choices and may vary; they are only reported. The kernel's own libm makes the
platforms agree bit for bit; the tolerances cover a platform whose output still differs.

Exit 0: same verdicts and reasons, measures within the tolerance. Otherwise 1.
"""
import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


ESTIMATE = re.compile(r"_error|mesh_delta|^faces")


def sha(path):
    if not path.exists():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_case(runner, recipes, case, work):
    out = {}
    for kind in ("measurement", "step"):
        stl, step = work / (case.replace("/", "_") + ".stl"), work / (case.replace("/", "_") + ".step")
        for p in (stl, step):
            p.unlink(missing_ok=True)
        args = [runner, case, str(stl)] + ([str(step)] if kind == "step" else [])
        env = dict(os.environ, WKERN_RECIPES=str(recipes))
        try:
            r = subprocess.run(args, capture_output=True, encoding="utf-8", timeout=600, env=env)
            lines = [x for x in r.stdout.splitlines() if x.strip()]
            answer = json.loads(lines[-1]) if lines else {"status": "no output", "code": r.returncode}
        except subprocess.TimeoutExpired:
            answer = {"status": "timed out"}
        answer.pop("seconds", None)
        answer["stl_sha"] = sha(stl) if kind == "measurement" else None
        answer["step_sha"] = sha(step) if kind == "step" else None
        out[kind] = answer
        for p in (stl, step):
            p.unlink(missing_ok=True)
    return case, out


def run_all(runner, jobs, filter=None, recipes=None):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "work"
        work.mkdir()
        if recipes is None:
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            import cases
            recipes = Path(tmp) / "cases"
            cases.main(recipes)
        names = sorted(p.relative_to(recipes).with_suffix("").as_posix() for p in recipes.rglob("*.json"))
        if filter:
            names = [n for n in names if re.search(filter, n)]
        with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
            return dict(pool.map(lambda g: run_case(runner, recipes, g, work), names))


def numbers(a, b, path=""):
    """All triples (path, x, y) of numbers that differ; None when the structure differs."""
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or a is None:
        return [] if a == b else None
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return [] if a == b else [(path, a, b)]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            d = numbers(x, y, f"{path}[{i}]")
            if d is None:
                return None
            out += d
        return out
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        out = []
        for k in a:
            if k.endswith("_sha"):
                continue
            d = numbers(a[k], b[k], f"{path}.{k}")
            if d is None:
                return None
            out += d
        return out
    return None


def relative(x, y):
    if not (math.isfinite(x) and math.isfinite(y)):
        return math.inf
    return abs(x - y) / max(abs(x), abs(y), 1e-300)


def refused(x):
    """Every sub-run (measurement, STEP) of the case refuses."""
    return bool(x) and all(isinstance(v, dict) and v.get("status") == "refused" for v in x.values())


def reason(x):
    return " | ".join(str(v.get("reason", "")) for v in x.values())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runner", help="the runner, or an outcomes file of an earlier run")
    ap.add_argument("--write", help="write the outcomes as a new reference")
    ap.add_argument("--compare", help="reference outcomes to compare with")
    ap.add_argument("--out", help="also write this run's outcomes (with --compare)")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--tolerance", type=float, default=1e-9)
    ap.add_argument("--tolerance-mesh", type=float, default=1e-6, dest="tolerance_mesh")
    ap.add_argument("--filter", help="regular expression: only the matching cases")
    ap.add_argument("--cases", type=lambda p: Path(p).resolve(), help="directory with the recipes; default: from the banks")
    a = ap.parse_args()
    runner = str(Path(a.runner).resolve())
    if runner.endswith(".json"):
        outcomes = json.load(open(runner, encoding="utf-8"))
    else:
        outcomes = run_all(runner, a.jobs, a.filter, a.cases)

    def save(path):
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("{\n" + ",\n".join(json.dumps(k) + ": " + json.dumps(outcomes[k], sort_keys=True)
                                       for k in sorted(outcomes)) + "\n}\n")

    if a.write:
        save(a.write)
        print(len(outcomes), "cases written to", a.write)
        return 0
    if a.out:
        save(a.out)
    ref = json.load(open(a.compare, encoding="utf-8"))
    if a.filter:
        ref = {k: v for k, v in ref.items() if re.search(a.filter, k)}
    byte_equal = number_equal = 0
    small, error, refusals = [], [], []
    largest = {}  # field -> (relative difference, case)
    for case in sorted(set(ref) | set(outcomes)):
        x, y = ref.get(case), outcomes.get(case)
        if x is None or y is None:
            error.append(f"{case}: only in {'the reference' if y is None else 'this run'}")
            continue
        if x == y:
            byte_equal += 1
            continue
        if refused(x) and refused(y):
            # A refusal is a refusal; the reason may differ per platform (another computation path): report it.
            refusals.append(f"{case}: {reason(x)[:90]} <-> {reason(y)[:90]}")
            continue
        d = numbers(x, y)
        if d is None:
            error.append(f"{case}: different answer {json.dumps(x)[:200]} <-> {json.dumps(y)[:200]}")
        elif not d:
            number_equal += 1  # same numbers, other bytes in STL/STEP
        else:
            mesh = any(v.get("mesh_measurement") for v in x.values())
            tol = a.tolerance_mesh if mesh else a.tolerance
            size = (0.0, "")
            for path, p, q in d:
                field = re.sub(r"\[\d+\]", "", path.split(".", 2)[-1])
                r = relative(p, q)
                if r > largest.get(field, (-1, ""))[0]:
                    largest[field] = (r, case)
                if not ESTIMATE.search(field) and r > size[0]:
                    size = (r, field)
            line = f"{case}: {len(d)} numbers, largest difference in a measure {size[0]:.3g} ({size[1] or '-'})"
            (small if size[0] <= tol else error).append(line)
    total = len(set(ref) | set(outcomes))
    lines = [f"{total} cases: {byte_equal} bit for bit equal, {number_equal} same numbers but other bytes,",
             f"{len(small)} with measures within the tolerance ({a.tolerance:g}, mesh {a.tolerance_mesh:g}), {len(error)} deviating."]
    if refusals:
        lines += ["", f"{len(refusals)} refused on both sides with another reason:"] + ["  " + w for w in refusals]
    if largest:
        lines += ["", "Largest relative difference per field (estimates may vary):"]
        lines += [f"  {v:20s} {r:.2e}  {g}{'  (estimate)' if ESTIMATE.search(v) else ''}"
                   for v, (r, g) in sorted(largest.items(), key=lambda t: -t[1][0])]
    lines += ["", "Small differences:"] + small[:40] if small else []
    lines += ["", "Deviating:"] + error[:40] if error else []
    text = "\n".join(lines)
    print(text)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as f:
            f.write("```\n" + text + "\n```\n")
    return 1 if error else 0


if __name__ == "__main__":
    sys.exit(main())
