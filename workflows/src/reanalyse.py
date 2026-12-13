"""Recompute the archived quantitative comparisons locally. No document templates except table layout."""
import csv
import subprocess
import sys
from pathlib import Path
from statistics import mean

from tables import build

ROOT = Path(__file__).resolve().parents[1]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream))


def compare_saved(checks):
    for source in sorted((ROOT / "diagnostics").glob("*.csv")):
        if source.name.startswith("01_"):
            # Original implementation hashes require BENCHMARK_ROOT.
            continue
        observed = read_csv(checks / source.name)
        reference = read_csv(source)
        if source.name == "05_Fig3_expression.csv" and len(observed) < len(reference):
            # Only the RNA-matched subset is available from the portable inputs.
            reference = [reference[0]] + [r for r in reference[1:] if r[0] == "RNA_627"]
        assert observed == reference, source.name


def check_partner_contrasts(checks):
    pairs = read_csv(checks / "08_Fig6a_pair_ARI.csv")[1:]
    methods = "ACTINN CellTypist scANVI scSorter AUCell scGate AICellType GPTCelltype".split()
    ari = {(s, a, b): float(value) for s, a, b, value, *_ in pairs}
    ari.update({(s, b, a): x for (s, a, b), x in list(ari.items())})
    contrasts = []
    for i, a in enumerate(methods):
        for s in sorted({r[0] for r in pairs}):
            across = [ari[s, a, b] for j, b in enumerate(methods) if i // 2 != j // 2]
            contrasts.append(ari[s, a, methods[i ^ 1]] - mean(across))
    assert [sum(x > 0 for x in contrasts), sum(x < 0 for x in contrasts),
            sum(x == 0 for x in contrasts)] == [49, 11, 4]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions before running the checks.")
    target = ROOT / "output"
    target.mkdir(exist_ok=True)
    build(target / "Supplementary Tables.xlsx", ROOT)
    for name in ("verify_results.py", "resolution.py", "verify_narrative.py"):
        subprocess.run([sys.executable, "-B", str(ROOT / "src" / name), str(target)], check=True)
    compare_saved(ROOT / "checks")
    check_partner_contrasts(ROOT / "checks")
    print("Validated the numerical comparisons against the archived summaries.")
