"""Render the final layouts using an external workbook and optional author inputs.

The six main layouts use the approved vector masters. S7 requires the paired
cluster audit. All other supplementary plots use the workbook alone.
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys

from openpyxl import load_workbook
from table_sections import read_section


HERE = Path(__file__).resolve().parent
MODULES = HERE / "v49_figures"
PLOTS = ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8")


def run(script, *args, env):
    subprocess.run([sys.executable, "-X", "utf8", "-B", str(script), *map(str, args)],
                   check=True, env=env)


def extract(wb, dest, needed):
    if "S1" in needed or "S2" in needed:
        from prep_sensitivity import prepare
        prepare(wb, dest)
    if "S6" in needed:
        heads, rows = read_section(wb, "S5C")
        rows = [r for r in rows if r[1] in ("AUCell", "scGate")]
        if len(rows) != 158:
            raise ValueError("Expected two marker workflows and 79 type records each")
        write_csv(dest / "SourceData_FigS6_types.csv", heads, rows, 12)
    if "S8" in needed:
        for key, suffix, n in [("S7L", "summary", 10), ("S7M", "counts", 8)]:
            heads, rows = read_section(wb, key)
            rows = [r for r in rows if r[1] in ("Vote", "Individual")
                    and r[0] != "IFNB monocytes" and (key == "S7M" or r[2] == "None")]
            write_csv(dest / f"SourceData_FigS8_{suffix}.csv", heads, rows, n)


def write_csv(file, heads, rows, n):
    with file.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream)
        writer.writerow(heads[:n])
        writer.writerows(row[:n] for row in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--book", type=Path, help="Supplementary Tables.xlsx")
    p.add_argument("--out", type=Path, required=True, help="New private directory outside the repository")
    p.add_argument("--masters", type=Path, help="Original main vector masters for the final layout pass")
    opt = p.add_mutually_exclusive_group()
    opt.add_argument("--staged", type=Path, help="Directory created by stage_archive.py, for S7")
    opt.add_argument("--clusters", type=Path, help="Paired 88-cluster audit CSV, for S7")
    p.add_argument("--only", nargs="+", choices=PLOTS, help="Limit supplementary figures")
    args = p.parse_args()
    if not __debug__:
        p.error("Run without the optimisation flag so assertions remain enabled")
    if not args.book and not args.masters:
        p.error("Specify --book, --masters or both")
    if (args.only or args.clusters or args.staged) and not args.book:
        p.error("Supplementary plots need --book")
    out = args.out.resolve()
    if out.is_relative_to(HERE) or (out.exists() and (not out.is_dir() or any(out.iterdir()))):
        p.error("Use an empty or new output directory outside the code tree")
    if args.book and not args.book.is_file():
        p.error("Workbook not found")
    if args.only and "S7" in args.only and not (args.clusters or args.staged):
        p.error("S7 requires --staged or --clusters")
    env = dict(os.environ, V49_PLOT_DIR=str(out), MPLBACKEND="Agg")
    if args.masters:
        names = [f"Figure_{i}.pdf" for i in range(1, 7)] + ["Figure_1.svg", "Figure_1.vsdx"]
        absent = [name for name in names if not (args.masters / name).is_file()]
        if absent:
            p.error("Missing master files " + ", ".join(absent))
        env["V49_MASTERS"] = str(args.masters.resolve())
    for folder in ["source_data", "figures", "metadata", "qa", "preview"]:
        (out / folder).mkdir(parents=True, exist_ok=True)
    expected = []
    if args.masters:
        for script in ("layout_one.py", "layout_main.py"):
            run(MODULES / script, env=env)
        expected += [str(n) for n in range(1, 7)]
    if args.book:
        wanted = list(dict.fromkeys(args.only or PLOTS))
        if "S7" in wanted and not (args.clusters or args.staged):
            wanted.remove("S7")
            print("Skipping S7. Marker ranks require --staged or --clusters.")
        src = out / "source_data"
        wb = load_workbook(args.book, read_only=True, data_only=True)
        try:
            extract(wb, src, wanted)
        finally:
            wb.close()
        legacy = [k for k in wanted if k in ("S3", "S4", "S5", "S6", "S7", "S8")]
        if legacy:
            parts = ["--source-only", "--book", args.book.resolve(), "--out", src, "--only", *legacy]
            if args.staged:
                parts.extend(["--staged", args.staged.resolve()])
            if args.clusters:
                parts.extend(["--clusters", args.clusters.resolve()])
            run(HERE / "supplement.py", *parts, env=env)
        for group in ("12", "36", "4", "5", "78"):
            selected = [k for k in group if "S"+k in wanted]
            if selected:
                run(MODULES / f"s{group}.py", *selected, env=env)
        expected += wanted
    for key in expected:
        for ext in ("png", "pdf"):
            if not (out / "figures" / f"Figure_{key}.{ext}").is_file():
                raise FileNotFoundError(f"Missing output for {key}.{ext}")
    print("Rendered " + ", ".join(expected) + " in " + str(out / "figures"))


if __name__ == "__main__":
    main()
