"""Stage verified, private workflow inputs in a new directory outside this repository.

Only the repository supplies executable Python. This script never executes an
archive member or extracts a directory tree. Use a trusted local author archive.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
WORKFLOWS = ROOT / "workflows"
LIMIT = 64 * 1024 * 1024  # maximum bytes for a single compressed container or input


def read_member(archive, name):
    if archive.getinfo(name).file_size > LIMIT:
        raise ValueError(f"Oversized member {name}")
    return archive.read(name)


def safe_write(destination, name, payload):
    path = (destination / name).resolve()
    if not path.is_relative_to(destination):
        raise ValueError(f"Invalid workflow path {name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(payload)


def stage(archive, destination):
    destination = destination.resolve()
    if destination.is_relative_to(ROOT) or ROOT.is_relative_to(destination):
        raise ValueError("Choose a new private directory separate from the code checkout.")
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise ValueError("The output directory must be empty or absent.")
    specs = json.loads((ROOT / "input_manifest.json").read_text(encoding="utf-8"))
    verified = {}
    with ZipFile(archive) as bundle:
        for package, entries in specs.items():
            if package == ".":
                member_zip = bundle
            else:
                member_zip = ZipFile(io.BytesIO(read_member(bundle, package)))
            try:
                for member, target, digest in entries:
                    data = read_member(member_zip, member)
                    if hashlib.sha256(data).hexdigest() != digest:
                        raise ValueError(f"Input checksum mismatch for {member}")
                    if target in verified or target.endswith((".py", ".pyc", ".pyd")):
                        raise ValueError(f"Invalid manifest target {target}")
                    verified[target] = data
            finally:
                if member_zip is not bundle:
                    member_zip.close()
    destination.mkdir(parents=True, exist_ok=True)
    for target, data in verified.items():
        safe_write(destination, target, data)
    scripts = sorted(WORKFLOWS.rglob("*.py"))
    for script in scripts:
        safe_write(destination, script.relative_to(WORKFLOWS), script.read_bytes())
    for filename in ("resolution.py", "matched_bounds.py"):
        safe_write(destination, "figures/" + filename, (ROOT / filename).read_bytes())
    from workflows.figures.current_panels import update_metadata
    update_metadata(destination / "figures")
    print(f"Staged {len(verified)} private inputs and {len(scripts) + 2} scripts in {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    stage(args.archive, args.destination)
