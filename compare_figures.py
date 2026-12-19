"""Check the order and bytes of rendered PNGs against the local Word files.

Use a DOCX saved before any editor recompresses its images. A difference
is a rendering or file discrepancy, not necessarily a numerical error.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import posixpath
from xml.etree import ElementTree
from zipfile import ZipFile


def article_images(doc):
    with ZipFile(doc) as archive:
        root = ElementTree.fromstring(archive.read("word/document.xml"))
        rels = ElementTree.fromstring(archive.read("word/_rels/document.xml.rels"))
        targets = {r.get("Id"): r.get("Target") for r in rels
                   if r.get("Type", "").endswith("/image") and not r.get("TargetMode")}
        for ref in root.findall(".//{*}blip"):
            key = ref.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed")
            path = posixpath.normpath(posixpath.join('word', targets[key])).lstrip("/")
            yield sha256(archive.read(path)).hexdigest()


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--docs", required=True, type=Path, help="Folder with the two Word documents")
    ap.add_argument("--figures", required=True, type=Path, help="Rendered PNG folder")
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--supplementary", action="store_true", help="Require all eight supplementary PNGs")
    modes.add_argument("--all", action="store_true", help="Require six main and eight supplementary PNGs")
    args = ap.parse_args()
    checks = []
    for doc, prefix, n in (("Manuscript.docx", "", 6), ("Supplementary Figures.docx", "S", 8)):
        paths = [args.figures / f"Figure_{prefix}{i}.png" for i in range(1, n+1)]
        if args.supplementary and not prefix:
            continue
        if not (args.all or args.supplementary) and not any(f.is_file() for f in paths):
            continue
        images = list(article_images(args.docs / doc))
        if len(images) != n:
            ap.error(f"Expected {n} embedded figures in {doc}, found {len(images)}")
        for file, digest in zip(paths, images):
            if not file.is_file():
                if args.all or args.supplementary:
                    ap.error(f"Missing {file.name}")
                continue
            ok = sha256(file.read_bytes()).hexdigest() == digest
            checks.append(ok)
            print(file.name, "matched" if ok else "different")
    if not checks or not all(checks):
        ap.error("No matching set. Check the document version, fonts, input files and environment.")
    print(f"Verified {len(checks)} PNGs against the embedded files.")


if __name__ == "__main__":
    main()
