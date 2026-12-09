#!/usr/bin/env python3
"""Verify manifest-listed files and Python syntax without running analyses.

Standard library only. This command reads files, checks byte lengths and hashes,
and parses Python source with ast.parse. It does not import project modules,
execute analysis code, create caches, write results, or access the network.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
REQUIRED_COLUMNS = {
    "path", "bytes", "sha256", "git_blob_sha", "status", "source", "notes"
}
LEGACY_SYNTAX_EXCLUSIONS = frozenset({"g4_and_palindromes_triplexes.py"})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=REPOSITORY_ROOT / "manifests" / "file_manifest.tsv",
        help="Manifest TSV; an explicit relative path is relative to the current directory.",
    )
    args = parser.parse_args()
    report = {
        "verified_files": 0,
        "syntax_checked": 0,
        "known_legacy_syntax_exclusions": [],
        "errors": [],
    }

    def error(path: str, check: str, message: str) -> None:
        report["errors"].append({"path": path, "check": check, "message": message})

    try:
        with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            headers = reader.fieldnames or []
            missing = REQUIRED_COLUMNS - set(headers)
            if missing:
                raise ValueError("Missing manifest columns: " + ", ".join(sorted(missing)))
            if len(headers) != len(set(headers)):
                raise ValueError("Duplicate manifest column names")
            rows = list(reader)
    except (OSError, UnicodeError, csv.Error, ValueError) as exc:
        error(str(args.manifest), "manifest", str(exc))
        print(json.dumps(report, indent=2))
        return 1

    seen = set()
    for row_number, row in enumerate(rows, start=2):
        relative = row.get("path") or ""
        if None in row or any(row.get(name) is None for name in REQUIRED_COLUMNS):
            error(relative or f"row {row_number}", "manifest", "Malformed TSV row")
            continue
        if relative in seen:
            error(relative, "manifest", "Duplicate file path")
            continue
        seen.add(relative)
        pure = PurePosixPath(relative)
        if (
            not relative
            or pure.is_absolute()
            or ".." in pure.parts
            or "\\" in relative
            or str(pure) != relative
        ):
            error(relative, "path", "Expected a normalised repository-relative POSIX path")
            continue
        path = REPOSITORY_ROOT.joinpath(*pure.parts)
        try:
            resolved = path.resolve(strict=True)
            if not resolved.is_relative_to(REPOSITORY_ROOT):
                raise ValueError("Path resolves outside the repository")
            if not resolved.is_file():
                raise ValueError("Manifest path is not a regular file")
            expected_size = int(row["bytes"])
            if expected_size < 0:
                raise ValueError("Expected byte length cannot be negative")
            expected_sha256 = row["sha256"].lower()
            expected_blob = row["git_blob_sha"].lower()
            if not re.fullmatch(r"[0-9a-f]{64}", expected_sha256):
                raise ValueError("Invalid SHA-256 field")
            if not re.fullmatch(r"[0-9a-f]{40}", expected_blob):
                raise ValueError("Invalid Git blob SHA-1 field")

            size = resolved.stat().st_size
            sha256 = hashlib.sha256()
            blob = hashlib.sha1(usedforsecurity=False)
            blob.update(f"blob {size}\0".encode("ascii"))
            read_size = 0
            with resolved.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    read_size += len(chunk)
                    sha256.update(chunk)
                    blob.update(chunk)
            file_errors = []
            if read_size != size:
                file_errors.append("File size changed while reading")
            if read_size != expected_size:
                file_errors.append(f"Byte length: expected {expected_size}, found {read_size}")
            if sha256.hexdigest() != expected_sha256:
                file_errors.append("SHA-256 mismatch")
            if blob.hexdigest() != expected_blob:
                file_errors.append("Git blob SHA-1 mismatch")
            if file_errors:
                error(relative, "integrity", "; ".join(file_errors))
            else:
                report["verified_files"] += 1

            if pure.suffix == ".py":
                if relative in LEGACY_SYNTAX_EXCLUSIONS:
                    report["known_legacy_syntax_exclusions"].append(relative)
                else:
                    report["syntax_checked"] += 1
                    try:
                        ast.parse(resolved.read_bytes(), filename=relative)
                    except (SyntaxError, ValueError, UnicodeError) as exc:
                        line = getattr(exc, "lineno", None)
                        message = getattr(exc, "msg", str(exc))
                        error(relative, "python_syntax", f"Line {line}: {message}" if line else message)
        except (OSError, ValueError) as exc:
            error(relative, "file", str(exc))

    report["known_legacy_syntax_exclusions"].sort()
    print(json.dumps(report, indent=2))
    return 1 if report["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
