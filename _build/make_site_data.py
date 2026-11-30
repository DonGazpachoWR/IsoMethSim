"""
make_site_data.py

Build the data file of the IsoMethSim website from a checkout of the
package: version (DESCRIPTION), release notes (NEWS.md) and validation
tables (dev/results). The output is a JavaScript file that assigns one
object to window.SITE_DATA, so that the page also works from file://.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
import csv
import datetime
import json
import os
import re
import sys
from typing import TextIO

# Equivalence tables (R port against the Python generator), in display
# order: file name, key and label. The paired design uses the 60-seed
# rerun, which replaced the 20-seed table.
COMPARE_TABLES = [
    ("usage_compare.tsv", "usage", "Isoform usage"),
    ("apa_compare.tsv", "apa", "3' end usage (APA)"),
    ("pseudobulk_compare.tsv", "pseudobulk", "Pseudobulk"),
    ("methyl_compare.tsv", "methyl", "Read-level methylation"),
    ("paired_compare_60.tsv", "paired", "Paired design"),
]
# Suffixes of the design-check statistics shown as coefficient recovery.
RECOVERY_SUFFIXES = (".reg_slope", ".cor")
# Pattern of a release header in NEWS.md.
NEWS_HEADER = re.compile(r"^#\s+IsoMethSim\s+(\S+)")


def abrir_archivo(ruta: str, modo: str) -> TextIO | None:
    """Open a text file in UTF-8 and report a failure.

    Args:
        ruta: Path of the file.
        modo: Mode passed to open().

    Returns:
        The open file, or None if it could not be opened.
    """
    archivo = None
    try:
        archivo = open(ruta, modo, encoding="utf-8")  # noqa: SIM115
    except OSError as error:
        print(f"Cannot open {ruta}: {error}", file=sys.stderr)

    return archivo


def cerrar_archivo(archivo: TextIO) -> bool:
    """Close a file and report a failure.

    Args:
        archivo: An open file.

    Returns:
        True if the file was closed, False otherwise.
    """
    cerrado = True
    try:
        archivo.close()
    except OSError as error:
        print(f"Cannot close {archivo.name}: {error}", file=sys.stderr)
        cerrado = False

    return cerrado


def read_text(path: str) -> str:
    """Read a whole text file.

    Args:
        path: Path of the file.

    Returns:
        The content of the file.

    Raises:
        OSError: If the file cannot be opened.
    """
    handle = abrir_archivo(path, "r")
    if handle is None:
        raise OSError(f"Cannot read {path}")
    result = handle.read()
    cerrar_archivo(handle)

    return result


def read_tsv(path: str) -> list[dict[str, str]]:
    """Read a tab-separated table with a header.

    Args:
        path: Path of the table.

    Returns:
        One dictionary per row, keyed by column name.

    Raises:
        OSError: If the file cannot be opened.
    """
    result = list(csv.DictReader(read_text(path).splitlines(),
                                 delimiter="\t"))

    return result


def package_version(description: str) -> str:
    """Extract the version field of a DESCRIPTION file.

    Args:
        description: Content of the DESCRIPTION file.

    Returns:
        The version string.

    Raises:
        ValueError: If there is no Version field.
    """
    match = re.search(r"^Version:\s*(\S+)", description, re.MULTILINE)
    if match is None:
        raise ValueError("DESCRIPTION has no Version field")
    result = match.group(1)

    return result


def parse_news(news: str) -> list[dict[str, object]]:
    """Split NEWS.md into releases and bullet items.

    Continuation lines of a bullet are joined to it with a space.

    Args:
        news: Content of NEWS.md.

    Returns:
        One dictionary per release, newest first, with the keys version
        and items (list of markdown strings).
    """
    result = []
    for line in news.splitlines():
        header = NEWS_HEADER.match(line)
        stripped = line.strip()
        if header is not None:
            result.append({"version": header.group(1), "items": []})
        elif result and stripped.startswith("* "):
            result[-1]["items"].append(stripped[2:])
        elif result and result[-1]["items"] and stripped:
            result[-1]["items"][-1] += " " + stripped

    return result


def compare_rows(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    """Convert an equivalence table to relative differences.

    The difference of the R mean from the Python mean and its 95 %
    interval are divided by the Python mean, so that all statistics
    share one axis.

    Args:
        rows: Rows of a *_compare.tsv table.

    Returns:
        One dictionary per statistic with scenario, statistic, the
        Python and R means, rel, lo, hi (relative) and pass.
    """
    result = []
    for row in rows:
        reference = float(row["py_mean"])
        scale = abs(reference) if reference != 0 else 1.0
        result.append({
            "scenario": row["scenario"],
            "statistic": row["statistic"],
            "py": round(reference, 6),
            "r": round(float(row["r_mean"]), 6),
            "rel": round(float(row["diff"]) / scale, 5),
            "lo": round(float(row["ci_low"]) / scale, 5),
            "hi": round(float(row["ci_high"]) / scale, 5),
            "pass": row["passes"] == "True",
        })

    return result


def recovery_rows(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    """Keep the coefficient-recovery statistics of the design checks.

    Args:
        rows: Rows of design_checks.tsv.

    Returns:
        One dictionary per kept statistic with sim, check, statistic,
        mean, ci_low and ci_high.
    """
    result = [
        {
            "sim": row["sim"],
            "check": row["check"],
            "statistic": row["statistic"],
            "mean": round(float(row["mean"]), 4),
            "ci_low": round(float(row["ci_low"]), 4),
            "ci_high": round(float(row["ci_high"]), 4),
        }
        for row in rows
        if row["statistic"].endswith(RECOVERY_SUFFIXES)
    ]

    return result


def build_data(pkg_dir: str) -> dict[str, object]:
    """Collect all the data shown on the website.

    Args:
        pkg_dir: Root of a checkout of the IsoMethSim package.

    Returns:
        The object assigned to window.SITE_DATA.

    Raises:
        OSError: If a required file is missing.
    """
    results_dir = os.path.join(pkg_dir, "dev", "results")
    validation = []
    for file_name, key, label in COMPARE_TABLES:
        rows = compare_rows(read_tsv(os.path.join(results_dir, file_name)))
        validation.append({"key": key, "label": label, "rows": rows})
    result = {
        "version": package_version(
            read_text(os.path.join(pkg_dir, "DESCRIPTION"))),
        "built": datetime.date.today().isoformat(),
        "news": parse_news(read_text(os.path.join(pkg_dir, "NEWS.md"))),
        "validation": validation,
        "recovery": recovery_rows(
            read_tsv(os.path.join(results_dir, "design_checks.tsv"))),
    }

    return result


def write_data(data: dict[str, object], out_path: str) -> None:
    """Write the data as a JavaScript assignment.

    Args:
        data: Object to serialise.
        out_path: Path of the output .js file.

    Raises:
        OSError: If the file cannot be written.
    """
    handle = abrir_archivo(out_path, "w")
    if handle is None:
        raise OSError(f"Cannot write {out_path}")
    handle.write("window.SITE_DATA = ")
    handle.write(json.dumps(data, ensure_ascii=False, separators=(",", ":")))
    handle.write(";\n")
    cerrar_archivo(handle)


def main() -> None:
    """Parse the arguments and write the site data file."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[3])
    parser.add_argument("pkg_dir", help="Root of the IsoMethSim checkout.")
    parser.add_argument("out_path", help="Output .js file.")
    args = parser.parse_args()
    if not os.path.isdir(args.pkg_dir):
        sys.exit(f"Not a directory: {args.pkg_dir}")
    write_data(build_data(args.pkg_dir), args.out_path)


if __name__ == "__main__":
    main()
