#!/usr/bin/env python3
"""Validate an external LRR HMM profile and return its internal name."""

import argparse
import re
import subprocess
import sys
from pathlib import Path
from typing import List


PREFIXES = {
    "rlk": "LRR_kinase_",
    "nlr": "LRR_NLR_",
}


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--kind", choices=PREFIXES, required=True)
    return parser.parse_args()


def read_profile(path: Path) -> str:
    """Read and validate the HMM format using HMMER."""
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing or empty HMM file: {path}")

    return subprocess.run(
        ["hmmconvert", "-a", str(path.resolve())],
        stdout=subprocess.PIPE,
        universal_newlines=True,
        check=True,
    ).stdout


def header_values(hmm: str, field: str) -> List[str]:
    """Extract all values of a named HMM header field."""
    values = []
    for line in hmm.splitlines():
        parts = line.split(maxsplit=1)
        if len(parts) == 2 and parts[0] == field:
            values.append(parts[1].strip())
    return values


def validate_profile(hmm: str, kind: str) -> str:
    """Check model count, alphabet and internal naming convention."""
    names = header_values(hmm, "NAME")
    alphabets = header_values(hmm, "ALPH")

    if len(names) != 1 or len(alphabets) != 1:
        raise ValueError("Expected exactly one HMM model.")

    if alphabets[0] != "amino":
        raise ValueError("Expected a protein HMM (ALPH amino).")

    name = names[0]
    prefix = PREFIXES[kind]

    if not name.startswith(prefix):
        raise ValueError(f"HMM name must start with {prefix}: {name}")

    if re.search(r"[\s/\\;*?\[\]]", name):
        raise ValueError(f"Invalid characters in HMM name: {name}")

    if kind == "nlr" and "LRR_kinase" in name:
        raise ValueError(f"Ambiguous NLR HMM name: {name}")

    return name


def main() -> None:
    """Validate the input profile and print its model name."""
    args = parse_args()
    try:
        name = validate_profile(read_profile(args.profile), args.kind)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"ERROR: {error}")
    print(name)


if __name__ == "__main__":
    main()
