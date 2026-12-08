#!/usr/bin/env python3
"""Write a reproducibility manifest for an LRRprofiler run."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Tuple


def parse_args() -> argparse.Namespace:
    """Parse run metadata and file paths."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--proteome", type=Path, required=True)
    parser.add_argument("--hmm-lib", type=Path, required=True)
    parser.add_argument(
        "--hmmsearch-filter", choices=("--max", "--nobias"), required=True
    )

    for flag in ("nobuild", "refine-only", "dev"):
        parser.add_argument("--" + flag, type=int, choices=(0, 1), required=True)

    for kind in ("rlk", "nlr"):
        parser.add_argument("--" + kind + "-input", default="")
        parser.add_argument("--" + kind + "-profile", default="")
        parser.add_argument("--" + kind + "-candidates", type=Path, required=True)

    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def md5(path: Path) -> str:
    """Calculate a file checksum without loading the entire file."""
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_hashes(directory: Path, suffixes: Tuple[str, ...]) -> dict:
    """Record checksums of matching files in a directory."""
    return {
        path.name: md5(path)
        for path in sorted(directory.iterdir())
        if path.is_file() and path.suffix in suffixes
    }


def command_output(command: List[str]) -> Optional[str]:
    """Return command output, or None if metadata is unavailable."""
    try:
        return subprocess.check_output(
            command, stderr=subprocess.STDOUT, universal_newlines=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def code_metadata(source_dir: Path) -> dict:
    """Retrieve the software version and Git revision when available."""
    version = (source_dir / "VERSION").read_text().strip()
    repo = source_dir.parent
    commit = None
    dirty = None

    if (repo / ".git").exists():
        git = ["git", "-c", "safe.directory={}".format(repo), "-C", str(repo)]
        commit = command_output(git + ["rev-parse", "HEAD"])
        status = command_output(
            git + ["status", "--porcelain", "--", "src", "HMM_lib"]
        )
        dirty = bool(status) if status is not None else None

    return {"version": version, "commit": commit, "git_dirty": dirty}


def profile_record(
    input_path: str,
    profile_path: str,
    candidates: Path,
    nobuild: bool,
    result_dir: Path,
) -> dict:
    """Describe the origin and checksum of a run-specific profile."""
    if input_path:
        source = "imported"
    elif profile_path:
        source = "refined"
    elif nobuild:
        source = "disabled"
    elif candidates.stat().st_size == 0:
        source = "no_candidates"
    else:
        source = "no_refined_profile"

    path = Path(profile_path).resolve() if profile_path else None
    return {
        "source": source,
        "input": input_path or None,
        "file": str(path.relative_to(result_dir)) if path else None,
        "md5": md5(path) if path else None,
    }


def tool_versions() -> dict:
    """Record versions reported by the main executable tools."""
    help_text = command_output(["hmmsearch", "-h"]) or ""
    hmmer = next(
        (line.lstrip("# ") for line in help_text.splitlines()
         if line.startswith("# HMMER")),
        None,
    )
    return {
        "python": sys.version.split()[0],
        "hmmer": hmmer,
        "mafft": command_output(["mafft", "--version"]),
        "blastp": command_output(["blastp", "-version"]),
    }


def build_manifest(args: argparse.Namespace) -> dict:
    """Collect parameters, input hashes and profile provenance."""
    source_dir = Path(__file__).resolve().parent
    result_dir = args.output.resolve().parent
    return {
        **code_metadata(source_dir),
        "name": args.name,
        "parameters": {
            "max": args.hmmsearch_filter == "--max",
            "nobuild": bool(args.nobuild),
            "refine_only": bool(args.refine_only),
            "dev": bool(args.dev),
            "hmmer_ncpu": os.environ.get("HMMER_NCPU"),
        },
        "inputs": {
            "proteome": {
                "path": str(args.proteome.resolve()),
                "md5": md5(args.proteome),
            },
        },
        "profiles": {
            "rlk": profile_record(
                args.rlk_input, args.rlk_profile, args.rlk_candidates,
                bool(args.nobuild), result_dir,
            ),
            "nlr": profile_record(
                args.nlr_input, args.nlr_profile, args.nlr_candidates,
                bool(args.nobuild), result_dir,
            ),
        },
        "hmm_library": file_hashes(args.hmm_lib, (".hmm",)),
        "source_files": file_hashes(source_dir, (".py", ".sh")),
        "tools": tool_versions(),
    }


def main() -> None:
    """Write the manifest after the requested workflow steps finish."""
    args = parse_args()
    manifest = build_manifest(args)
    args.output.write_text(json.dumps(manifest, indent=4) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
