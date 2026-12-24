"""Command-line interface: boltz-json-to-pdb INPUT.json [OUTPUT] [options]."""

from __future__ import annotations

import argparse
import os
import sys
from typing import List, Optional

from . import __version__
from .core import ConversionError, FoundStructure, convert, find_structures, load_json, parse_structure, summarize

EXT = {"pdb": ".pdb", "cif": ".cif"}


def _say(msg: str, quiet: bool = False) -> None:
    if not quiet:
        print(msg, file=sys.stderr)


def _describe(summary) -> str:
    text = (
        f"{summary.atoms} atoms, {summary.residues} residues, "
        f"chains {', '.join(summary.chains) or '-'}"
    )
    if summary.models > 1:
        text += f", {summary.models} models"
    if summary.ligands:
        text += f", ligands {', '.join(summary.ligands)}"
    return text


def _output_paths(args, found: List[FoundStructure], indices: List[int]) -> List[str]:
    ext = EXT[args.format]
    if args.output:
        base, given_ext = os.path.splitext(args.output)
        if not given_ext:
            given_ext = ext
    else:
        base, given_ext = os.path.splitext(args.input)[0], ext
    if len(indices) == 1 and not args.all:
        return [base + given_ext]
    return [f"{base}_{i}{given_ext}" for i in indices]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="boltz-json-to-pdb",
        description=(
            "Write the predicted structure(s) in a Rowan JSON export (Boltz cofolding) "
            "as PDB or mmCIF files."
        ),
    )
    p.add_argument("input", help="JSON file downloaded from Rowan")
    p.add_argument(
        "output",
        nargs="?",
        help="output file (default: the input name with .pdb or .cif). With --all, "
        "an index is added to the name: out_0.pdb, out_1.pdb, ...",
    )
    which = p.add_mutually_exclusive_group()
    which.add_argument("--index", type=int, default=0, help="which structure to convert, counting from 0 (default 0)")
    which.add_argument("--all", action="store_true", help="convert every structure in the file")
    p.add_argument("--format", choices=["pdb", "cif"], default="pdb", help="output format (default pdb)")
    p.add_argument("--list", action="store_true", help="list the structures in the file and write nothing")
    p.add_argument("--force", action="store_true", help="overwrite output files that already exist")
    p.add_argument("-q", "--quiet", action="store_true", help="print errors only")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        data = load_json(args.input)
        found = find_structures(data)
        if not found:
            raise ConversionError(
                f"no mmCIF or PDB structure text found in {args.input}. Expected it at "
                "structures[0].structure, as in Rowan's JSON export."
            )

        if args.list:
            for i, f in enumerate(found):
                summary = summarize(parse_structure(f))
                print(f"[{i}] {f.json_path} ({f.fmt}): {_describe(summary)}")
            return 0

        if args.all:
            indices = list(range(len(found)))
        else:
            if not 0 <= args.index < len(found):
                raise ConversionError(
                    f"--index {args.index} is out of range: the file has {len(found)} "
                    f"structure(s), numbered 0 to {len(found) - 1}"
                )
            indices = [args.index]

        outs = _output_paths(args, found, indices)
        existing = [o for o in outs if os.path.exists(o)]
        if existing and not args.force:
            raise ConversionError(
                "not overwriting existing file(s): " + ", ".join(existing) + " (use --force)"
            )
        if len(found) > 1 and not args.all:
            _say(f"note: the file holds {len(found)} structures; converting [{args.index}] "
                 "(use --list to see them, --all to convert all)", args.quiet)

        for i, out in zip(indices, outs):
            summary = convert(found[i], out, args.format)
            _say(f"wrote {out} from {found[i].json_path}: {_describe(summary)}", args.quiet)
            if args.format == "pdb" and summary.ligands:
                _say("note: PDB files store no bond orders; keep the mmCIF (--format cif) "
                     "if you need the ligand chemistry exactly", args.quiet)
        return 0
    except ConversionError as err:
        print(f"error: {err}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
