"""Find predicted structures inside a Rowan JSON export and write them as PDB or mmCIF.

Rowan (https://labs.rowansci.com) returns a Boltz prediction as structure text
(normally mmCIF) inside a JSON file, at ``structures[<i>].structure``. This
module pulls that text out, checks that it fits the PDB format, and writes it.
"""

from __future__ import annotations

import io
import json
import os
from dataclasses import dataclass, field
from typing import Any, Iterator, List, Optional, Tuple

from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Structure import Structure

# Limits of the fixed-column PDB format (wwPDB format v3.3).
MAX_PDB_ATOMS = 99_999
MAX_PDB_RESSEQ = 9_999
MIN_PDB_RESSEQ = -999


class ConversionError(Exception):
    """Raised when a file cannot be read or converted. The message says why."""


@dataclass
class FoundStructure:
    """One block of structure text found in the JSON file."""

    json_path: str          # where it was found, e.g. "structures[0].structure"
    text: str               # the structure text itself
    fmt: str                # "mmcif" or "pdb"


@dataclass
class Summary:
    """What a parsed structure contains."""

    models: int
    chains: List[str]
    residues: int
    atoms: int
    ligands: List[str] = field(default_factory=list)


# ---------------------------------------------------------------- finding

def detect_format(text: str) -> Optional[str]:
    """Return "mmcif" or "pdb" if *text* looks like structure coordinates, else None."""
    head = text.lstrip()[:200]
    if head.startswith("data_") and "_atom_site." in text:
        return "mmcif"
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            return "pdb"
    return None


def _walk(obj: Any, path: str = "", depth: int = 0) -> Iterator[Tuple[str, Any]]:
    """Yield (json_path, value) for every value in a JSON document."""
    if depth > 50:
        return
    if isinstance(obj, dict):
        for key, value in obj.items():
            sub = f"{path}.{key}" if path else str(key)
            yield sub, value
            yield from _walk(value, sub, depth + 1)
    elif isinstance(obj, list):
        for i, value in enumerate(obj):
            sub = f"{path}[{i}]"
            yield sub, value
            yield from _walk(value, sub, depth + 1)


def find_structures(data: Any) -> List[FoundStructure]:
    """Find structure text in a loaded JSON document.

    The documented Rowan layout, ``structures[i].structure``, is used when it is
    present. Otherwise the whole document is searched for strings that look
    like mmCIF or PDB coordinates, so a small change in the export layout does
    not break the tool.
    """
    found: List[FoundStructure] = []
    items = data.get("structures") if isinstance(data, dict) else None
    if isinstance(items, list):
        for i, item in enumerate(items):
            text = item.get("structure") if isinstance(item, dict) else None
            if isinstance(text, str):
                fmt = detect_format(text)
                if fmt:
                    found.append(FoundStructure(f"structures[{i}].structure", text, fmt))
    if found:
        return found
    for json_path, value in _walk(data):
        if isinstance(value, str):
            fmt = detect_format(value)
            if fmt:
                found.append(FoundStructure(json_path, value, fmt))
    return found


def load_json(path: str) -> Any:
    """Read a JSON file, turning the usual failures into ConversionError."""
    if not os.path.isfile(path):
        raise ConversionError(f"file not found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as handle:
            return json.load(handle)
    except json.JSONDecodeError as err:
        raise ConversionError(f"{path} is not valid JSON ({err})") from err
    except UnicodeDecodeError as err:
        raise ConversionError(f"{path} is not a UTF-8 text file") from err


# ---------------------------------------------------------------- parsing

def parse_structure(found: FoundStructure, structure_id: str = "prediction") -> Structure:
    """Parse structure text with Biopython."""
    handle = io.StringIO(found.text)
    try:
        if found.fmt == "mmcif":
            return MMCIFParser(QUIET=True).get_structure(structure_id, handle)
        return PDBParser(QUIET=True).get_structure(structure_id, handle)
    except Exception as err:  # Biopython raises several exception types
        raise ConversionError(
            f"could not parse the {found.fmt} text at {found.json_path}: {err}"
        ) from err


def summarize(structure: Structure) -> Summary:
    models = list(structure)
    first = models[0] if models else []
    chains = [chain.id for chain in first]
    residues = sum(1 for _ in structure.get_residues())
    atoms = sum(1 for _ in structure.get_atoms())
    ligands = sorted({
        res.get_resname()
        for res in structure.get_residues()
        if res.id[0].startswith("H_")
    })
    return Summary(len(models), chains, residues, atoms, ligands)


def pdb_format_problems(structure: Structure) -> List[str]:
    """List the reasons a structure cannot be written as a PDB file without loss."""
    problems: List[str] = []
    long_chains = sorted({c.id for c in structure.get_chains() if len(c.id) > 1})
    if long_chains:
        problems.append(
            "chain IDs longer than one character: " + ", ".join(long_chains[:10])
        )
    n_atoms = max((sum(1 for _ in m.get_atoms()) for m in structure), default=0)
    if n_atoms > MAX_PDB_ATOMS:
        problems.append(f"{n_atoms} atoms in one model (PDB allows {MAX_PDB_ATOMS})")
    long_res = sorted({r.get_resname() for r in structure.get_residues() if len(r.get_resname()) > 3})
    if long_res:
        problems.append("residue names longer than 3 characters: " + ", ".join(long_res[:10]))
    bad_num = sorted({
        r.id[1] for r in structure.get_residues()
        if not MIN_PDB_RESSEQ <= r.id[1] <= MAX_PDB_RESSEQ
    })
    if bad_num:
        problems.append(
            f"residue numbers outside {MIN_PDB_RESSEQ}..{MAX_PDB_RESSEQ}: "
            + ", ".join(str(n) for n in bad_num[:10])
        )
    long_atoms = sorted({a.get_id() for a in structure.get_atoms() if len(a.get_id()) > 4})
    if long_atoms:
        problems.append("atom names longer than 4 characters: " + ", ".join(long_atoms[:10]))
    return problems


# ---------------------------------------------------------------- writing

def write_pdb(structure: Structure, out_path: str) -> None:
    problems = pdb_format_problems(structure)
    if problems:
        raise ConversionError(
            "this structure does not fit the PDB format ("
            + "; ".join(problems)
            + "). Use --format cif to keep it as mmCIF."
        )
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(out_path)


def write_cif(found: FoundStructure, structure: Structure, out_path: str) -> None:
    """Write mmCIF. mmCIF text is copied unchanged, so nothing is lost."""
    if found.fmt == "mmcif":
        with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(found.text if found.text.endswith("\n") else found.text + "\n")
        return
    from Bio.PDB import MMCIFIO

    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(out_path)


def convert(found: FoundStructure, out_path: str, fmt: str = "pdb") -> Summary:
    """Parse one found structure and write it to *out_path* as "pdb" or "cif"."""
    structure = parse_structure(found)
    summary = summarize(structure)
    if summary.atoms == 0:
        raise ConversionError(f"the structure at {found.json_path} contains no atoms")
    if fmt not in ("pdb", "cif"):
        raise ConversionError(f"unknown output format: {fmt}")
    folder = os.path.dirname(os.path.abspath(out_path))
    if not os.path.isdir(folder):
        raise ConversionError(f"output folder does not exist: {folder}")
    try:
        if fmt == "pdb":
            write_pdb(structure, out_path)
        else:
            write_cif(found, structure, out_path)
    except OSError as err:
        raise ConversionError(f"could not write {out_path}: {err}") from err
    return summary
