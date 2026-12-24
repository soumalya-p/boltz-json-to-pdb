"""Rebuild the test files in this folder.

The test files are JSON files laid out like Rowan's export, holding the
structure text of two public PDB entries:

  4CUP  human BAZ2B bromodomain with a fragment ligand (ZYB) and methanol (MOH), 1 chain
  4ZHL  a two-chain protein complex

Waters, hydrogens and alternate conformations are removed so the files look
like predictions. The mmCIF in the "rowan_*" files is written by stjames, the
open-source structure library Rowan uses (pip install stjames), so it follows
Rowan's own mmCIF writer. Other files use gemmi's writers, to check that the
converter does not depend on one writer.

Usage (needs gemmi and stjames; the two .cif files are in Biopython's source
distribution under Tests/PDB/, or download them from the PDB):

    python make_fixtures.py path/to/4CUP.cif path/to/4ZHL.cif
"""

import json
import os
import sys

import gemmi
from stjames.pdb import pdb_from_mmcif_filestring, pdb_object_to_mmcif_filestring

HERE = os.path.dirname(os.path.abspath(__file__))


def clean_text(path: str) -> str:
    """The entry's mmCIF with waters, hydrogens, alternate conformations and
    extra models removed from _atom_site (other categories are kept)."""
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    table = block.find("_atom_site.", ["label_comp_id", "label_alt_id", "type_symbol", "pdbx_PDB_model_num"])
    first_model = table[0][3]
    for i in reversed(range(len(table))):
        comp, alt, element, model = (table[i][k] for k in range(4))
        if comp == "HOH" or alt not in (".", "?", "A") or element in ("H", "D") or model != first_model:
            table.remove_row(i)
        elif alt == "A":
            table[i][1] = "."                  # predictions carry no alternate conformations
    return doc.as_string()


def clean(path: str) -> gemmi.Structure:
    st = gemmi.read_structure_string(clean_text(path)) if hasattr(gemmi, "read_structure_string") \
        else gemmi.make_structure_from_block(gemmi.cif.read_string(clean_text(path)).sole_block())
    st.remove_alternative_conformations()   # keeps altloc A, drops the altloc label
    st.setup_entities()
    return st


def gemmi_cif(st: gemmi.Structure) -> str:
    return st.make_mmcif_document().as_string()


def rowan_cif(path: str) -> str:
    """Pass the cleaned entry through stjames, as Rowan does."""
    return pdb_object_to_mmcif_filestring(pdb_from_mmcif_filestring(clean_text(path)))


def dump(name: str, obj) -> None:
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as handle:
        json.dump(obj, handle)
    print("wrote", name)


def main(cup_path: str, zhl_path: str) -> None:
    cup, zhl = clean(cup_path), clean(zhl_path)
    cup_rowan, zhl_rowan = rowan_cif(cup_path), rowan_cif(zhl_path)

    dump("rowan_4cup.json", {"structures": [{"structure": cup_rowan}]})
    dump("rowan_two.json", {"structures": [{"structure": cup_rowan}, {"structure": zhl_rowan}]})
    dump("wwpdb_style_4cup.json", {"structures": [{"structure": gemmi_cif(cup)}]})
    dump("pdb_text_4zhl.json", {"structures": [{"structure": zhl.make_pdb_string()}]})
    dump("nested_4cup.json", {"result": {"predictions": [{"model_cif": cup_rowan}]}})

    long_chain = clean(zhl_path)
    for chain in long_chain[0]:
        chain.name = chain.name * 2          # "A" -> "AA": legal in mmCIF, not in PDB
    long_chain.setup_entities()
    dump("long_chain_ids.json", {"structures": [{"structure": gemmi_cif(long_chain)}]})

    dump("no_structure.json", {"structures": [], "note": "no structure here"})


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
