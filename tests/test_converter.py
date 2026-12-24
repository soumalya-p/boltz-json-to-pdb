"""Tests for boltz-json-to-pdb.

The conversion is checked against gemmi, an independent structure library:
every atom in the structure text inside the JSON file must appear in the
written PDB file with the same chain, residue, name, element, coordinates
(to the 0.001 Å precision of the PDB format) and B-factor (to 0.01).
"""

import json
import os
import subprocess
import sys

import gemmi
import pytest

from boltz_json_to_pdb import ConversionError, find_structures, load_json
from boltz_json_to_pdb.cli import main

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def data(name):
    return os.path.join(DATA, name)


def atom_table(st: gemmi.Structure):
    """{(chain, resnum, icode, resname, atom): (x, y, z, B, element)} for model 1."""
    out = {}
    for chain in st[0]:
        for res in chain:
            for atom in res:
                key = (chain.name, res.seqid.num, res.seqid.icode.strip(), res.name, atom.name)
                assert key not in out, f"duplicate atom {key}"
                out[key] = (atom.pos.x, atom.pos.y, atom.pos.z, atom.b_iso, atom.element.name.upper())
    return out


def source_table(json_name, index=0):
    text = json.load(open(data(json_name)))["structures"][index]["structure"]
    return atom_table(gemmi.read_structure_string(text))


def assert_same_atoms(expected, written):
    assert set(written) == set(expected), (
        f"missing {sorted(set(expected) - set(written))[:5]}, "
        f"extra {sorted(set(written) - set(expected))[:5]}"
    )
    for key, (x, y, z, b, el) in expected.items():
        wx, wy, wz, wb, wel = written[key]
        assert abs(wx - x) < 0.0011 and abs(wy - y) < 0.0011 and abs(wz - z) < 0.0011, key
        assert abs(wb - b) < 0.0051, key
        assert wel == el, key


# ------------------------------------------------------------- conversion

@pytest.mark.parametrize("json_name", ["rowan_4cup.json", "wwpdb_style_4cup.json", "pdb_text_4zhl.json"])
def test_every_atom_survives_conversion(tmp_path, json_name):
    out = tmp_path / "out.pdb"
    assert main([data(json_name), str(out), "-q"]) == 0
    assert_same_atoms(source_table(json_name), atom_table(gemmi.read_structure(str(out))))


def test_ligands_are_written_as_hetatm(tmp_path):
    out = tmp_path / "out.pdb"
    assert main([data("rowan_4cup.json"), str(out), "-q"]) == 0
    het = {line[17:20].strip() for line in out.read_text().splitlines() if line.startswith("HETATM")}
    assert het == {"ZYB", "MOH"}


def test_output_reads_back_with_biopython(tmp_path):
    from Bio.PDB import PDBParser

    out = tmp_path / "out.pdb"
    assert main([data("rowan_two.json"), str(out), "--index", "1", "-q"]) == 0
    st = PDBParser(QUIET=True).get_structure("x", str(out))
    assert [c.id for c in st[0]] == ["U", "P"]
    assert sum(1 for _ in st.get_atoms()) == 2030


def test_default_output_name(tmp_path):
    src = tmp_path / "prediction.json"
    src.write_bytes(open(data("rowan_4cup.json"), "rb").read())
    assert main([str(src), "-q"]) == 0
    assert (tmp_path / "prediction.pdb").exists()


# ------------------------------------------------------------- choosing structures

def test_index_selects_the_structure(tmp_path):
    out = tmp_path / "second.pdb"
    assert main([data("rowan_two.json"), str(out), "--index", "1", "-q"]) == 0
    assert_same_atoms(source_table("rowan_two.json", 1), atom_table(gemmi.read_structure(str(out))))


def test_all_writes_one_file_per_structure(tmp_path):
    out = tmp_path / "model.pdb"
    assert main([data("rowan_two.json"), str(out), "--all", "-q"]) == 0
    for i in (0, 1):
        path = tmp_path / f"model_{i}.pdb"
        assert_same_atoms(source_table("rowan_two.json", i), atom_table(gemmi.read_structure(str(path))))


def test_list_writes_nothing(tmp_path, capsys):
    assert main([data("rowan_two.json"), str(tmp_path / "x.pdb"), "--list"]) == 0
    listing = capsys.readouterr().out
    assert "[0] structures[0].structure" in listing and "[1] structures[1].structure" in listing
    assert "ZYB" in listing
    assert not (tmp_path / "x.pdb").exists()


def test_index_out_of_range(tmp_path, capsys):
    assert main([data("rowan_4cup.json"), str(tmp_path / "x.pdb"), "--index", "3"]) == 1
    assert "out of range" in capsys.readouterr().err


def test_layout_change_is_still_found():
    found = find_structures(load_json(data("nested_4cup.json")))
    assert [f.json_path for f in found] == ["result.predictions[0].model_cif"]
    assert found[0].fmt == "mmcif"


# ------------------------------------------------------------- mmCIF output

def test_cif_output_is_an_exact_copy(tmp_path):
    out = tmp_path / "out.cif"
    assert main([data("rowan_4cup.json"), str(out), "--format", "cif", "-q"]) == 0
    original = json.load(open(data("rowan_4cup.json")))["structures"][0]["structure"]
    assert out.read_text().rstrip("\n") == original.rstrip("\n")


def test_long_chain_ids_need_cif(tmp_path, capsys):
    assert main([data("long_chain_ids.json"), str(tmp_path / "x.pdb")]) == 1
    err = capsys.readouterr().err
    assert "chain IDs longer than one character" in err and "--format cif" in err
    assert not (tmp_path / "x.pdb").exists()
    out = tmp_path / "x.cif"
    assert main([data("long_chain_ids.json"), str(out), "--format", "cif", "-q"]) == 0
    assert {c.name for c in gemmi.read_structure(str(out))[0]} == {"UU", "PP"}


def test_five_character_ligand_codes_need_cif(tmp_path, capsys):
    # The PDB's chemical component dictionary now issues 5-character codes,
    # which the 3-column PDB residue name cannot hold.
    text = json.load(open(data("wwpdb_style_4cup.json")))["structures"][0]["structure"]
    st = gemmi.read_structure_string(text)
    for res in st[0]["A"]:
        if res.name == "ZYB":
            res.name = "A1ABC"
    src = tmp_path / "five.json"
    src.write_text(json.dumps({"structures": [{"structure": st.make_mmcif_document().as_string()}]}))
    assert main([str(src), str(tmp_path / "x.pdb")]) == 1
    assert "residue names longer than 3 characters: A1ABC" in capsys.readouterr().err
    assert main([str(src), str(tmp_path / "x.cif"), "--format", "cif", "-q"]) == 0


# ------------------------------------------------------------- errors

def test_missing_output_folder(tmp_path, capsys):
    assert main([data("rowan_4cup.json"), str(tmp_path / "nope" / "x.pdb")]) == 1
    assert "output folder does not exist" in capsys.readouterr().err


@pytest.mark.parametrize(
    "name, message",
    [
        ("does_not_exist.json", "file not found"),
        ("not_json.json", "not valid JSON"),
        ("no_structure.json", "no mmCIF or PDB structure text"),
    ],
)
def test_errors_exit_with_status_1(tmp_path, capsys, name, message):
    assert main([data(name), str(tmp_path / "x.pdb")]) == 1
    assert message in capsys.readouterr().err


def test_existing_output_is_not_overwritten(tmp_path, capsys):
    out = tmp_path / "out.pdb"
    out.write_text("keep me")
    assert main([data("rowan_4cup.json"), str(out)]) == 1
    assert "not overwriting" in capsys.readouterr().err
    assert out.read_text() == "keep me"
    assert main([data("rowan_4cup.json"), str(out), "--force", "-q"]) == 0
    assert out.read_text().startswith(("ATOM", "HETATM", "MODEL", "REMARK"))


def test_load_json_raises_conversion_error():
    with pytest.raises(ConversionError):
        load_json(data("not_json.json"))


# ------------------------------------------------------------- entry points

def test_original_command_still_works(tmp_path):
    out = tmp_path / "out.pdb"
    result = subprocess.run(
        [sys.executable, os.path.join(REPO, "converter.py"), data("rowan_4cup.json"), str(out)],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert_same_atoms(source_table("rowan_4cup.json"), atom_table(gemmi.read_structure(str(out))))


def test_failure_gives_nonzero_exit_status(tmp_path):
    result = subprocess.run(
        [sys.executable, os.path.join(REPO, "converter.py"), data("no_structure.json"), str(tmp_path / "x.pdb")],
        capture_output=True, text=True,
    )
    assert result.returncode == 1
