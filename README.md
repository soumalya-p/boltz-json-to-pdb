# boltz-json-to-pdb

[![tests](https://github.com/soumalya-p/boltz-json-to-pdb/actions/workflows/tests.yml/badge.svg)](https://github.com/soumalya-p/boltz-json-to-pdb/actions/workflows/tests.yml)

Turn a [Boltz](https://github.com/jwohlwend/boltz) structure prediction downloaded as JSON from [Rowan](https://labs.rowansci.com/) into a PDB file that opens in PyMOL, ChimeraX or VMD.

Rowan returns the predicted structure as mmCIF text inside a JSON file. This tool finds that text, checks that it fits the PDB format, and writes it out. It does not change or judge the prediction itself.

**Status:** beta, maintained by [Soumalya Pramanik](https://soumalya-p.github.io). It has been tested on Rowan-style files (see [How it was checked](#how-it-was-checked)). If a file from Rowan does not convert, please [open an issue](https://github.com/soumalya-p/boltz-json-to-pdb/issues).

## What it does

- Writes every atom with the same chain, residue name and number, atom name, element, coordinates and B-factor as the structure in the JSON file, to the precision the PDB format allows (0.001 Å for coordinates, 0.01 for B-factors). Whatever the file stores in the B-factor column, such as per-atom confidence, is carried over unchanged.
- Converts the first structure by default, or any one of them (`--index`), or all of them (`--all`).
- Can instead write the mmCIF text exactly as it is in the JSON file (`--format cif`), which keeps everything.
- Stops with a clear message, and writes nothing, if the structure cannot be stored in the PDB format without loss (see [Limits](#limits)).
- Never overwrites an existing file unless you add `--force`.

## Install

Python 3.9 or newer.

```bash
pip install git+https://github.com/soumalya-p/boltz-json-to-pdb.git
```

This installs the `boltz-json-to-pdb` command and [Biopython](https://biopython.org).

To use it without installing, clone the repository, run `pip install -r requirements.txt`, and use `python3 converter.py` in place of `boltz-json-to-pdb` below. The original command, `python3 converter.py input.json output.pdb`, still works.

## Use

```bash
boltz-json-to-pdb prediction.json                 # writes prediction.pdb
boltz-json-to-pdb prediction.json complex.pdb     # choose the output name
boltz-json-to-pdb prediction.json --list          # show what is in the file, write nothing
boltz-json-to-pdb prediction.json --index 2       # convert the third structure
boltz-json-to-pdb prediction.json model.pdb --all # model_0.pdb, model_1.pdb, ...
boltz-json-to-pdb prediction.json --format cif    # write the mmCIF unchanged
```

For each file written it reports the atoms, residues, chains and ligands, for example:

```
wrote prediction.pdb from structures[0].structure: 941 atoms, 119 residues, chains A, ligands MOH, ZYB
```

It exits with status 0 on success and 1 on any error, so it can be used in scripts.

The structure is expected at `structures[0].structure` in the JSON file, as in Rowan's export. If it is not there, the whole file is searched for mmCIF or PDB text, and the place it was found is reported.

## Limits

- **PDB format limits.** A PDB file holds at most 99,999 atoms, one-character chain IDs, residue names of up to 3 characters (the PDB now issues 5-character ligand codes), residue numbers from −999 to 9999 and atom names of up to 4 characters. If a structure goes beyond any of these, the tool stops and suggests `--format cif`.
- **Ligand chemistry.** PDB files store no bond orders, so viewers guess ligand bonds from distances. Keep the mmCIF if you need the ligand chemistry exactly.
- **TER records.** Biopython writes the chain's TER record after its ligands rather than right after the last amino acid. Viewers read this without problems.
- **Tested layout.** Only the JSON layout described above has been tested.

## How it was checked

The tests in `tests/` compare each written PDB file with the structure in the JSON file using [gemmi](https://gemmi.readthedocs.io), a structure library independent of the Biopython code that does the conversion. Every atom must match on chain, residue, name, element, coordinates and B-factor.

- **Test structures.** Two public PDB entries, 4CUP (one chain with a small-molecule ligand and methanol) and 4ZHL (two chains), with waters, hydrogens and alternate conformations removed so that they look like predictions.
- **Three ways of writing the structure text.** mmCIF written by [stjames](https://pypi.org/project/stjames/), the open-source structure library Rowan uses; mmCIF written by gemmi; and PDB-format text.
- **Edge cases.** Choosing and converting several structures, a changed JSON layout, chain IDs and ligand codes too long for the PDB format, missing or invalid files, existing output files, and the original `converter.py` command.
- **Same output as before.** On the same input, the new version writes a file identical to the one written by the original 2025 script.

`tests/data/make_fixtures.py` rebuilds the test files. To run the tests:

```bash
pip install ".[test]"
pytest
```

Tested with (all 22 tests passing):

| Python | Biopython | Where |
| --- | --- | --- |
| 3.9 | 1.80 | clean install from the built package, Linux |
| 3.10, 3.11 | 1.80 | GitHub Actions, on every push |
| 3.12, 3.13 | latest release | GitHub Actions, on every push |
| 3.13 | 1.89 | clean install from the built package, Linux |

## How AI was used

Version 0.2.0 was rewritten from the author's original script with Claude (Anthropic), an AI assistant. Each claim in this README is backed by a test in `tests/`.

## License and citation

MIT License (see `LICENSE`). If this tool helps your work, you can cite it with the details in `CITATION.cff`.

## Author

[Soumalya Pramanik](https://soumalya-p.github.io), University of Michigan
