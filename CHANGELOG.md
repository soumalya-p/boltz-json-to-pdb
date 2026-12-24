# Changelog

## 0.2.0 (2026-12-24)

- Installable package with a `boltz-json-to-pdb` command; `python3 converter.py input.json output.pdb` still works.
- Exits with status 1 on errors (the 0.1 script exited with 0 even when it failed).
- New options: `--list`, `--index`, `--all`, `--format cif`, `--force`, `--quiet`.
- Stops with a clear message when a structure does not fit the PDB format, instead of writing a broken file.
- Does not overwrite existing files unless `--force` is given.
- Searches the whole JSON file if the structure is not at `structures[0].structure`.
- Accepts PDB-format text as well as mmCIF.
- Tests that check every atom against an independent library (gemmi), test files, and automatic test runs on GitHub.
- MIT license.

## 0.1 (2025-09-03)

- First version: `converter.py` reads `structures[0].structure` and writes a PDB file with Biopython.
