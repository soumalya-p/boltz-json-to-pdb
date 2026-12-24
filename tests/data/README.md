# Test files

JSON files laid out like Rowan's export (`{"structures": [{"structure": "<mmCIF text>"}]}`), holding public PDB entries with waters, hydrogens and alternate conformations removed:

| File | Content |
| --- | --- |
| `rowan_4cup.json` | 4CUP (one chain, ligands ZYB and MOH), mmCIF written by stjames (Rowan's structure library) |
| `rowan_two.json` | 4CUP and 4ZHL (two chains) as two structures in one file, stjames mmCIF |
| `wwpdb_style_4cup.json` | 4CUP, mmCIF written by gemmi |
| `pdb_text_4zhl.json` | 4ZHL as PDB-format text |
| `nested_4cup.json` | 4CUP stored under a different key, to test the fallback search |
| `long_chain_ids.json` | 4ZHL with two-character chain IDs, which the PDB format cannot hold |
| `no_structure.json`, `not_json.json` | files that should be rejected |

The source mmCIF files of 4CUP and 4ZHL come from the [wwPDB](https://www.wwpdb.org) (data released under CC0), as copied in Biopython's test suite. `make_fixtures.py` rebuilds every file.
