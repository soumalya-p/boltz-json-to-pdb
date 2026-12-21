# boltz-json-to-pdb

Convert a [Boltz](https://github.com/jwohlwend/boltz) structure prediction downloaded as JSON from [Rowan](https://labs.rowansci.com/) into a standard PDB file that opens in PyMOL, ChimeraX or VMD.

Rowan returns the predicted structure as an mmCIF string inside a JSON file. `converter.py` pulls that string out, parses it with Biopython, and writes it back out in PDB format.

## Requirements

- Python 3.8 or newer
- [Biopython](https://biopython.org)

```bash
pip install -r requirements.txt
```

## Usage

```bash
python3 converter.py <input.json> <output.pdb>
```

For example:

```bash
python3 converter.py structure.json output.pdb
```

The script prints each step and reports an error if the file can't be found or doesn't have the expected layout.

## How it works

1. Reads the JSON file and takes the mmCIF text from `structures[0].structure`.
2. Parses it with `Bio.PDB.MMCIFParser`.
3. Writes the structure with `Bio.PDB.PDBIO`.

## Limits

- Only the first structure in the JSON file is converted.
- The PDB format allows at most 99,999 atoms and single-character chain IDs. For very large complexes, keep the original mmCIF.

## Author

[Soumalya Pramanik](https://soumalya-p.github.io), University of Michigan
