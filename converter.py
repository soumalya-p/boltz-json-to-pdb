#!/usr/bin/env python3
"""Run the converter without installing it.

    python3 converter.py structure.json output.pdb

This is the same command as the original script. Installing the package
(pip install .) gives the `boltz-json-to-pdb` command with more options.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from boltz_json_to_pdb.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
