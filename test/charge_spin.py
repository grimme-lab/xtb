# This file is part of xtb.
# SPDX-License-Identifier: LGPL-3.0-or-later

import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


WATER = """3
Water
H  -0.0121648342   0.0000000000  -0.9323517940
H   0.8750977221   0.0000000000   0.3219980096
O  -0.0543635745   0.0000000000   0.0384514415
"""
PROTON = "1\nProton\nH 0.0 0.0 0.0\n"
HYDROXYL = "2\nHydroxyl radical\nO 0.0 0.0 0.0\nH 0.0 0.0 0.97\n"


def check_run(method, geometry, args=(), error=None):
    command = [str(Path(method[0]).resolve()), "mol.xyz", "--norestart", *method[1:], *args]
    with TemporaryDirectory() as directory:
        Path(directory, "mol.xyz").write_text(geometry, encoding="ascii")
        result = subprocess.run(
            command, cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding="utf-8", errors="replace",
            env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
        )

    energy = re.search(r"TOTAL ENERGY\s+-?\d+\.\d+\s+Eh", result.stdout)
    if error is None:
        passed = result.returncode == 0 and energy is not None
    else:
        passed = (
            result.returncode > 0 and "[ERROR]" in result.stdout
            and error in result.stdout and energy is None
        )
    if not passed:
        expectation = f"error {error!r}" if error else "successful calculation with a finite energy"
        raise RuntimeError(f"Expected {expectation} from {command!r}, got exit {result.returncode}\n{result.stdout}")


def main(method):
    check_run(method, WATER)
    check_run(method, WATER, ("--uhf", "-2"), "Number of unpaired electrons must be non-negative")
    if "--gfnff" in method:
        # The force field has no orbital occupations to constrain this spin input.
        check_run(method, WATER, ("--uhf", "10"))
        return

    check_run(method, WATER, ("--chrg", "9"), "Molecular charge exceeds the total number of valence electrons")
    spin_error = "Number of unpaired electrons exceeds the number of valence electrons for this charge"
    check_run(method, WATER, ("--uhf", "10"), spin_error)
    check_run(method, PROTON, ("--chrg", "1", "--uhf", "1"), spin_error)
    check_run(method, PROTON, ("--chrg", "1"))
    check_run(method, HYDROXYL, ("--uhf", "1"))


if __name__ == "__main__":
    main(sys.argv[1:])
