import argparse
import hashlib
import json

import Bio
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sasa_reference(path, probe_radius, sphere_points):
    structure = PDBParser(QUIET=True).get_structure("synthetic", path)
    ShrakeRupley(probe_radius=probe_radius, n_points=sphere_points).compute(
        structure, level="A"
    )
    atoms = list(structure.get_atoms())
    return {
        "biopython_version": Bio.__version__,
        "numpy_version": np.__version__,
        "algorithm": "Bio.PDB.SASA.ShrakeRupley",
        "input_sha256": file_sha256(path),
        "probe_radius_angstrom": probe_radius,
        "sphere_points": sphere_points,
        "total_sasa_angstrom2": sum(atom.sasa for atom in atoms),
        "atoms": [
            {
                "serial_number": atom.serial_number,
                "element": atom.element,
                "sasa_angstrom2": atom.sasa,
            }
            for atom in atoms
        ],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("pdb", help="PDB structure used for the reference")
    parser.add_argument("--probe-radius", type=float, default=1.4)
    parser.add_argument("--sphere-points", type=int, default=960)
    arguments = parser.parse_args()
    print(
        json.dumps(
            sasa_reference(
                arguments.pdb, arguments.probe_radius, arguments.sphere_points
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
