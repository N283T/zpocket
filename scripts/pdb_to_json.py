#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["gemmi"]
# ///
"""Convert PDB/mmCIF to zpocket JSON input format (SoA layout).

Usage:
    ./scripts/pdb_to_json.py input.pdb > atoms.json
    ./scripts/pdb_to_json.py input.cif > atoms.json
    ./scripts/pdb_to_json.py input.pdb -o output.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import gemmi

# fpocket-compatible vdW radii (Å) — same values used in zpocket's periodic_table.zig.
# Hard-coded here (not using gemmi's built-in radii) for exact consistency with Zig side.
VDW_RADII: dict[int, float] = {
    1: 1.20,   # H
    6: 1.70,   # C
    7: 1.55,   # N
    8: 1.52,   # O
    9: 1.47,   # F
    15: 1.80,  # P
    16: 1.80,  # S
    17: 1.75,  # Cl
    34: 1.90,  # Se
    35: 1.85,  # Br
    53: 1.98,  # I
}

DEFAULT_VDW = 1.70  # carbon-like default


def get_vdw_radius(atomic_number: int) -> float:
    """Return vdW radius matching zpocket's periodic_table.zig values."""
    return VDW_RADII.get(atomic_number, DEFAULT_VDW)


def convert_structure(path: Path) -> dict:
    """Read a PDB/mmCIF file and return zpocket SoA JSON dict."""
    try:
        st = gemmi.read_structure(str(path))
    except (RuntimeError, ValueError) as e:
        print(f"Error: cannot parse '{path.name}': {e}", file=sys.stderr)
        sys.exit(1)

    st.remove_hydrogens()
    st.remove_waters()

    x_vals: list[float] = []
    y_vals: list[float] = []
    z_vals: list[float] = []
    vdw_vals: list[float] = []
    bfactor_vals: list[float] = []
    atom_name_vals: list[str] = []
    residue_name_vals: list[str] = []
    chain_id_vals: list[str] = []
    residue_num_vals: list[int] = []
    element_vals: list[int] = []

    for model in st:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    el = atom.element
                    if el.atomic_number == 0:
                        continue  # skip unknown elements

                    x_vals.append(round(atom.pos.x, 3))
                    y_vals.append(round(atom.pos.y, 3))
                    z_vals.append(round(atom.pos.z, 3))
                    vdw_vals.append(get_vdw_radius(el.atomic_number))
                    bfactor_vals.append(round(atom.b_iso, 2))
                    # Trim whitespace from atom names (PDB format pads to 4 chars)
                    atom_name_vals.append(atom.name.strip())
                    residue_name_vals.append(residue.name.strip())
                    chain_id_vals.append(chain.name.strip())
                    residue_num_vals.append(residue.seqid.num)
                    element_vals.append(el.atomic_number)
        break  # first model only

    return {
        "atoms": {
            "x": x_vals,
            "y": y_vals,
            "z": z_vals,
            "vdw_radius": vdw_vals,
            "bfactor": bfactor_vals,
            "atom_name": atom_name_vals,
            "residue_name": residue_name_vals,
            "chain_id": chain_id_vals,
            "residue_num": residue_num_vals,
            "element": element_vals,
        }
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert PDB/mmCIF to zpocket JSON input format"
    )
    parser.add_argument("input", type=Path, help="Input PDB or mmCIF file")
    parser.add_argument(
        "-o", "--output", type=Path, default=None,
        help="Output JSON file (default: stdout)"
    )
    args = parser.parse_args()

    if not args.input.exists():
        print(f"Error: {args.input} not found", file=sys.stderr)
        sys.exit(1)

    data = convert_structure(args.input)

    atom_count = len(data["atoms"]["x"])
    if atom_count == 0:
        print(
            f"Error: no atoms extracted from '{args.input.name}' "
            "(after removing hydrogens and waters)",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"Converted {atom_count} atoms from {args.input.name}", file=sys.stderr)

    json_str = json.dumps(data, separators=(",", ":"))

    if args.output:
        try:
            args.output.write_text(json_str)
        except OSError as e:
            print(f"Error: cannot write to '{args.output}': {e}", file=sys.stderr)
            sys.exit(1)
        print(f"Written to {args.output}", file=sys.stderr)
    else:
        print(json_str)


if __name__ == "__main__":
    main()
