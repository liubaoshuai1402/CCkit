# CCkit 功能说明：沿指定晶格轴扩胞并加入真空，生成用于计算真空能级的 POSCAR。
"""Build a VASP slab at the lower cell boundary with vacuum above it."""

import argparse
import math
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.io.formats import UnknownFileTypeError


def build_vacuum_slab(atoms: Atoms, axis: int, repeats: int, vacuum: float) -> Atoms:
    """Repeat along one lattice axis, leaving the total gap in Angstrom above the slab."""
    if len(atoms) == 0:
        raise ValueError("The input structure contains no atoms")
    if not np.isfinite(atoms.cell).all() or np.linalg.matrix_rank(atoms.cell) != 3:
        raise ValueError("The input structure must have a finite, nondegenerate 3D cell")
    if not np.isfinite(atoms.positions).all():
        raise ValueError("The input structure contains non-finite coordinates")

    unit_cell = atoms.copy()
    unit_cell.wrap(pbc=tuple(index == axis for index in range(3)))
    factors = [1, 1, 1]
    factors[axis] = repeats
    slab = unit_cell.repeat(factors)

    # Size the cell using the total normal gap, then place the lowest layer at zero.
    slab.center(vacuum=vacuum / 2, axis=axis)
    bottom_fraction = slab.get_scaled_positions(wrap=False)[:, axis].min()
    slab.translate(-bottom_fraction * slab.cell[axis])

    # ASE repeats one cell at a time. Group copies of each atom to keep the
    # original POSCAR species blocks and carry selective dynamics with them.
    atom_order = np.arange(len(slab)).reshape(repeats, len(atoms)).T.ravel()
    return slab[atom_order]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Repeat a bulk structure and write a POSCAR with vacuum above the slab.",
    )
    parser.add_argument("input", type=Path, help="Input structure file (reads the first frame)")
    parser.add_argument("axis", choices=("a", "b", "c"), help="Lattice axis to repeat")
    parser.add_argument("repeats", type=int, help="Positive number of copies along that axis")
    parser.add_argument(
        "vacuum",
        type=float,
        help="Total vacuum gap between periodic slab images, in Angstrom",
    )
    parser.add_argument(
        "-o", "--output",
        help="New POSCAR path. Bare names go beside the input (default: POSCAR_slab).",
    )
    args = parser.parse_args()

    if args.repeats < 1:
        parser.error("repeats must be a positive integer")
    if not math.isfinite(args.vacuum) or args.vacuum <= 0:
        parser.error("vacuum must be a finite positive thickness in Angstrom")

    input_path = args.input.expanduser().absolute()
    if not input_path.is_file():
        parser.error(f"Input structure not found: {input_path}")
    axis_index = ("a", "b", "c").index(args.axis)
    try:
        atoms = read(input_path, index=0, do_not_split_by_at_sign=True)
        slab = build_vacuum_slab(atoms, axis_index, args.repeats, args.vacuum)
    except (OSError, ValueError, RuntimeError, IndexError, UnknownFileTypeError) as error:
        parser.error(f"Cannot build a slab from {input_path}: {error}")

    output_name = args.output or "POSCAR_slab"
    output_path = Path(output_name).expanduser()
    if not output_path.is_absolute() and not any(sep in output_name for sep in ("/", "\\")):
        output_path = input_path.parent / output_path

    try:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        stream = output_path.open("x", encoding="utf-8")
        try:
            with stream:
                write(stream, slab, format="vasp", direct=True)
        except BaseException:
            output_path.unlink(missing_ok=True)
            raise
    except FileExistsError:
        parser.error(f"Output already exists: {output_path.absolute()}")
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(f"Cannot write {output_path.absolute()}: {error}")

    print(f"Built a {len(slab)}-atom slab with {args.repeats} copies along {args.axis}.")
    print(f"Total vacuum gap: {args.vacuum:g} Angstrom")
    print(f"Output: {output_path.absolute()}")


if __name__ == "__main__":
    main()
