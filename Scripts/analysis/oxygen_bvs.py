# CCkit 功能说明：计算周期结构中各氧位点的键价和，并输出算术平均值。
"""Use pymatgen to report signed and absolute oxygen bond-valence sums."""

import argparse
import math
from pathlib import Path
from statistics import fmean

from pymatgen.analysis.bond_valence import calculate_bv_sum
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar


def oxygen_bond_valences(structure: Structure, cutoff: float) -> list[tuple[int, float]]:
    """Return zero-based oxygen indices and signed BVS using neighbors within cutoff in Å."""
    if not structure.is_ordered:
        raise ValueError("All sites must have a single, fully occupied species")

    indices = [index for index, site in enumerate(structure) if site.specie.symbol == "O"]
    if not indices:
        raise ValueError("Structure contains no oxygen atoms")

    oxygen_sites = [structure[index] for index in indices]
    neighbor_lists = structure.get_all_neighbors(cutoff, sites=oxygen_sites)
    results = []
    for index, site, neighbors in zip(indices, oxygen_sites, neighbor_lists):
        try:
            bvs = calculate_bv_sum(site, neighbors)
        except KeyError as error:
            raise ValueError(
                f"Missing bond-valence parameter for {error} at oxygen site {index}"
            ) from error
        results.append((index, bvs))
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="Calculate bond-valence sums for all oxygen sites.")
    parser.add_argument("input", type=Path, help="Structure file, such as POSCAR, CONTCAR or CIF")
    parser.add_argument(
        "--cutoff", type=float, default=4.0,
        help="Periodic neighbor search radius in Angstrom (default: 4.0)",
    )
    parser.add_argument(
        "-o", "--output",
        help="Text report (default: <input-stem>_oxygen_bvs.txt beside the input)",
    )
    args = parser.parse_args()

    if not math.isfinite(args.cutoff) or args.cutoff <= 0:
        parser.error("--cutoff must be finite and positive")

    input_path = args.input.expanduser().absolute()
    if not input_path.is_file():
        parser.error(f"Structure file not found: {input_path}")
    output = input_path.with_name(f"{input_path.stem}_oxygen_bvs.txt")
    if args.output is not None:
        output = Path(args.output).expanduser()
        if not output.is_absolute() and not any(sep in args.output for sep in ("/", "\\")):
            output = input_path.parent / output
    output = output.absolute()

    try:
        input_name = input_path.name.upper()
        if "POSCAR" in input_name or "CONTCAR" in input_name or input_name.endswith(".VASP"):
            poscar = Poscar.from_file(input_path, check_for_potcar=False, read_velocities=False)
            if not poscar.true_names:
                raise ValueError("Supply a POSCAR or CONTCAR with element symbols")
            structure = poscar.structure
        else:
            structure = Structure.from_file(input_path)
        results = oxygen_bond_valences(structure, args.cutoff)
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(f"Cannot analyze {input_path}: {error}")

    mean_bvs = fmean(bvs for _, bvs in results)
    mean_absolute_bvs = fmean(abs(bvs) for _, bvs in results)
    report = [
        f"# input {input_path}",
        f"# cutoff_A {args.cutoff:g}",
        "# bvs_unit valence units",
        f"# oxygen_sites {len(results)}",
        f"# mean_bvs {mean_bvs:.8f}",
        f"# mean_abs_bvs {mean_absolute_bvs:.8f}",
        "# atom_index_0_based\tbvs\tabs_bvs",
    ]
    report.extend(f"{index}\t{bvs:.8f}\t{abs(bvs):.8f}" for index, bvs in results)
    try:
        if output.exists() and output.samefile(input_path):
            parser.error("Output must differ from the input structure file")
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text("\n".join(report) + "\n", encoding="utf-8")
    except OSError as error:
        parser.error(f"Cannot write {output}: {error}")

    print(f"Analyzed {len(results)} oxygen sites with a {args.cutoff:g} Angstrom cutoff.")
    print(f"Mean BVS: {mean_bvs:.8f} v.u.")
    print(f"Mean |BVS|: {mean_absolute_bvs:.8f} v.u.")
    print(f"Report: {output}")


if __name__ == "__main__":
    main()
