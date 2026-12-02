# CCkit 功能说明：整理 NEB 图像副本，并导出供 NEP 单点评估的扩展 XYZ。
"""Copy selected files from numbered NEB directories and export their geometries."""

import argparse
import re
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory


OUTPUT_NAME = "neb-nep-valid"
XYZ_NAME = "CONTCAR.xyz"


def prepare_validation_set(root: Path, output_dir: Path) -> list[tuple[Path, str, str | None]]:
    """Return each exported XYZ path, its structure source, and the copied energy filename."""
    from ase.io import ParseError, read, write

    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"Output already exists: {output_dir}. Move it before retrying.")

    image_dirs = sorted(
        (
            path for path in root.iterdir()
            if re.fullmatch(r"[0-9]{2,}", path.name) and path.is_dir()
        ),
        key=lambda path: (int(path.name), path.name),
    )
    if not image_dirs:
        raise ValueError(f"No numbered NEB image directories found in {root}")

    prepared = []
    # Publish the result only after all images have been prepared successfully.
    with TemporaryDirectory(prefix=f".{OUTPUT_NAME}-", dir=output_dir.parent) as temp_dir:
        staged_output = Path(temp_dir) / OUTPUT_NAME
        staged_output.mkdir()
        for image_dir in image_dirs:
            contcar = image_dir / "CONTCAR"
            poscar = image_dir / "POSCAR"
            structure = contcar if contcar.is_file() and contcar.stat().st_size > 0 else poscar
            if not structure.is_file() or structure.stat().st_size == 0:
                raise FileNotFoundError(f"No non-empty CONTCAR or POSCAR in {image_dir}")

            target_dir = staged_output / image_dir.name
            target_dir.mkdir()
            if poscar.is_file():
                shutil.copy2(poscar, target_dir / "POSCAR")
            shutil.copy2(structure, target_dir / "CONTCAR")

            energy_filename = None
            for filename in ("OUTCAR", "vasprun.xml"):
                energy_path = image_dir / filename
                if energy_path.is_file():
                    shutil.copy2(energy_path, target_dir / filename)
                    energy_filename = filename
                    break

            try:
                # Read at the source so ASE can resolve element names from
                # neighboring VASP files if the structure uses VASP 4 format.
                atoms = read(structure, index=0, format="vasp")
                if len(atoms) == 0:
                    raise ValueError("Structure contains no atoms.")
                write(
                    target_dir / XYZ_NAME,
                    atoms,
                    format="extxyz",
                    columns=["symbols", "positions"],
                    write_results=False,
                )
            except (OSError, ParseError, ValueError, IndexError, RuntimeError) as error:
                raise ValueError(f"Could not convert {structure}: {error}") from error

            prepared.append((output_dir / image_dir.name / XYZ_NAME, structure.name, energy_filename))

        if output_dir.exists() or output_dir.is_symlink():
            raise FileExistsError(f"Output already exists: {output_dir}. Move it before retrying.")
        staged_output.rename(output_dir)

    return prepared


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="cckit neb2nep",
        description=(
            f"Prepare numbered NEB images from the current directory under ./{OUTPUT_NAME}/. "
            "Export CONTCAR.xyz using POSCAR if CONTCAR is missing or empty. "
            "Copy OUTCAR if present, otherwise copy vasprun.xml if present."
        ),
    )
    parser.parse_args()

    try:
        root = Path.cwd()
        output_dir = root / OUTPUT_NAME
        prepared = prepare_validation_set(root, output_dir)
    except ImportError as error:
        parser.error(f"ASE is required to export NEB structures: {error}")
    except (OSError, ValueError) as error:
        parser.error(str(error))

    print(f"Prepared {len(prepared)} NEB image folders in {output_dir}")
    for path, source_name, energy_filename in prepared:
        energy_note = f"{energy_filename} copied" if energy_filename else "no OUTCAR or vasprun.xml"
        print(f"  {path} (from {source_name}, {energy_note})")


if __name__ == "__main__":
    main()
