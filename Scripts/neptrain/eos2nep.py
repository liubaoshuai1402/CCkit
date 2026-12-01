# CCkit 功能说明：整理 EOS 体积扫描的副本，并导出供 NEP 单点评估的扩展 XYZ。
"""Copy selected VASP files from V-prefixed directories and export their final geometries."""

import argparse
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory


REQUIRED_FILES = ("INCAR", "CONTCAR", "POSCAR", "OUTCAR")
OUTPUT_NAME = "eos-nep-valid"
XYZ_NAME = "CONTCAR.xyz"


def prepare_validation_set(root: Path, output_dir: Path) -> list[Path]:
    """Build an independent EOS validation directory and return its XYZ paths."""
    from ase.io import ParseError, read, write

    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"Output already exists: {output_dir}. Move it before retrying.")

    volume_dirs = sorted(
        (path for path in root.iterdir() if path.name.startswith("V") and path.is_dir()),
        key=lambda path: path.name,
    )
    if not volume_dirs:
        raise ValueError(f"No V-prefixed calculation directories found in {root}")

    missing = [
        directory / filename
        for directory in volume_dirs
        for filename in REQUIRED_FILES
        if not (directory / filename).is_file()
    ]
    if missing:
        paths = "\n".join(f"  {path}" for path in missing)
        raise FileNotFoundError(f"Required EOS files are missing:\n{paths}")

    # Publish the directory only after every copy and conversion succeeds.
    with TemporaryDirectory(prefix=f".{OUTPUT_NAME}-", dir=output_dir.parent) as temp_dir:
        staged_output = Path(temp_dir) / OUTPUT_NAME
        staged_output.mkdir()
        for source_dir in volume_dirs:
            target_dir = staged_output / source_dir.name
            target_dir.mkdir()
            for filename in REQUIRED_FILES:
                shutil.copy2(source_dir / filename, target_dir / filename)

            try:
                atoms = read(target_dir / "CONTCAR", index=0, format="vasp")
                if len(atoms) == 0:
                    raise ValueError("Structure contains no atoms.")
                # Export geometry for single-point energies. The original
                # selective-dynamics flags remain in the copied CONTCAR.
                write(
                    target_dir / XYZ_NAME,
                    atoms,
                    format="extxyz",
                    columns=["symbols", "positions"],
                    write_results=False,
                )
            except (OSError, ParseError, ValueError, IndexError, RuntimeError) as error:
                raise ValueError(f"Could not convert {source_dir / 'CONTCAR'}: {error}") from error

        if output_dir.exists() or output_dir.is_symlink():
            raise FileExistsError(f"Output already exists: {output_dir}. Move it before retrying.")
        staged_output.rename(output_dir)

    return [output_dir / directory.name / XYZ_NAME for directory in volume_dirs]


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="cckit eos2nep",
        description=(
            "Copy INCAR, CONTCAR, POSCAR and OUTCAR from each V-prefixed child directory "
            f"to ./{OUTPUT_NAME}/ and export CONTCAR.xyz for NEP energy evaluation."
        ),
    )
    parser.parse_args()

    try:
        root = Path.cwd()
        output_dir = root / OUTPUT_NAME
        xyz_paths = prepare_validation_set(root, output_dir)
    except ImportError as error:
        parser.error(f"ASE is required to convert CONTCAR: {error}")
    except (OSError, ValueError) as error:
        parser.error(str(error))

    print(f"Prepared {len(xyz_paths)} EOS calculation folders in {output_dir}")
    for path in xyz_paths:
        print(f"  {path}")


if __name__ == "__main__":
    main()
