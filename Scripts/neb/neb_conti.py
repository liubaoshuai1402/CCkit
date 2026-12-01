# CCkit 功能说明：将编号 NEB 图像目录中的 CONTCAR 复制为同目录的 POSCAR。
"""Prepare numbered image directories in the current directory for a NEB restart."""

import argparse
import re
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="cckit neb-conti",
        description=(
            "Copy each non-empty CONTCAR to POSCAR in numbered image directories "
            "(00, 01, ...) directly under the current directory. Existing POSCARs "
            "at those paths are overwritten."
        ),
    )
    parser.parse_args()

    try:
        root = Path.cwd()
        image_dirs = sorted(
            (
                path for path in root.iterdir()
                if re.fullmatch(r"[0-9]{2,}", path.name) and path.is_dir()
            ),
            key=lambda path: (int(path.name), path.name),
        )
    except OSError as error:
        parser.exit(1, f"Could not scan the current directory: {error}\n")

    if not image_dirs:
        print(f"No numbered NEB image directories found in {root}.")
        return

    updated = []
    skipped = 0
    failed = 0
    for image_dir in image_dirs:
        source = image_dir / "CONTCAR"
        target = image_dir / "POSCAR"
        try:
            if not source.is_file():
                skipped += 1
                continue

            # Only replace POSCAR after a complete copy has been written.
            with TemporaryDirectory(prefix=".neb-conti-", dir=image_dir) as temp_dir:
                staged = Path(temp_dir) / "POSCAR"
                shutil.copyfile(source, staged)
                if staged.stat().st_size == 0:
                    print(f"Skipped empty CONTCAR: {source}", file=sys.stderr)
                    skipped += 1
                    continue
                staged.replace(target)
                updated.append(target)
        except OSError as error:
            print(f"Could not copy {source} to {target}: {error}", file=sys.stderr)
            failed += 1

    print(f"Updated {len(updated)} POSCAR file(s), skipped {skipped}, failed {failed}.")
    for path in updated:
        print(f"  {path}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
