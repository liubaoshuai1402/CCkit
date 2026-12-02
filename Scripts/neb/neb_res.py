# CCkit 功能说明：直接汇总 VASP NEB 的能量、受力、收敛和结构轨迹。
"""Analyze numbered NEB images with ASE, SciPy and Matplotlib."""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from io import TextIOWrapper
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ase import Atoms
from ase.geometry import find_mic
from ase.io import ParseError, read, write
from ase.io.formats import open_with_compression
from ase.io.vasp_parsers.vasp_outcar_parsers import Energy, PositionsAndForces, build_chunk
from matplotlib.figure import Figure
from scipy.interpolate import CubicHermiteSpline, PchipInterpolator


NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?")
MAX_FORCE = re.compile(r"^\s*(?:(?:NEB|NEBCELL):\s*)?FORCES:\s*max atom,\s*RMS\b", re.I)
SOLID_STATE = re.compile(r"\bLNEBCELL\s*=\s*\.?T", re.I)
SPLINE_SUBDIVISIONS = 20


@dataclass
class Image:
    """Geometry, energy and force history, and diagnostics from the last ionic step."""

    directory: Path
    atoms: Atoms
    history: np.ndarray
    forces: np.ndarray
    tangent_force: float
    cell_distances: tuple[float, float] | None
    solid_state: bool
    stress: float
    magnetization: float


def numbers(line: str) -> list[float]:
    """Extract numeric fields in the optional NEB diagnostics."""
    return [float(value.replace("D", "E").replace("d", "e")) for value in NUMBER.findall(line)]


def constrained_forces(atoms: Atoms, forces: np.ndarray) -> np.ndarray:
    """Apply the structure's selective-dynamics constraints to a copy of the forces."""
    constrained = forces.copy()
    for constraint in atoms.constraints:
        constraint.adjust_forces(atoms, constrained)
    return constrained


def read_image(directory: Path) -> Image:
    """Read completed OUTCAR steps, retaining full force vectors only for the last step."""
    structure = next(
        (path for name in ("CONTCAR", "POSCAR")
         if (path := directory / name).is_file() and path.stat().st_size > 0),
        None,
    )
    outcar = next(
        (path for name in ("OUTCAR", "OUTCAR.gz", "OUTCAR.bz2")
         if (path := directory / name).is_file() and path.stat().st_size > 0),
        None,
    )
    if structure is None or outcar is None:
        raise ValueError(f"{directory}: expected CONTCAR or POSCAR and a non-empty OUTCAR (.gz/.bz2 accepted)")
    atoms = read(structure, index=0, format="vasp")
    if not len(atoms) or not np.isfinite(atoms.positions).all() or not np.isfinite(atoms.cell).all():
        raise ValueError(f"Invalid structure in {structure}")

    energy_parser = Energy()
    force_parser = PositionsAndForces(header={"natoms": len(atoms)})
    history = []
    solid_state = False
    with TextIOWrapper(open_with_compression(str(outcar), "rb"), encoding="utf-8", errors="replace") as stream:
        while True:
            try:
                chunk = build_chunk(stream)
            except StopIteration:
                break

            step = len(history) + 1
            try:
                energy = energy_parser.parse(len(chunk) - 5, chunk)["energy"]
            except (IndexError, ValueError) as error:
                raise ValueError(f"{outcar}: invalid energy for ionic step {step}: {error}") from error
            force_header = next(
                (index for index, line in enumerate(chunk) if "TOTAL-FORCE" in line and "POSITION" in line),
                None,
            )
            if force_header is None:
                raise ValueError(f"{outcar}: no force table for ionic step {step}")
            closing_row = force_header + len(atoms) + 2
            if closing_row >= len(chunk) or set(chunk[closing_row].strip()) != {"-"}:
                raise ValueError(f"{outcar}: force table does not match the atom count in {structure}")
            try:
                forces = force_parser.parse(force_header, chunk)["forces"]
            except (IndexError, ValueError) as error:
                raise ValueError(f"{outcar}: invalid force table for ionic step {step}: {error}") from error
            if not np.isfinite(energy) or not np.isfinite(forces).all():
                raise ValueError(f"{outcar}: non-finite energy or forces in ionic step {step}")

            # ASE parses the standard OUTCAR data but does not expose these VTST diagnostics.
            maximum = tangent = cell_tangent = stress = magnetization = np.nan
            cell_distances = None
            for line in chunk:
                text = line.strip().lower()
                if MAX_FORCE.match(line):
                    values = numbers(line)
                    if len(values) >= 2:
                        maximum = values[-2]
                elif text.startswith("neb: projections"):
                    values = numbers(line)
                    if len(values) >= 2:
                        tangent = values[-1]
                elif text.startswith("nebcell: projections"):
                    solid_state = True
                    values = numbers(line)
                    if len(values) >= 2:
                        cell_tangent = values[-1]
                elif text.startswith("nebcell: distance"):
                    solid_state = True
                    values = numbers(line)
                    if len(values) >= 3:
                        cell_distances = values[-3], values[-2]
                elif text.startswith("stress total and by dimension"):
                    values = numbers(line)
                    if len(values) >= 2:
                        stress = values[-1]
                elif text.startswith("number of electron") and "magnetization" in text:
                    values = numbers(text.partition("magnetization")[2])
                    if len(values) == 1:
                        magnetization = values[0]
                elif text.startswith("lnebcell") and SOLID_STATE.search(line):
                    solid_state = True

            if not np.isfinite(maximum):
                maximum = float(np.linalg.norm(constrained_forces(atoms, forces), axis=1).max())
            if not np.isfinite(maximum) or maximum < 0:
                raise ValueError(f"{outcar}: invalid maximum force in ionic step {step}")
            history.append((energy, maximum))

    if not history:
        raise ValueError(f"No completed ionic steps in {outcar}")
    return Image(
        directory, atoms, np.asarray(history), forces,
        cell_tangent if solid_state else tangent, cell_distances, solid_state, stress, magnetization,
    )


def path_coordinates(images: list[Image], alt_dist: bool, solid_state: bool) -> tuple[np.ndarray, np.ndarray]:
    """Return cumulative distances and signed tangent forces in increasing image order."""
    reference = images[0].atoms
    for image in images[1:]:
        if not np.array_equal(image.atoms.numbers, reference.numbers):
            raise ValueError(f"{image.directory}: inconsistent atom count or order")
        if not solid_state and not np.allclose(image.atoms.cell, reference.cell, rtol=1e-6, atol=1e-6):
            raise ValueError(f"{image.directory}: cell differs from image 00, but no SS-NEB distances were found")

    tangent_forces = np.array([image.tangent_force for image in images])
    if solid_state:
        interior_distances = [image.cell_distances for image in images[1:-1]]
        if any(pair is None for pair in interior_distances):
            raise ValueError("SS-NEB requires NEBCELL distances in the last ionic step of each interior image")
        distances = [pair[0] for pair in interior_distances] + [interior_distances[-1][1]]
        for index in (0, -1):
            if not np.isfinite(tangent_forces[index]):
                tangent_forces[index] = 0.0  # Standalone endpoint runs do not print a cell tangent.
    else:
        segments = [
            find_mic(
                right.atoms.positions - left.atoms.positions, cell=reference.cell, pbc=reference.pbc,
            )[0]
            for left, right in zip(images, images[1:])
        ]
        distances = []
        for left, right, displacement in zip(images, images[1:], segments):
            if alt_dist:
                mean_force = (left.forces + right.forces) / 2
                mean_force[np.all(np.abs(displacement) < 1e-12, axis=1)] = 0.0
                norm = np.linalg.norm(mean_force)
                if norm <= 1e-12:
                    raise ValueError(f"{left.directory.name}/{right.directory.name}: zero mean force for --alt-dist")
                distances.append(abs(np.vdot(mean_force, displacement)) / norm)
            else:
                distances.append(np.linalg.norm(displacement))

        for index, displacement in ((0, segments[0]), (-1, segments[-1])):
            length = np.linalg.norm(displacement)
            if length > 1e-12:
                image = images[index]
                tangent_forces[index] = np.vdot(constrained_forces(image.atoms, image.forces), displacement) / length

    steps = np.asarray(distances)
    if not np.isfinite(steps).all() or np.any(steps <= 1e-12):
        raise ValueError("Adjacent images must have finite, positive path distances")
    return np.r_[0.0, np.cumsum(steps)], tangent_forces


def write_profile(
    output: Path,
    distances: np.ndarray,
    energies: np.ndarray,
    forces: np.ndarray,
    suffix: str = "",
    *,
    normalized: bool = False,
) -> tuple[str, float]:
    """Write the energy profile, spline and extrema, then return spline method and barrier."""
    index = np.arange(len(distances))
    np.savetxt(
        output / f"neb{suffix}.dat", np.column_stack((index, distances, energies, forces, index)),
        fmt=("%3d", "%14.8f", "%14.8f", "%14.8f", "%3d"),
    )
    if np.isfinite(forces).all():
        spline = CubicHermiteSpline(distances, energies, -forces, extrapolate=False)
        method = "force-based cubic Hermite spline"
    else:
        spline = PchipInterpolator(distances, energies, extrapolate=False)
        method = "energy-only PCHIP (tangent force unavailable)"
    derivative = spline.derivative()
    segments = np.linspace(distances[:-1], distances[1:], SPLINE_SUBDIVISIONS, endpoint=False)
    points = np.r_[segments.T.ravel(), distances[-1]]
    np.savetxt(
        output / f"spline{suffix}.dat",
        np.column_stack((np.interp(points, distances, index), points, spline(points), -derivative(points))),
        fmt="%.8f",
    )
    roots = derivative.roots(extrapolate=False)
    roots = np.unique(roots[np.isfinite(roots) & (roots > distances[0]) & (roots < distances[-1])])
    with (output / f"exts{suffix}.dat").open("w", encoding="utf-8") as handle:
        for number, root in enumerate(roots, start=1):
            handle.write(
                f"Extremum {number} found at image {np.interp(root, distances, index):.6f} "
                f"with energy: {float(spline(root)):.8f}\n"
            )

    figure = Figure(figsize=(7.5, 4.5), layout="constrained")
    axis = figure.subplots()
    axis.plot(points, spline(points), label="Spline")
    axis.plot(distances, energies, "o", label="NEB images")
    axis.set_xlabel("Reaction coordinate (Å/√N)" if normalized else "Reaction coordinate (Å)")
    axis.set_ylabel("Relative energy (eV/atom)" if normalized else "Relative energy (eV)")
    axis.legend(framealpha=1)
    figure.savefig(output / f"mep{suffix}.eps")
    return method, float(max(np.max(energies), np.max(spline(roots), initial=-np.inf)))


def write_convergence(image: Image, output: Path, plot_dir: Path) -> None:
    """Write ionic step, maximum force, E0 and relative E0 for one interior image."""
    energies, forces = image.history.T
    steps = np.arange(len(energies))
    changes = energies - energies[0]
    np.savetxt(
        output / "fe.dat",
        np.column_stack((steps, forces, energies, changes)),
        fmt=("%d", "%.8f", "%.8f", "%.8f"),
    )
    figure = Figure(figsize=(7, 6), layout="constrained")
    force_axis, energy_axis = figure.subplots(2, 1, sharex=True)
    force_axis.plot(steps, forces, "o-")
    force_axis.set_ylabel("Maximum force (eV/Å)")
    force_axis.set_title(f"Image {image.directory.name}")
    energy_axis.plot(steps, changes, "o-")
    energy_axis.set(xlabel="Ionic step (zero-based)", ylabel="Energy change (eV)")
    figure.savefig(plot_dir / f"vaspout{int(image.directory.name)}.eps")


def write_movies(images: list[Image], energies: np.ndarray, output: Path) -> None:
    """Write ASE trajectories and the legacy VASP movie with per-image cells."""
    frames = []
    symbols = [list(group) for _, group in groupby(images[0].atoms.get_chemical_symbols())]
    title = f"NCLASS={len(symbols)} ATOM=" + " ".join(group[0] for group in symbols)
    counts = " ".join(str(len(group)) for group in symbols)
    with (output / "movie.vasp").open("w", encoding="utf-8") as movie:
        for index, (image, energy) in enumerate(zip(images, energies)):
            frame = image.atoms.copy()
            frame.info.update(
                image=index, relative_energy_eV=float(energy), max_force_eV_per_A=float(image.history[-1, 1]),
            )
            frames.append(frame)
            image_output = output / image.directory.name
            write(image_output / "POSCAR.xyz", frame, format="extxyz", columns=["symbols", "positions"])
            header = f"F: {image.history[-1, 1]:.8f} ... E: {energy:.8f} {title}\n {counts}\nDirect\n"
            cell = "\n".join(" ".join(f"{value:.12f}" for value in row) for row in frame.cell)
            positions = "\n".join(
                " ".join(f"{value:.10f}" for value in row) + f" #{atom_index}"
                for atom_index, row in enumerate(frame.get_scaled_positions(), start=1)
            )
            body = f"\n1.0\n{cell}\n\n{positions}\n"
            (image_output / "POSCAR.vasp").write_text(header + body, encoding="utf-8")
            if index == 0:
                movie.write(header)
            movie.write(body)
    write(output / "movie.xyz", frames, format="extxyz", columns=["symbols", "positions"])
    with (output / "movie").open("w", encoding="utf-8") as handle:
        for frame in frames:
            write(handle, frame, format="vasp", direct=True)
    if all(np.allclose(frame.cell, frames[0].cell, rtol=1e-6, atol=1e-6) for frame in frames):
        write(output / "movie.XDATCAR", frames, format="vasp-xdatcar")


def publish_reports(staging: Path, root: Path) -> int:
    """Replace only generated report files after all analysis has succeeded."""
    files = sorted(path.relative_to(staging) for path in staging.rglob("*") if path.is_file())
    for path in files:
        target = root / path
        if target.is_dir() or target.parent.resolve() != target.parent:
            raise ValueError(f"Cannot write report to {target}")
        if target.parent.exists() and not target.parent.is_dir():
            raise ValueError(f"Report directory path is occupied: {target.parent}")
    for path in files:
        target = root / path
        target.parent.mkdir(exist_ok=True)
        (staging / path).replace(target)
    return len(files)


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="cckit neb-res",
        description="Analyze VASP NEB images in the current directory and write energy, force and structure reports.",
    )
    parser.add_argument(
        "--alt-dist", "-alt_dist", action="store_true",
        help="Project fixed-cell image displacements onto the mean force of each adjacent pair",
    )
    args = parser.parse_args()

    try:
        root = Path.cwd().resolve()
        directories = sorted(
            (path for path in root.iterdir() if re.fullmatch(r"[0-9]{2,}", path.name) and path.is_dir()),
            key=lambda path: int(path.name),
        )
        if len(directories) < 3 or [path.name for path in directories] != [
            f"{index:02d}" for index in range(len(directories))
        ]:
            raise ValueError("Expected at least three consecutive numbered image folders starting at 00.")

        images = [read_image(directory) for directory in directories]
        solid_state = any(image.solid_state for image in images)
        distances, tangent_forces = path_coordinates(images, args.alt_dist, solid_state)
        energies = np.array([image.history[-1, 0] for image in images])
        max_forces = np.array([image.history[-1, 1] for image in images])
        relative = energies - energies[0]
        indices = np.arange(len(images))

        with TemporaryDirectory(prefix=".neb-res-", dir=root) as temp_dir:
            staging = Path(temp_dir)
            plot_dir = staging / "vaspgr"
            plot_dir.mkdir()
            for image in images:
                (staging / image.directory.name).mkdir()
            np.savetxt(
                staging / "nebef.dat", np.column_stack((indices, max_forces, energies, relative)),
                fmt=("%4d", "%16.8f", "%16.8f", "%16.8f"),
            )
            method, barrier = write_profile(staging, distances, relative, tangent_forces)
            if solid_state:
                natoms = len(images[0].atoms)
                scale = np.sqrt(natoms)
                write_profile(
                    staging, distances / scale, relative / natoms, tangent_forces / scale, "ss", normalized=True,
                )
                np.savetxt(
                    staging / "nebefs.dat",
                    np.column_stack((
                        indices, max_forces, [image.stress for image in images],
                        [image.atoms.get_volume() for image in images],
                        [image.magnetization for image in images], relative,
                    )),
                    fmt=("%4d", "%16.8f", "%16.8f", "%16.8f", "%16.8f", "%16.8f"),
                    header=(
                        "Image  Max force (eV/A)  Projected stress by dimension (eV)  "
                        "Volume (A^3)  Magnetization  Relative E0 (eV)"
                    ),
                )
            write_movies(images, relative, staging)
            for image in images[1:-1]:
                write_convergence(image, staging / image.directory.name, plot_dir)
            count = publish_reports(staging, root)

        print(f"Wrote {count} reports in {root}")
        print(f"Interpolation: {method}")
        print(f"Forward barrier: {barrier:.6f} eV   Reverse barrier: {barrier - relative[-1]:.6f} eV")
        print("\nImage    Max force (eV/A)        E0 (eV)         Relative E0 (eV)")
        print((root / "nebef.dat").read_text(encoding="utf-8").rstrip())
        print("\nSpline extrema")
        print((root / "exts.dat").read_text(encoding="utf-8").strip() or "No interior extrema.")
    except (OSError, EOFError, IndexError, ParseError, ValueError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
