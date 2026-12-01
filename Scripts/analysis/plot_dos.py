# CCkit 功能说明：独立绘制总态密度或投影态密度，支持真空对齐和占据态带中心。
"""Plot total or projected density of states on a Fermi- or vacuum-referenced axis."""

from __future__ import annotations

import argparse
import gzip
import re
import shutil
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass, field
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Iterator, TextIO

import matplotlib
import numpy as np

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


SITE = re.compile(r"([A-Z][a-z]?)([1-9]\d*)?")
PDOS_FILE = re.compile(r"PDOS_(.+?)(?:_(UP|DW|DOWN))?\.dat", re.IGNORECASE)
ANGULAR = re.compile(r"(\d*)([spdfghi])(.*)")
COMPACT_PROJECTION = re.compile(r"([A-Z][a-z]?)(\d+[spdfghi])")
DOS_COLORS = (
    "#00A693", "#A36AF5", "#ED5A8C", "#288CF2", "#E1770B", "#5D9D2C",
    "#E04146", "#36A66F", "#5859DF", "#CB8B00", "#C94FB3", "#008FC4",
    "#A26E45", "#EC744A", "#7B41CA", "#369F8E",
)


@dataclass(frozen=True)
class Spectrum:
    energy: np.ndarray
    spins: np.ndarray  # Physical up/down values, shape (one or two spins, N).


@dataclass
class DosData:
    total: Spectrum | None = None
    projections: dict[str, dict[str, Spectrum]] = field(default_factory=dict)
    principal_resolved: bool = False


@contextmanager
def open_text(path: Path) -> Iterator[TextIO]:
    """Read either a plain text file or a gzip-compressed copy."""
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as handle:
        yield handle


def uncompressed_name(path: Path) -> str:
    return path.name[:-3] if path.suffix.lower() == ".gz" else path.name


def available_files(directory: Path) -> dict[str, Path]:
    """Index a single directory, preferring text over a duplicate .gz file."""
    if not directory.is_dir():
        return {}
    files = sorted(directory.iterdir(), key=lambda path: (path.suffix.lower() == ".gz", path.name))
    index = {}
    for path in files:
        if path.is_file():
            index.setdefault(uncompressed_name(path).lower(), path)
    return index


def validate_energy(energy: np.ndarray) -> None:
    if len(energy) < 2 or not np.isfinite(energy).all() or not (np.diff(energy) > 0).all():
        raise ValueError("Expected at least two finite, strictly increasing energy points.")


def normalize_orbital(orbital: str) -> str:
    """Unify LOBSTER and VASPKIT spellings without discarding principal shells."""
    orbital = re.sub(r"[\s_\^{}]", "", orbital.lower())
    match = ANGULAR.fullmatch(orbital)
    if not match:
        raise ValueError(f"Invalid orbital {orbital!r}; use s, p, d, 4d, dz2, 4dz2, etc.")
    principal, angular, component = match.groups()
    if angular == "d":
        component = {"x2": "x2-y2", "x2y2": "x2-y2", "3z2-r2": "z2"}.get(component, component)
    return principal + angular + component


def orbital_matches(request: str, name: str) -> bool:
    """An unspecified n or component matches all members of that shell."""
    req_n, req_l, req_component = ANGULAR.fullmatch(request).groups()
    n, angular, component = ANGULAR.fullmatch(name).groups()
    return req_l == angular and (not req_n or req_n == n) and (not req_component or req_component == component)


def orbital_shell(name: str) -> str:
    """Return the principal and angular labels, e.g. 4d for 4dxy."""
    principal, angular, _ = ANGULAR.fullmatch(name).groups()
    return principal + angular


def element(site: str) -> str:
    return SITE.fullmatch(site)[1]


def is_vaspkit_dos(name: str) -> bool:
    return name.lower() == "tdos.dat" or PDOS_FILE.fullmatch(name) is not None


def resolve_dos(
    folders: list[Path], explicit: Path | None, *, vaspkit_only: bool = False,
) -> list[Path]:
    """Use one DOS source directory. Never combine projections from separate runs."""
    if explicit is not None:
        if explicit.is_file():
            if vaspkit_only and not is_vaspkit_dos(uncompressed_name(explicit)):
                raise ValueError("--align-vacuum requires unshifted VASPKIT PDOS_*.dat or TDOS.dat.")
            match = PDOS_FILE.fullmatch(uncompressed_name(explicit))
            if match is None or match[2] is None:
                return [explicit]
            files = available_files(explicit.parent)
            return [explicit, *(path for path in files.values() if path != explicit
                     and (other := PDOS_FILE.fullmatch(uncompressed_name(path))) is not None
                     and other[1].lower() == match[1].lower()
                     and other[2] is not None and (other[2].upper() == "UP") != (match[2].upper() == "UP"))]
        if not explicit.is_dir():
            raise ValueError(f"DOS path not found: {explicit}")
        folders = [explicit, explicit / "dos"]
    indexes = [available_files(folder) for folder in dict.fromkeys(folders)]
    if not vaspkit_only:
        for files in indexes:
            for name in ("doscar.lobster", "doscar.lso.lobster"):
                if name in files:
                    return [files[name]]
    for files in indexes:
        if any(PDOS_FILE.fullmatch(name) for name in files):
            return [path for name, path in files.items() if is_vaspkit_dos(name)]
    if vaspkit_only:
        for files in indexes:
            if "tdos.dat" in files:
                return [files["tdos.dat"]]
        raise ValueError(
            f"No VASPKIT PDOS_*.dat or TDOS.dat found in {explicit or folders[0]}. "
            "Set 'SET_FERMI_ENERGY_ZERO .FALSE.' in ~/.vaspkit and select the exported files."
        )
    for files in indexes:
        for name in ("doscar", "tdos.dat"):
            if name in files:
                return [files[name]]
    if explicit is not None:
        raise ValueError(f"No supported DOS in {explicit}.")
    return []


def spectrum(energy: np.ndarray, spins: np.ndarray) -> Spectrum:
    """Keep each DOS channel on its own validated, unresampled energy grid."""
    values = np.atleast_2d(spins)
    validate_energy(energy)
    if values.shape not in {(1, len(energy)), (2, len(energy))} or not np.isfinite(values).all():
        raise ValueError("Invalid DOS values or spin dimensions.")
    return Spectrum(energy, values)


def read_lobster_dos(path: Path, site_names: dict[int, str], shift: float) -> DosData:
    """Read LOBSTER's self-labelled DOS blocks without needing a structure file.

    The energy column of the DOS and each projection is already relative to E_F.
    The atomic numbers and orbital names in each block identify its projections.
    """
    from ase.data import chemical_symbols

    with open_text(path) as handle:
        first = handle.readline().split()
        if not first:
            raise ValueError("Empty LOBSTER DOSCAR.")
        atom_count = int(first[0])
        if atom_count < max(site_names, default=0):
            raise ValueError("The LOBSTER DOSCAR has fewer atoms than the COHP labels require.")
        description = list(islice(handle, 4))
        if len(description) != 4 or "lobster" not in description[-1].lower():
            raise ValueError("Expected a LOBSTER DOSCAR header.")
        header = handle.readline().split()
        count = int(header[2])
        if count < 2:
            raise ValueError("Expected at least two DOS rows.")
        table = np.loadtxt(list(islice(handle, count)), ndmin=2)
        if len(table) != count or table.shape[1] not in (3, 5):
            raise ValueError("Incomplete or unsupported LOBSTER total DOS block.")
        nspin = 2 if table.shape[1] == 5 else 1
        data = DosData(total=spectrum(table[:, 0] - shift, table[:, 1:1 + nspin].T), principal_resolved=True)
        for index in range(1, atom_count + 1):
            line = next((row for row in handle if row.strip()), "")
            if not line:
                if index == 1:  # A total-only DOS file is usable.
                    break
                raise ValueError(f"Missing DOS block for atom {index}.")
            fields = line.split(";")
            points = int(fields[0].split()[2])
            names = [normalize_orbital(name) for name in fields[-1].split()] if len(fields) > 1 else []
            table = np.loadtxt(list(islice(handle, points)), ndmin=2)
            if points < 2 or table.shape != (points, 1 + nspin * len(names)) or len(set(names)) != len(names):
                raise ValueError(f"Unexpected orbital columns for atom {index}.")
            match = re.search(r"\bZ\s*=\s*(\d+)", line)
            site = site_names.get(index, f"A{index}")
            if match is not None:
                symbol = chemical_symbols[int(match[1])]
                if index in site_names and element(site) != symbol:
                    raise ValueError(f"COHP lists {site}, but DOS atom {index} is {symbol}. Check atom order.")
                site = f"{symbol}{index}"
            data.projections[site] = {
                name: spectrum(table[:, 0] - shift, table[:, 1 + offset * nspin:1 + (offset + 1) * nspin].T)
                for offset, name in enumerate(names)
            }
    return data


def doscar_header(handle: TextIO) -> tuple[int, float]:
    """Read the point count and raw Fermi energy from VASP's DOSCAR header."""
    fields = next(islice(handle, 5, 6), "").split()
    if len(fields) < 4:
        raise ValueError("Incomplete VASP DOSCAR header.")
    points, fermi = int(fields[2]), float(fields[3])
    if points < 2 or not np.isfinite(fermi):
        raise ValueError("Invalid VASP DOSCAR point count or Fermi energy.")
    return points, fermi


def doscar_reference(path: Path) -> tuple[np.ndarray, float]:
    """Read only the total DOS energy grid and Fermi value to check a VASPKIT export."""
    try:
        with open_text(path) as handle:
            points, fermi = doscar_header(handle)
            energy = np.loadtxt(islice(handle, points), usecols=0, ndmin=1)
        if len(energy) != points:
            raise ValueError("The VASP DOSCAR total DOS block is incomplete.")
        validate_energy(energy)
        return energy, fermi
    except (OSError, ValueError, EOFError) as error:
        raise ValueError(f"Cannot read the bulk DOS reference from {path}: {error}") from error


def read_vasp_dos(path: Path, site_names: dict[int, str], fermi: float | None) -> DosData:
    """Read VASP DOS with ASE and use the explicit DOSCAR Fermi energy."""
    from ase.calculators.vasp import VaspDos
    from ase.calculators.vasp.vasp_data import PDOS_orbital_names_and_DOSCAR_column
    from ase.io import read

    if fermi is None:
        with open_text(path) as handle:
            _, fermi = doscar_header(handle)
    if path.suffix.lower() == ".gz":
        # ASE VaspDos takes a filename and opens it as plain text.
        with TemporaryDirectory(prefix="cckit-dos-") as directory:
            expanded = Path(directory) / "DOSCAR"
            with gzip.open(path, "rb") as source, expanded.open("wb") as target:
                shutil.copyfileobj(source, target)
            dos = VaspDos(str(expanded), efermi=fermi)
    else:
        dos = VaspDos(str(path), efermi=fermi)
    data = DosData(total=spectrum(dos.energy, dos.dos))
    # Use ASE's parsed layout and orbital map. The array stays in VASP atom order
    # even when ASE found an ase-sort.dat in the command's working directory.
    site_dos = getattr(dos, "_site_dos", np.empty(0))
    if site_dos.ndim != 3 or not len(site_dos):
        return data
    if len(site_dos) < max(site_names, default=0):
        raise ValueError("The VASP DOSCAR has fewer projected atoms than the COHP labels require.")
    columns = PDOS_orbital_names_and_DOSCAR_column.get(site_dos.shape[1], {})
    if len(data.total.spins) == 2:
        orbitals = {name[:-3]: [index, columns[name[:-3] + "-down"]]
                    for name, index in columns.items() if name.endswith("-up")}
    else:
        orbitals = {name: [index] for name, index in columns.items()
                    if not name.endswith(("-x", "-y", "-z", "-up", "-down", "+", "-"))}
    if not orbitals:
        return data
    names = dict(site_names)
    folders = [path.parent]
    if path.parent.name.lower() == "dos":
        folders.append(path.parent.parent)
    for folder in folders:
        files = available_files(folder)
        structure = files.get("poscar") or files.get("contcar")
        if structure is None:
            continue
        symbols = read(structure, format="vasp").get_chemical_symbols()
        if len(symbols) != len(site_dos) or any(
            symbols[index - 1] != element(site) for index, site in names.items()
        ):
            raise ValueError(f"Structure {structure} does not match the DOS and COHP atom order.")
        names = {index: f"{symbol}{index}" for index, symbol in enumerate(symbols, 1)}
        break
    for index, rows in enumerate(site_dos, 1):
        site = names.get(index, f"A{index}")
        data.projections[site] = {normalize_orbital(name): spectrum(rows[0], rows[indices])
                                  for name, indices in orbitals.items()}
    return data


def physical_down(values: np.ndarray) -> np.ndarray:
    """Undo mirroring of a VASPKIT down channel before spin summation."""
    return -values if values.sum() < 0 else values


def owner_name(owner: str, site_names: dict[int, str]) -> str:
    match = re.fullmatch(r"[Aa]([1-9]\d*)", owner)
    if match:
        return site_names.get(int(match[1]), f"A{match[1]}")
    if SITE.fullmatch(owner):
        return owner
    return owner.upper()


def vaspkit_grid_matches(exported: np.ndarray, original: np.ndarray) -> bool:
    """Compare a VASPKIT grid to the original, allowing for text rounding."""
    return exported.shape == original.shape and np.allclose(exported, original, atol=1e-4, rtol=0)


def read_vaspkit_dos(
    paths: list[Path], site_names: dict[int, str], shift: float, *,
    reference: tuple[np.ndarray, float] | None = None,
) -> DosData:
    """Read VASPKIT TDOS and labelled single, paired, or user projection tables."""
    data = DosData()
    projections = defaultdict(dict)
    for path in paths:
        try:
            with open_text(path) as handle:
                names = handle.readline().strip().lstrip("#").split()
                table = np.loadtxt(handle, ndmin=2)
            if len(names) != table.shape[1] or not names or not names[0].lower().startswith("energy"):
                raise ValueError("Expected a VASPKIT Energy header matching the data columns.")
            raw_energy = table[:, 0]
            if reference is not None:
                bulk_grid, bulk_fermi = reference
                if (not vaspkit_grid_matches(raw_energy, bulk_grid)
                        and vaspkit_grid_matches(raw_energy, bulk_grid - bulk_fermi)):
                    raise ValueError(
                        "The energy grid has already been shifted to E_F = 0. "
                        "Set 'SET_FERMI_ENERGY_ZERO .FALSE.' in ~/.vaspkit and re-export."
                    )
            energy = raw_energy - shift
            if uncompressed_name(path).lower() == "tdos.dat":
                if table.shape[1] not in (2, 3):
                    raise ValueError("Expected one or two spin columns in TDOS.dat.")
                spins = table[:, 1:].T.copy()
                if len(spins) == 2:
                    spins[1] = physical_down(spins[1])
                data.total = spectrum(energy, spins)
                continue
            file_match = PDOS_FILE.fullmatch(uncompressed_name(path))
            if file_match is None:
                raise ValueError("Expected PDOS_<element or atom>[_UP/_DW].dat.")
            file_owner, file_spin = file_match.groups()
            for name, values in zip(names[1:], table[:, 1:].T):
                owner, orbital, spin = file_owner, name, file_spin
                if file_owner.upper() == "USER":
                    match = re.fullmatch(r"(.+?)[_:-]([^_:-]+?)(?:[_-](UP|DW|DOWN))?", name, re.IGNORECASE)
                    if match is None:
                        raise ValueError(f"Cannot identify atom and orbital in PDOS_USER column {name!r}.")
                    owner, orbital, spin = match.groups()
                    spin = spin or file_spin
                owner = owner_name(owner, site_names)
                orbital = "total" if orbital.lower() in {"tot", "total"} else normalize_orbital(orbital)
                spin = "down" if spin and spin.upper() != "UP" else "up" if spin else "single"
                values = physical_down(values) if spin == "down" else values
                channels = projections[(owner, orbital)]
                # Explicit per-element/atom tables take precedence over overlapping USER columns.
                if spin in channels and file_owner.upper() == "USER":
                    continue
                channels[spin] = spectrum(energy, values)
        except (ValueError, IndexError, OSError, EOFError) as error:
            raise ValueError(f"Cannot read VASPKIT DOS from {path}: {error}") from error
    for (owner, orbital), channels in projections.items():
        if {"up", "down"} <= channels.keys():
            up, down = channels["up"], channels["down"]
            if not same_grid(up, down):
                raise ValueError(f"Spin grids differ for {owner}:{orbital}.")
            curve = spectrum(up.energy, np.vstack((up.spins, down.spins)))
        elif "single" in channels:
            curve = channels["single"]
        else:
            raise ValueError(f"Missing UP or DW counterpart for {owner}:{orbital}.")
        data.projections.setdefault(owner, {})[orbital] = curve
    return data


def read_dos(paths: list[Path], site_names: dict[int, str], fermi: float | None) -> DosData:
    try:
        name = uncompressed_name(paths[0]).lower()
        if name in ("doscar.lobster", "doscar.lso.lobster"):
            return read_lobster_dos(paths[0], site_names, fermi or 0.0)
        if name == "doscar":
            return read_vasp_dos(paths[0], site_names, fermi)
        return read_vaspkit_dos(paths, site_names, fermi or 0.0)
    except (OSError, ValueError, IndexError, StopIteration, EOFError) as error:
        raise ValueError(f"Cannot use DOS source {paths[0]}: {error}") from error


def read_vacuum_dos(
    paths: list[Path], site_names: dict[int, str], shift: float, bulk_cutoff: float | None,
) -> tuple[DosData, float | None]:
    """Shift the raw DOS and cutoff to vacuum zero, falling back to the DOSCAR Fermi energy."""
    doscar = available_files(paths[0].parent).get("doscar")
    reference = doscar_reference(doscar) if doscar is not None else None
    data = read_vaspkit_dos(paths, site_names, shift, reference=reference)
    if bulk_cutoff is None and reference is not None:
        original_grid, original_fermi = reference
        aligned_grid = original_grid - shift
        curves = [curve for orbitals in data.projections.values() for curve in orbitals.values()]
        if data.total is not None:
            curves.append(data.total)
        if all(vaspkit_grid_matches(curve.energy, aligned_grid) for curve in curves):
            bulk_cutoff = original_fermi
    cutoff = bulk_cutoff - shift if bulk_cutoff is not None else None
    if cutoff is not None and not np.isfinite(cutoff):
        raise ValueError("The vacuum-aligned Fermi energy or VBM must be finite.")
    return data, cutoff


def same_grid(first: Spectrum, second: Spectrum) -> bool:
    return first.energy.shape == second.energy.shape and np.allclose(first.energy, second.energy, atol=1e-6, rtol=0)


def sum_spectra(curves: list[Spectrum]) -> Spectrum:
    first = curves[0]
    if any(not same_grid(first, curve) or first.spins.shape != curve.spins.shape for curve in curves[1:]):
        raise ValueError("Cannot sum DOS curves on different energy grids or with different spin dimensions.")
    return Spectrum(first.energy, np.sum([curve.spins for curve in curves], axis=0))


def projection_groups(data: DosData, owner: str) -> list[dict[str, Spectrum]]:
    """Use a direct projection or the available site projections for an element."""
    if owner in data.projections:
        return [data.projections[owner]]
    if SITE.fullmatch(owner) and owner == element(owner):
        return [orbs for site, orbs in data.projections.items()
                if SITE.fullmatch(site) and site != owner and element(site) == owner]
    return []


def get_projection(data: DosData, owner: str, orbital: str | None) -> Spectrum | None:
    """Prefer aggregate element columns to sums of the same atoms, avoiding double counting."""
    selected = []
    for orbs in projection_groups(data, owner):
        key = orbital or "total"
        if key in orbs:
            curves = [orbs[key]]
        else:
            matches = {name: curve for name, curve in orbs.items()
                       if name != "total" and (orbital is None or orbital_matches(orbital, name))}
            # A pre-summed shell already includes its individual components.
            curves = [curve for name, curve in matches.items()
                      if not any(other != name and orbital_matches(other, name) for other in matches)]
        if not curves:
            return None
        selected.extend(curves)
    return sum_spectra(selected) if selected else None


def dos_shell_spectra(orbitals: dict[str, Spectrum]) -> dict[str, Spectrum]:
    """Sum the reported components of each shell on one site or element."""
    groups = defaultdict(list)
    for name, curve in orbitals.items():
        if name != "total":
            groups[orbital_shell(name)].append(curve)
    return {shell: orbitals[shell] if shell in orbitals else sum_spectra(components)
            for shell, components in groups.items()}


def all_dos_projections(data: DosData, owners: list[str]) -> dict[str, Spectrum]:
    """Plot each available shell for the selected elements or sites."""
    curves = {}
    for owner in dict.fromkeys(owners):
        site = SITE.fullmatch(owner)
        targets = (owner, site[1]) if site else (owner,)
        for target in dict.fromkeys(targets):
            groups = [dos_shell_spectra(orbs) for orbs in projection_groups(data, target)]
            shells = sorted({shell for group in groups for shell in group})
            for shell in shells:
                site_spectra = [group[shell] for group in groups if shell in group]
                label = f"{target}:{shell}"
                if len(site_spectra) < len(groups):
                    label += f" ({len(site_spectra)}/{len(groups)} sites)"
                curves[label] = sum_spectra(site_spectra)
            if shells:
                break
    return curves


def dos_curves(
    data: DosData, explicit: list[str], suggested: list[tuple[str, str | None]], site_names: dict[int, str],
    all_orbitals: bool = False,
) -> dict[str, Spectrum]:
    """Choose requested PDOS or infer projections from the plotted COHP endpoints."""
    curves = {}
    if explicit:
        for request in explicit:
            if request.lower() == "total" and data.total is not None:
                curves["Total DOS"] = data.total
                continue
            owner, separator, orbital = request.partition(":")
            owner = owner_name(owner, site_names)
            orbital = normalize_orbital(orbital) if separator else None
            curve = get_projection(data, owner, orbital)
            if curve is None:
                raise ValueError(f"DOS projection {request!r} is unavailable; use --list to see the input columns.")
            curves[f"{owner}:{orbital}" if orbital else owner] = curve
        return curves
    if all_orbitals and (curves := all_dos_projections(data, [owner for owner, _ in suggested])):
        return curves
    for owner, orbital in suggested:
        candidates = [(owner, orbital)]
        if not data.principal_resolved and orbital and orbital[0].isdigit():
            # VASP projections omit n, so an automatic label must omit it as well.
            candidates.append((owner, orbital.lstrip("0123456789")))
        site = SITE.fullmatch(owner)
        if site and owner != site[1]:
            candidates.extend((site[1], item) for _, item in candidates.copy())
        for symbol, item in candidates:
            if (curve := get_projection(data, symbol, item)) is not None:
                curves[f"{symbol}:{item}" if item else symbol] = curve
                break
    if not curves and data.total is not None:
        return {"Total DOS": data.total}
    if not curves:
        for owner in data.projections:
            if (curve := get_projection(data, owner, None)) is not None:
                curves[owner] = curve
    if not curves:
        raise ValueError("The DOS input has no usable total or projected DOS columns.")
    return curves


def energy_window(
    curves: list[Spectrum], requested: list[float] | None, *, option: str = "--energy-range",
) -> tuple[float, float]:
    """Default to the common part of the near-Fermi window without extrapolation."""
    lower = max(float(curve.energy[0]) for curve in curves)
    upper = min(float(curve.energy[-1]) for curve in curves)
    if lower >= upper:
        raise ValueError(f"The selected energy grids for {option} do not overlap. Check the input energy references.")
    if requested is not None:
        start, stop = requested
        if not np.isfinite(requested).all() or start >= stop or max(start, lower) >= min(stop, upper):
            raise ValueError(f"{option} must be finite, increasing, and intersect the available energy range.")
        return start, stop
    start, stop = max(lower, -10.0), min(upper, 8.0)
    return (start, stop) if start < stop else (lower, upper)


def spin_profiles(curve: Spectrum, mode: str) -> list[tuple[str, np.ndarray, str]]:
    if mode == "sum":
        return [("", curve.spins.sum(axis=0), "-")]
    if len(curve.spins) == 1:
        if mode in {"up", "down"}:
            raise ValueError("A selected file has one spin block; use --spin sum or separate.")
        return [("", curve.spins[0], "-")]
    up = (" ↑" if mode == "separate" else "", curve.spins[0], "-")
    down = (" ↓" if mode == "separate" else "", curve.spins[1], "--")
    return {"up": [up], "down": [down], "separate": [up, down]}[mode]


def clip_profile(
    energy: np.ndarray, values: np.ndarray, limits: tuple[float, float],
) -> tuple[np.ndarray, np.ndarray]:
    """Clip a plotted line to the visible energy interval, in eV."""
    lower = max(float(energy[0]), limits[0])
    upper = min(float(energy[-1]), limits[1])
    # Include the line at the viewport edges without using off-screen peaks to scale it.
    inside = (energy > lower) & (energy < upper)
    edges = np.interp([lower, upper], energy, values)
    return np.r_[lower, energy[inside], upper], np.r_[edges[0], values[inside], edges[1]]


def occupied_band_center(energy: np.ndarray, values: np.ndarray, cutoff: float = 0.0) -> float:
    """Return the first moment of pDOS up to the specified energy on the supplied axis."""
    if not energy[0] < cutoff <= energy[-1]:
        raise ValueError(f"The DOS must contain points below and reach the integration cutoff ({cutoff:g} eV).")
    grid, density = clip_profile(energy, values, (float(energy[0]), cutoff))
    widths = np.diff(grid)
    weight = 0.5 * widths * (density[:-1] + density[1:])
    occupied = float(weight.sum())
    if not np.isfinite(occupied) or occupied <= 0:
        raise ValueError("The selected projection has no positive occupied DOS weight.")
    # Integrate E * DOS exactly on each segment of the piecewise linear DOS.
    moment = grid[:-1] * weight + widths**2 * (density[:-1] + 2 * density[1:]) / 6
    return float(moment.sum() / occupied)


def band_center_lines(
    data: DosData, requests: list[str], site_names: dict[int, str], spin: str, *,
    cutoff: float | None = 0.0, cutoff_label: str = "E_F", reference: str = "E_F",
) -> list[str]:
    """Calculate occupied band centers for an element or a specific atom."""
    if cutoff is None:
        raise ValueError("--center with --align-vacuum requires --fermi EV, --vbm EV, "
                         "or a matching bulk DOSCAR beside the VASPKIT exports.")
    lines = []
    selections = {}
    for request in requests:
        owner, separator, name = request.partition(":")
        if not separator:
            match = COMPACT_PROJECTION.fullmatch(request)
            if not match:
                raise ValueError(f"Invalid --center projection {request!r}. Use O2p, O:p, or O4:2p.")
            owner, name = match.groups()
        owner, name = owner_name(owner, site_names), normalize_orbital(name)
        selections[(owner, name)] = request
    for (owner, name), request in selections.items():
        curve = get_projection(data, owner, name)
        if curve is None:
            hint = "Use --list to see the available DOS projections."
            if not data.principal_resolved and name[0].isdigit():
                hint = f"For DOS without principal quantum numbers, use --center {owner}:{name.lstrip('0123456789')}."
            raise ValueError(f"DOS projection {request!r} for --center is unavailable. {hint}")
        for suffix, values, _ in spin_profiles(curve, spin):
            try:
                center = occupied_band_center(curve.energy, values, cutoff)
            except ValueError as error:
                raise ValueError(f"Cannot calculate the band center of {owner}:{name}{suffix}: {error}") from error
            lines.append(f"Occupied band center | {owner}:{name}{suffix}: {center:+.4f} eV vs {reference} "
                         f"(DOS: {curve.energy[0]:.3f} eV to {cutoff_label} at {cutoff:g} eV)")
    return lines


def dos_owners(data: DosData) -> list[tuple[str, str | None]]:
    """Group available projections by element and keep unnamed sites separate."""
    owners = {}
    for name in data.projections:
        site = SITE.fullmatch(name)
        owner = site[1] if site is not None and site[1] != "A" else name
        owners[owner] = None
    return list(owners.items())


def add_dos_options(parser: argparse.ArgumentParser) -> None:
    """Add options shared by DOS-only and combined COHP/DOS plots."""
    edge = parser.add_mutually_exclusive_group()
    edge.add_argument("--fermi", "--dos-fermi", dest="dos_fermi", type=float, metavar="EV",
                      help="Raw bulk Fermi energy in eV. Sets the DOS zero by default, or marks E_F and "
                           "sets the metallic band-center cutoff with --align-vacuum")
    edge.add_argument("--vbm", type=float, metavar="EV",
                      help="Raw bulk VBM in eV. With --align-vacuum, mark E_VBM and use it "
                           "as the semiconductor band-center cutoff")
    parser.add_argument("--align-vacuum", type=float, nargs=2, metavar=("E_VAC", "V_INT"),
                        help="Set DOS vacuum zero using the slab vacuum and interior potentials in eV, "
                             "in that order. Requires unshifted VASPKIT exports")
    parser.add_argument("--pdos", action="append", default=[], metavar="SITE:ORBITAL",
                        help="DOS projection, e.g. Zr:d, Zr2:dz2, O:p, or total (repeatable)")
    parser.add_argument("--center", action="append", default=[], metavar="PROJECTION",
                        help="Report an occupied pDOS band center, e.g. O2p, O:p, or O4:2p (repeatable)")
    parser.add_argument("--spin", choices=("sum", "up", "down", "separate"), default="sum",
                        help="Select spin display (default: physical sum)")


def vacuum_offset(
    levels: list[float] | None, fermi: float | None, vbm: float | None,
) -> float | None:
    """Return the slab vacuum-to-interior offset used to shift bulk DOS energies."""
    if any(value is not None and not np.isfinite(value) for value in (fermi, vbm)):
        raise ValueError("--fermi and --vbm must be finite.")
    if levels is None:
        if vbm is not None:
            raise ValueError("--vbm requires --align-vacuum.")
        return None
    vacuum, interior = levels
    offset = vacuum - interior
    if not np.isfinite(offset):
        raise ValueError("--align-vacuum requires finite energies and a finite difference.")
    return offset


def load_dos(
    paths: list[Path], site_names: dict[int, str], offset: float | None, fermi: float | None, vbm: float | None,
) -> tuple[DosData, float | None]:
    """Read the selected DOS and return its cutoff on the plotted energy axis."""
    if offset is None:
        return read_dos(paths, site_names, fermi), 0.0
    return read_vacuum_dos(paths, site_names, offset, vbm if vbm is not None else fermi)


def print_dos_inventory(sources: list[Path], data: DosData) -> None:
    """Show the total DOS spin count and the projection selectors available in the input."""
    print("DOS: " + ", ".join(map(str, sources)))
    if data.total is not None:
        print(f"  total ({len(data.total.spins)} spin block(s))")
    for owner, orbitals in data.projections.items():
        if orbitals:
            print(f"  {owner}: {', '.join(orbitals)}")


def print_vacuum_alignment(offset: float, cutoff: float | None, cutoff_label: str) -> None:
    """Report the energy shift and the aligned band edge or Fermi energy."""
    print(f"DOS vacuum alignment: subtract {offset:+.6f} eV (E_vac - V_int) from the bulk DOS energy.")
    if cutoff is not None:
        print(f"Bulk {cutoff_label} relative to vacuum: {cutoff:+.6f} eV")


def plot_output_path(destination: Path | None, folder: Path, default_name: str) -> Path:
    """Resolve a figure path, using the source folder for a bare filename."""
    path = destination.expanduser() if destination is not None else Path(default_name)
    if path.parent == Path("."):
        path = folder / path
    path = path.with_suffix(".png") if not path.suffix else path
    if path.suffix.lower() not in {".png", ".pdf", ".svg"}:
        raise ValueError("--output must use .png, .pdf, or .svg.")
    return path.resolve()


def legend_entries(curves: dict[str, Spectrum], spin: str) -> int:
    """Count lines after applying the spin selection."""
    if spin == "separate":
        return sum(len(curve.spins) for curve in curves.values())
    return len(curves)


def spectrum_layout(entries: int, metric_count: int) -> tuple[int, float]:
    """Return the legend column count and figure height in inches."""
    columns = 2 if entries > 6 else 1
    height = 5.3 + 0.19 * ((entries + columns - 1) // columns)
    if metric_count:
        height += 0.20 * metric_count + 0.12
    return columns, height


def plot_spectra(
    axis: Axes, curves: dict[str, Spectrum], limits: tuple[float, float], spin: str,
    colors: tuple[str, ...], *, shade: bool = False,
) -> float:
    """Draw spectra with energy on the vertical axis and return the visible horizontal peak."""
    peak = 0.0
    for index, (label, curve) in enumerate(curves.items()):
        color = colors[index % len(colors)]
        for suffix, values, style in spin_profiles(curve, spin):
            visible_energy, visible_values = clip_profile(curve.energy, values, limits)
            if shade:
                axis.fill_betweenx(visible_energy, 0, visible_values, color=color, alpha=0.14, linewidth=0)
            axis.plot(visible_values, visible_energy, label=label + suffix, color=color,
                      linestyle=style, linewidth=2.175)
            peak = max(peak, float(np.max(np.abs(visible_values))))
    return peak


def format_spectrum_axis(axis: Axes, limits: tuple[float, float], columns: int) -> None:
    """Set common energy limits, guide styling, and legend layout."""
    axis.axvline(0, color="#A0AAB8", linewidth=0.8, zorder=1)
    axis.set_ylim(*limits)
    for spine in axis.spines.values():
        spine.set_color("#A0AAB8")
    axis.tick_params(direction="in", color="#A0AAB8", labelcolor="#293446")
    axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=8, frameon=False,
                ncol=columns, columnspacing=0.9, handlelength=1.8)


def draw_dos_panel(
    axis: Axes, curves: dict[str, Spectrum], limits: tuple[float, float], spin: str, columns: int, *,
    vacuum_aligned: bool = False, cutoff: float | None = None, cutoff_label: str = "E_F",
    show_energy_label: bool = True,
) -> None:
    """Draw total or projected DOS with the selected energy reference and guides."""
    plot_spectra(axis, curves, limits, spin, DOS_COLORS, shade=vacuum_aligned)
    if vacuum_aligned:
        axis.set_ylabel(r"$E - E_{\mathrm{vac}}$ (eV)")
        guides = [(0.0, r"$E_{\mathrm{vac}}$", "-")]
        if cutoff is not None:
            edge_label = r"E_{\mathrm{VBM}}" if cutoff_label == "E_VBM" else r"E_{\mathrm{F}}"
            if abs(cutoff) <= 1e-6:
                guides[0] = (0.0, r"$E_{\mathrm{vac}} = " + edge_label + "$", "-")
            else:
                guides.append((cutoff, "$" + edge_label + "$", "--"))
        for level, label, linestyle in guides:
            if limits[0] <= level <= limits[1]:
                axis.axhline(level, color="#606B7B", linewidth=0.9, linestyle=linestyle, zorder=1)
                below = level > sum(limits) / 2
                axis.annotate(label, (0.98, level), xycoords=axis.get_yaxis_transform(),
                              xytext=(0, -3 if below else 3), textcoords="offset points",
                              ha="right", va="top" if below else "bottom", fontsize=9, color="#293446")
    else:
        axis.axhline(0, color="#606B7B", linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
        if show_energy_label:
            axis.set_ylabel(r"$E - E_{\mathrm{F}}$ (eV)")
    format_spectrum_axis(axis, limits, columns)
    projected = any(label != "Total DOS" for label in curves)
    axis.set_title("Projected density of states" if projected else "Total density of states", fontsize=11)
    axis.set_xlabel("pDOS" if projected else "DOS")


def draw_dos(
    curves: dict[str, Spectrum], limits: tuple[float, float], spin: str, title: str | None,
    metric_lines: list[str], *, vacuum_aligned: bool, cutoff: float | None, cutoff_label: str,
) -> Figure:
    """Create a single-panel DOS figure."""
    from matplotlib import pyplot as plt

    footer = "\n".join(line.replace(" (DOS:", "\n(DOS:", 1) for line in metric_lines)
    columns, height = spectrum_layout(legend_entries(curves, spin), len(footer.splitlines()))
    figure, axis = plt.subplots(figsize=(4.7, height), constrained_layout=True)
    figure.set_facecolor("white")
    draw_dos_panel(axis, curves, limits, spin, columns, vacuum_aligned=vacuum_aligned,
                   cutoff=cutoff, cutoff_label=cutoff_label)
    if title:
        figure.suptitle(title)
    if footer:
        figure.supxlabel(footer, fontsize=9, color="#293446", linespacing=1.35)
    return figure


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", default=Path("."),
                        help="DOS file or calculation directory (default: current directory)")
    add_dos_options(parser)
    parser.add_argument("--orbital", choices=("all",),
                        help="Plot all available element or site orbital shells")
    parser.add_argument("--energy-range", type=float, nargs=2, metavar=("MIN", "MAX"),
                        help="Window in eV on the plotted energy axis (default: -10 to 8 eV "
                             "within the data, or -14 to 0 eV for vacuum alignment)")
    parser.add_argument("--list", action="store_true", help="List available DOS projections without drawing")
    parser.add_argument("--title", help="Figure title")
    parser.add_argument("-o", "--output", type=Path,
                        help="Figure path (PNG by default). Bare filenames go beside the selected DOS files")
    parser.add_argument("--dpi", type=int, default=600, help="Raster output resolution (default: 600)")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    if args.dpi <= 0:
        parser.error("--dpi must be positive.")
    matplotlib.use("Agg")
    try:
        offset = vacuum_offset(args.align_vacuum, args.dos_fermi, args.vbm)
        input_path = args.input.expanduser().resolve()
        if not (input_path.is_file() or input_path.is_dir()):
            raise ValueError(f"DOS path not found: {input_path}")
        if input_path.is_file():
            sources = resolve_dos([input_path.parent], input_path, vaspkit_only=offset is not None)
        else:
            sources = resolve_dos([input_path, input_path / "dos", input_path / "cohp"], None,
                                  vaspkit_only=offset is not None)
        if not sources:
            raise ValueError(f"No supported DOS in {input_path}, dos/, or cohp/.")
        site_names: dict[int, str] = {}
        data, cutoff = load_dos(sources, site_names, offset, args.dos_fermi, args.vbm)
        if args.list:
            print_dos_inventory(sources, data)
            return

        suggested = dos_owners(data) if args.orbital == "all" or data.total is None else []
        curves = dos_curves(data, args.pdos, suggested, site_names, all_orbitals=args.orbital == "all")
        cutoff_label = "E_VBM" if args.vbm is not None else "E_F"
        metrics = []
        if args.center:
            metrics = band_center_lines(data, args.center, site_names, args.spin, cutoff=cutoff,
                                        cutoff_label=cutoff_label, reference="E_vac" if offset is not None else "E_F")

        requested = args.energy_range
        if requested is None and offset is not None:
            requested = [-14.0, 0.0]
        limits = energy_window(list(curves.values()), requested)
        default_name = "dos_vacuum.png" if offset is not None else "dos.png"
        destination = plot_output_path(args.output, sources[0].parent, default_name)
        if destination in {source.resolve() for source in sources}:
            raise ValueError("Plot output must differ from the input files.")
        figure = draw_dos(curves, limits, args.spin, args.title, metrics, vacuum_aligned=offset is not None,
                          cutoff=cutoff, cutoff_label=cutoff_label)
        destination.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(destination, dpi=args.dpi)
        print("DOS: " + ", ".join(map(str, sources)))
        print("DOS curves: " + ", ".join(curves))
        if offset is not None:
            print_vacuum_alignment(offset, cutoff, cutoff_label)
        for line in metrics:
            print(line)
        print(f"Saved: {destination}")
    except (ImportError, OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
