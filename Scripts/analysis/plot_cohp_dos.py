# CCkit 功能说明：按键与轨道绘制 LOBSTER COHP 和 DOS，支持将 DOS 对齐到真空能级。
"""Plot atom-pair COHP alone or beside Fermi- or vacuum-referenced DOS."""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import matplotlib
import numpy as np

from plot_dos import (
    SITE,
    DosData,
    Spectrum,
    add_dos_options,
    available_files,
    band_center_lines,
    dos_curves,
    draw_dos_panel,
    element,
    energy_window,
    format_spectrum_axis,
    legend_entries,
    load_dos,
    normalize_orbital,
    open_text,
    orbital_matches,
    orbital_shell,
    plot_output_path,
    plot_spectra,
    print_dos_inventory,
    print_vacuum_alignment,
    resolve_dos,
    spectrum_layout,
    spin_profiles,
    vacuum_offset,
    validate_energy,
)

if TYPE_CHECKING:
    from matplotlib.figure import Figure


ATOM = r"([A-Z][a-z]?[1-9]\d*)(?:\[\s*-?\d+\s+-?\d+\s+-?\d+\s*\])?(?:\[([^\]]+)\])?"
BOND_LABEL = re.compile(rf"No\.(\d+):\s*{ATOM}\s*->\s*{ATOM}\s*\(([^)]+)\)")
COMPACT_SHELL_PAIR = re.compile(r"(\d+[spdfghi])(\d+[spdfghi])", re.IGNORECASE)
COHP_COLORS = (
    "#2785FF", "#F46535", "#9B5AFF", "#0FA66B", "#E6559E", "#C48400",
    "#00A0B7", "#E23A60", "#73A12C", "#5863DE", "#EB7E16", "#AA4DA8",
    "#008E83", "#C66D53", "#4478C4", "#D750C2",
)


@dataclass
class Bond:
    number: int
    sites: tuple[str, str]
    length: float
    total: int | None = None
    orbitals: dict[tuple[str, str], int] = field(default_factory=dict)


@dataclass(frozen=True)
class CohpData:
    energy: np.ndarray
    values: np.ndarray  # Shape (spin, energy, interaction); column 0 is Average.
    integrated: np.ndarray  # Cumulative ICOHP, with the same layout and raw sign.
    bonds: dict[int, Bond]


def resolve_cohp(folder: Path) -> Path:
    """Select a standard or uniquely named atom-pair COHPCAR in this calculation."""
    indexes = [available_files(folder), available_files(folder / "cohp")]
    for files in indexes:
        if "cohpcar.lobster" in files:
            return files["cohpcar.lobster"]
        if "cohpcar" in files:
            return files["cohpcar"]

    candidates = []
    for files in indexes:
        for name, path in files.items():
            if "cohp" not in name or Path(name).suffix not in {".lobster", ".lobser", ".dat", ".txt", ""}:
                continue
            with open_text(path) as handle:
                if "pcohp" in handle.readline(512).lower():
                    candidates.append(path)
    if len(candidates) == 1:
        return candidates[0]
    if candidates:
        options = ", ".join(str(path.relative_to(folder)) for path in candidates)
        raise ValueError(f"Several COHP files in {folder}: {options}. Specify --cohp FILE.")
    raise ValueError(f"No COHPCAR found in {folder} or its cohp/ directory.")


def read_cohp(path: Path) -> CohpData:
    """Read standard LOBSTER atom-pair data, retaining original No. labels.

    The header records original labels and orbital endpoints without a POSCAR.
    Older Cohpcar readers renumber bonds; this also supports extracted files.
    LOBSTER's COHP energy column is already relative to E_F.
    """
    try:
        with open_text(path) as handle:
            if "pcohp" not in handle.readline().lower():
                raise ValueError("Expected a standard LOBSTER pCOHP header.")
            size, nspin, points = map(int, handle.readline().split()[:3])
            if size < 2 or nspin not in (1, 2) or points < 2:
                raise ValueError("Invalid COHPCAR column, spin, or point count.")
            if handle.readline().strip().lower() != "average":
                raise ValueError("Expected the standard Average column before bond labels.")
            bonds: dict[int, Bond] = {}
            for column in range(1, size):
                label = handle.readline().strip()
                match = BOND_LABEL.fullmatch(label)
                if match is None:
                    raise ValueError(f"Unsupported atom-pair label: {label!r}.")
                number, left, left_orbital, right, right_orbital, length = match.groups()
                bond_id = int(number)
                sites = (left, right)
                distance = float(length)
                bond = bonds.setdefault(bond_id, Bond(bond_id, sites, distance))
                if not np.isfinite(distance) or bond.sites != sites or abs(bond.length - distance) > 1e-6:
                    raise ValueError(f"Inconsistent sites or distance for bond No.{number}.")
                if left_orbital and right_orbital:
                    orbitals = (normalize_orbital(left_orbital), normalize_orbital(right_orbital))
                    if orbitals in bond.orbitals:
                        raise ValueError(f"Duplicate orbital pair for bond No.{number}: {orbitals}.")
                    bond.orbitals[orbitals] = column
                elif left_orbital or right_orbital or bond.total is not None:
                    raise ValueError(f"Incomplete or duplicate column for bond No.{number}.")
                else:
                    bond.total = column
            table = np.loadtxt(handle, ndmin=2)
        if table.shape != (points, 1 + 2 * nspin * size) or not np.isfinite(table).all():
            raise ValueError("Numeric data do not match the COHPCAR header or contain non-finite values.")
        validate_energy(table[:, 0])
        columns = table[:, 1:].reshape(points, nspin, size, 2).transpose(1, 0, 2, 3)
        return CohpData(table[:, 0], columns[..., 0], columns[..., 1], bonds)
    except (ValueError, OSError, EOFError) as error:
        raise ValueError(f"Cannot read COHP from {path}: {error}") from error


def group_bonds(
    data: CohpData, pairs: list[str], numbers: list[int], per_bond: bool,
) -> dict[tuple[str, str, int | None], list[tuple[Bond, bool]]]:
    """Group by element pair by default, orienting orbital endpoints consistently."""
    if missing := set(numbers) - data.bonds.keys():
        raise ValueError(f"Unknown bond IDs {sorted(missing)}; use --list.")
    requested = [tuple(pair.split("-")) for pair in pairs]
    for pair in requested:
        if len(pair) != 2 or any(SITE.fullmatch(site) is None for site in pair):
            raise ValueError("--pair expects Element-Element or Site-Site (e.g. Zr-O or Zr2-O4).")
    groups = defaultdict(list)
    orientations = {}
    matched = set()
    for bond in data.bonds.values():
        if numbers and bond.number not in numbers:
            continue
        elements = tuple(map(element, bond.sites))
        canonical = tuple(sorted(elements))
        first = orientations.setdefault(canonical, elements)
        for pair in requested or [first]:
            left, right = bond.sites
            direct = pair[0] in (left, elements[0]) and pair[1] in (right, elements[1])
            reverse = pair[0] in (right, elements[1]) and pair[1] in (left, elements[0])
            if direct or reverse:
                label_sites = (bond.sites if direct else bond.sites[::-1]) if per_bond else pair
                key = (*label_sites, bond.number if per_bond else None)
                entry = (bond, not direct)
                if not any(existing.number == bond.number for existing, _ in groups[key]):
                    groups[key].append(entry)
                matched.add(pair)
    if not groups or set(requested) - matched:
        raise ValueError("A requested pair has no matching bonds; check --pair and --bond with --list.")
    return groups


def orbital_pair(value: str) -> tuple[str, str]:
    compact = COMPACT_SHELL_PAIR.fullmatch(value)
    parts = compact.groups() if compact else value.split("/" if "/" in value else "-")
    if len(parts) != 2:
        raise ValueError(f"Invalid orbital pair {value!r}. Use 4d2p, 4d/2p, or dx2-y2/px.")
    return normalize_orbital(parts[0]), normalize_orbital(parts[1])


def cohp_shell_columns(orbitals: dict[tuple[str, str], int]) -> dict[tuple[str, str], list[int]]:
    """Collect a bond's component columns by shell pair, using a stored sum if present."""
    groups = defaultdict(list)
    for (left, right), column in orbitals.items():
        groups[(orbital_shell(left), orbital_shell(right))].append(column)
    return {pair: [orbitals[pair]] if pair in orbitals else columns for pair, columns in groups.items()}


def cohp_curves(
    data: CohpData, groups: dict[tuple[str, str, int | None], list[tuple[Bond, bool]]],
    requests: list[str], aggregation: str, *, integrated: bool = False,
) -> tuple[dict[str, Spectrum], list[tuple[str, str | None]]]:
    """Combine bond columns into -COHP or cumulative -ICOHP."""
    curves = {}
    pdos_requests = []
    matched_requests = set()
    all_orbitals = requests == ["all"]
    source = data.integrated if integrated else data.values
    for (left, right, number), bonds in groups.items():
        oriented = [
            {(pair[::-1] if reverse else pair): column for pair, column in bond.orbitals.items()}
            for bond, reverse in bonds
        ]
        if all_orbitals:
            shell_columns = [cohp_shell_columns(entry) for entry in oriented]
            channels = sorted({pair for entry in shell_columns for pair in entry}) or [None]
        else:
            channels = [orbital_pair(item) for item in dict.fromkeys(requests)] or [None]
        for channel in channels:
            label = f"{left}–{right}"
            label += f" #{number}" if number is not None else ""
            contributors = len(bonds)
            if channel is None:
                if any(bond.total is None for bond, _ in bonds):
                    raise ValueError(f"{label} has no total COHP column; select --orbital d/p or all.")
                columns = [bond.total for bond, _ in bonds]
                if all_orbitals:
                    label += " total"
            elif all_orbitals:
                # Count bonds for the average, regardless of the number of components per bond.
                columns_per_bond = [entry[channel] for entry in shell_columns if channel in entry]
                columns = [column for bond_columns in columns_per_bond for column in bond_columns]
                contributors = len(columns_per_bond)
                label += " " + "/".join(channel)
            else:
                selections = [
                    {channel: entries[channel]} if channel in entries else
                    {pair: column for pair, column in entries.items()
                     if all(orbital_matches(wanted, actual) for wanted, actual in zip(channel, pair))}
                    for entries in oriented
                ]
                if not any(selections):
                    continue
                if any(selection.keys() != selections[0].keys() for selection in selections):
                    raise ValueError(f"{label} has inconsistent orbital coverage for {'/'.join(channel)}; "
                                     "select matching bonds or use --per-bond.")
                columns = [column for selection in selections for column in selection.values()]
                label += " " + "/".join(channel)
                matched_requests.add(channel)
            if len(bonds) > 1:
                count = str(contributors) if contributors == len(bonds) else f"{contributors}/{len(bonds)} bonds"
                label += f" ({aggregation} of {count})"
            factor = contributors if aggregation == "mean" else 1
            curves[label] = Spectrum(data.energy, -source[:, :, columns].sum(axis=2) / factor)
            pdos_requests.extend(zip((left, right), channel or (None, None)))
    if requests and not all_orbitals:
        unmatched = [request for request in requests if orbital_pair(request) not in matched_requests]
        if unmatched:
            raise ValueError(f"No COHP columns matched: {', '.join(unmatched)}. Use --list or reverse --pair order.")
    if not curves:
        raise ValueError("No COHP curves matched; inspect the available orbitals with --list.")
    return curves, list(dict.fromkeys(pdos_requests))


def icohp_lines(
    data: CohpData, groups: dict[tuple[str, str, int | None], list[tuple[Bond, bool]]],
    requests: list[str], aggregation: str, spin: str,
) -> list[str]:
    """Report cumulative -ICOHP at E_F for each requested orbital pair."""
    if not data.energy[0] <= 0 <= data.energy[-1]:
        raise ValueError("The COHPCAR energy grid must include E_F to evaluate --icohp.")
    pairs = ["/".join(orbital_pair(request)) for request in requests]
    curves, _ = cohp_curves(data, groups, pairs, aggregation, integrated=True)
    units = "eV/bond" if aggregation == "mean" else "eV"
    return [
        f"−ICOHP at E_F | {label}{suffix}: {np.interp(0.0, curve.energy, values):+.4f} {units}"
        for label, curve in curves.items()
        for suffix, values, _ in spin_profiles(curve, spin)
    ]


def draw_plot(
    cohp: dict[str, Spectrum], dos: dict[str, Spectrum], limits: tuple[float, float],
    spin: str, title: str | None, *, cohp_xmax: float | None = None, metric_lines: list[str] | None = None,
    dos_limits: tuple[float, float] | None = None, dos_cutoff: float | None = None, cutoff_label: str = "E_F",
) -> Figure:
    """Draw a symmetric -COHP axis and an optional DOS panel."""
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator

    entries = max(legend_entries(cohp, spin), legend_entries(dos, spin))
    columns, height = spectrum_layout(entries, len(metric_lines or []))
    width = 8.0 if dos else 4.7
    ncols = 2 if dos else 1
    figure, axes = plt.subplots(1, ncols, figsize=(width, height), sharey=dos_limits is None,
                                squeeze=False, constrained_layout=True)
    figure.set_facecolor("white")

    axis = axes[0, 0]
    peak = plot_spectra(axis, cohp, limits, spin, COHP_COLORS)
    axis.axhline(0, color="#606B7B", linewidth=0.9, linestyle=(0, (4, 3)), zorder=1)
    format_spectrum_axis(axis, limits, columns)
    half_width = cohp_xmax if cohp_xmax is not None else (1.08 * peak if peak else 1.0)
    axis.set_xlim(-half_width, half_width)
    axis.xaxis.set_major_locator(MaxNLocator(nbins=6, symmetric=True))
    axis.set_title("Crystal orbital Hamilton population", fontsize=11)
    axis.set_xlabel("−COHP (eV)\nAntibonding  ←  0  →  Bonding")
    axis.set_ylabel(r"$E - E_{\mathrm{F}}$ (eV)")

    if dos:
        draw_dos_panel(axes[0, 1], dos, dos_limits or limits, spin, columns,
                       vacuum_aligned=dos_limits is not None, cutoff=dos_cutoff,
                       cutoff_label=cutoff_label, show_energy_label=False)
    if title:
        figure.suptitle(title)
    if metric_lines:
        figure.supxlabel("\n".join(metric_lines), fontsize=9, color="#293446", linespacing=1.35)
    return figure


def print_inventory(path: Path, cohp: CohpData, sources: list[Path], dos: DosData | None) -> None:
    """Print original bond numbers and the orbitals that can be selected."""
    print(f"COHP: {path} ({cohp.values.shape[0]} spin block(s))")
    for number, bond in cohp.bonds.items():
        orbitals = ", ".join("/".join(pair) for pair in bond.orbitals) or "no orbital columns"
        print(f"  #{number}: {'-'.join(bond.sites)}, {bond.length:.4f} Å | {orbitals}")
    if dos is not None:
        print_dos_inventory(sources, dos)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", help="Calculation directory or COHPCAR file (default: .)")
    parser.add_argument("--cohp", type=Path, help="Choose a COHPCAR when the calculation contains several")
    dos_source = parser.add_mutually_exclusive_group()
    dos_source.add_argument("--dos", type=Path, help="Read DOS from this file or directory")
    dos_source.add_argument("--no-dos", action="store_true", help="Plot only COHP")
    add_dos_options(parser)
    parser.add_argument("--dos-energy-range", type=float, nargs=2, metavar=("MIN", "MAX"),
                        help="DOS limits relative to vacuum, in eV (with --align-vacuum; default: -14 0)")
    parser.add_argument("--pair", action="append", default=[], metavar="A-B",
                        help="An ordered element or atom pair, e.g. Zr-O or Zr2-O4 (repeatable)")
    parser.add_argument("--bond", type=int, nargs="+", default=[], metavar="ID", help="Select original COHPCAR bond IDs")
    parser.add_argument("--per-bond", action="store_true", help="Draw each selected bond separately")
    parser.add_argument("--aggregate", choices=("mean", "sum"), default="mean",
                        help="Combine bonds within each group (default: mean per bond)")
    parser.add_argument("--orbital", action="append", default=[], metavar="LEFT/RIGHT|all",
                        help="Select COHP orbital pairs, e.g. 4d/2p, or use all for COHP and pDOS by shell")
    parser.add_argument("--icohp", action="append", default=[], metavar="PAIR",
                        help="Report cumulative -ICOHP at E_F for an orbital pair, e.g. 4d2p or 4d/2p (repeatable)")
    parser.add_argument("--energy-range", type=float, nargs=2, metavar=("MIN", "MAX"),
                        help="COHP E - E_F limits in eV, shared with DOS unless vacuum-aligned "
                             "(default: -10 to 8 eV within the data)")
    parser.add_argument("--cohp-xmax", type=float, metavar="MAX",
                        help="Positive limit of the symmetric -COHP x-axis in eV (default: automatic)")
    parser.add_argument("--list", action="store_true", help="List original bonds and available orbitals without drawing")
    parser.add_argument("--title", help="Figure title")
    parser.add_argument("-o", "--output", type=Path,
                        help="PNG/PDF/SVG path; defaults and bare filenames go beside the input")
    parser.add_argument("--dpi", type=int, default=600, help="Raster output resolution (default: 600)")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    cutoff_label = "E_VBM" if args.vbm is not None else "E_F"
    if args.dpi <= 0:
        parser.error("--dpi must be positive.")
    if args.cohp_xmax is not None and (not np.isfinite(args.cohp_xmax) or args.cohp_xmax <= 0):
        parser.error("--cohp-xmax must be a finite positive number.")
    if "all" in args.orbital and args.orbital != ["all"]:
        parser.error("Use --orbital all by itself.")
    if args.align_vacuum is not None and args.dos is None:
        parser.error("--align-vacuum requires --dos FILE or DIR with unshifted VASPKIT DOS. "
                     "Set 'SET_FERMI_ENERGY_ZERO .FALSE.' in ~/.vaspkit and re-export.")
    if args.align_vacuum is None and args.dos_energy_range is not None:
        parser.error("--dos-energy-range requires --align-vacuum.")
    matplotlib.use("Agg")
    try:
        vacuum_shift = vacuum_offset(args.align_vacuum, args.dos_fermi, args.vbm)
        input_path = args.input.expanduser().resolve() if args.input is not None else None
        if input_path is not None and not (input_path.is_dir() or input_path.is_file()):
            raise ValueError(f"Input path not found: {input_path}")
        if args.cohp is not None and input_path is not None and input_path.is_file():
            raise ValueError("Choose either a positional COHPCAR file or --cohp, not both.")
        input_folder = input_path if input_path is not None and input_path.is_dir() else None
        if args.cohp is not None:
            cohp_path = args.cohp.expanduser().resolve()
        elif input_path is not None and input_path.is_file():
            cohp_path = input_path
        else:
            input_folder = input_folder or Path(".").resolve()
            cohp_path = resolve_cohp(input_folder)
        if not cohp_path.is_file():
            raise ValueError(f"COHP file not found: {cohp_path}")
        cohp = read_cohp(cohp_path)
        output_folder = input_folder or cohp_path.parent
        calc_folder = input_folder or (cohp_path.parent.parent if cohp_path.parent.name.lower() == "cohp"
                                       else cohp_path.parent)
        site_names = {}
        for bond in cohp.bonds.values():
            for site in bond.sites:
                number = int(SITE.fullmatch(site)[2])
                if site != site_names.setdefault(number, site):
                    raise ValueError(f"COHP uses conflicting element symbols for atom {number}.")

        specified_dos = args.dos.expanduser().resolve() if args.dos is not None else None
        sources = [] if args.no_dos else resolve_dos(
            [calc_folder, calc_folder / "dos", calc_folder / "cohp"], specified_dos,
            vaspkit_only=vacuum_shift is not None)
        dos, dos_cutoff = (load_dos(sources, site_names, vacuum_shift, args.dos_fermi, args.vbm)
                           if sources else (None, 0.0))
        if args.list:
            print_inventory(cohp_path, cohp, sources, dos)
            return
        if dos is None and (args.pdos or args.dos_fermi is not None):
            raise ValueError("No DOS source for --pdos or --fermi; specify --dos FILE or DIR.")
        if args.center and dos is None:
            raise ValueError("--center requires projected DOS. Supply --dos FILE or DIR and omit --no-dos.")

        groups = group_bonds(cohp, args.pair, args.bond, args.per_bond)
        left, suggested = cohp_curves(cohp, groups, args.orbital, args.aggregate)
        right = (dos_curves(dos, args.pdos, suggested, site_names, all_orbitals=args.orbital == ["all"])
                 if dos is not None else {})
        metrics = icohp_lines(cohp, groups, args.icohp, args.aggregate, args.spin) if args.icohp else []
        if args.center and dos is not None:
            reference = "E_vac" if vacuum_shift is not None else "E_F"
            metrics.extend(band_center_lines(
                dos, args.center, site_names, args.spin,
                cutoff=dos_cutoff, cutoff_label=cutoff_label, reference=reference,
            ))
        dos_limits = None
        if vacuum_shift is None:
            limits = energy_window([*left.values(), *right.values()], args.energy_range)
        else:
            limits = energy_window(list(left.values()), args.energy_range)
            dos_limits = energy_window(list(right.values()), args.dos_energy_range or [-14.0, 0.0],
                                       option="--dos-energy-range")
        default_name = "cohp_dos.png" if right else "cohp.png"
        if vacuum_shift is not None:
            default_name = "cohp_dos_vacuum.png"
        destination = plot_output_path(args.output, output_folder, default_name)
        if destination in {source.resolve() for source in [cohp_path, *sources]}:
            raise ValueError("Plot output must differ from the input files.")
        figure = draw_plot(
            left, right, limits, args.spin, args.title,
            cohp_xmax=args.cohp_xmax, metric_lines=metrics, dos_limits=dos_limits,
            dos_cutoff=dos_cutoff, cutoff_label=cutoff_label,
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(destination, dpi=args.dpi)
        print(f"COHP: {cohp_path} ({len(left)} curve group(s))")
        if right:
            print("DOS: " + ", ".join(map(str, sources)))
            print("DOS curves: " + ", ".join(right))
        if vacuum_shift is not None:
            print_vacuum_alignment(vacuum_shift, dos_cutoff, cutoff_label)
        for line in metrics:
            print(line)
        print(f"Saved: {destination}")
    except (ImportError, OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
