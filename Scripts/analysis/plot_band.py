# CCkit 功能说明：读取 VASPKIT 能带和高对称点输出，绘制普通或自旋极化能带图。
"""Plot a VASPKIT BAND.dat file with high-symmetry labels from KLABELS."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.axes import Axes
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MaxNLocator


BAND_COUNTS = re.compile(r"#\s*NKPTS\s*&\s*NBANDS:\s*(\d+)\s+(\d+)", re.IGNORECASE)
FERMI_ROW = re.compile(r"\s*Fermi\s+(?:Energy|Level)(?:\s*\(eV\))?\s*:\s*(.*)", re.IGNORECASE)
# KLABELS prints distances to three decimals. BAND.dat and KLINES.dat use more digits.
LABEL_TOLERANCE = 0.00051
BAND_STYLES = (
    ("#329CFF", "-"),
    ("#2F5D85", (0, (4, 2.5))),
)
SPIN_LABELS = ("Spin up", "Spin down")
BAND_LINEWIDTH = 1.6
FERMI_COLOR = "#BD3D46"
FERMI_LINEWIDTH = 1.6
PLOT_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.labelweight": "semibold",
    "axes.edgecolor": "#263343",
    "axes.linewidth": 0.9,
    "text.color": "#192635",
    "axes.labelcolor": "#192635",
    "xtick.color": "#263343",
    "ytick.color": "#263343",
    "pdf.fonttype": 42,
}


def read_bands(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read shared k distances in Å⁻¹ and energies shaped (band, k-point, spin) in eV."""
    with path.open(encoding="utf-8-sig") as handle:
        for line in handle:
            counts = BAND_COUNTS.match(line.strip())
            if counts:
                k_count, band_count = map(int, counts.groups())
                break
            if line.strip() and not line.lstrip().startswith("#"):
                raise ValueError(f"{path} has no NKPTS & NBANDS header. Use VASPKIT BAND.dat.")
        else:
            raise ValueError(f"{path} has no NKPTS & NBANDS header. Use VASPKIT BAND.dat.")
        rows = np.loadtxt(handle, ndmin=2)
    if k_count < 2 or band_count < 1 or rows.shape[0] != k_count * band_count:
        raise ValueError(f"{path} does not contain the declared {band_count} × {k_count} band rows.")
    if rows.shape[1] not in (2, 3) or not np.isfinite(rows).all():
        raise ValueError(f"{path} must contain finite k distances and one or two energy columns.")
    blocks = rows.reshape(band_count, k_count, rows.shape[1])
    # VASPKIT can alternate the traversal direction between consecutive bands.
    reverse = blocks[:, 0, 0] > blocks[:, -1, 0]
    blocks[reverse] = blocks[reverse, ::-1, :]
    k_path = blocks[0, :, 0]
    if not np.array_equal(blocks[:, :, 0], np.broadcast_to(k_path, (band_count, k_count))):
        raise ValueError(f"Band blocks in {path} use different k grids.")
    if np.any(np.diff(k_path) < 0) or k_path[-1] <= k_path[0]:
        raise ValueError(f"{path} must have a nondecreasing k path with a positive span.")
    return k_path, blocks[:, :, 1:]


def read_fermi_energy(path: Path) -> float | None:
    """Read the original Fermi energy in eV, using TOTAL for spin-resolved reports."""
    with path.open(encoding="utf-8-sig") as handle:
        for line in handle:
            match = FERMI_ROW.fullmatch(line.rstrip())
            if not match:
                continue
            try:
                values = [float(value) for value in match.group(1).split()]
            except ValueError as error:
                raise ValueError(f"Invalid Fermi energy in {path}.") from error
            if len(values) not in (1, 3) or not np.isfinite(values).all():
                raise ValueError(f"Expected one Fermi energy or UP, DOWN and TOTAL values in {path}.")
            return values[-1]
    return None


def read_ticks(path: Path, k_path: np.ndarray, guide_path: Path) -> dict[float, str]:
    """Read symmetry labels and match their rounded distances to the band grid."""
    guides = k_path
    if guide_path.is_file():
        guides = np.unique(np.loadtxt(guide_path, usecols=0, ndmin=1))
        if not guides.size or not np.isfinite(guides).all():
            raise ValueError(f"{guide_path} has no usable k distances.")

    ticks: dict[float, list[str]] = {}
    for line_number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), start=1):
        line = line.strip()
        if not line or line.startswith(("#", "*")) or line.lower().startswith("k-label"):
            continue
        try:
            label, coordinate = line.rsplit(maxsplit=1)
            rounded = float(coordinate)
        except ValueError as error:
            raise ValueError(f"{path}:{line_number} must contain a k label and distance.") from error
        if not np.isfinite(rounded):
            raise ValueError(f"{path}:{line_number} has a non-finite k distance.")
        guide = guides[np.argmin(np.abs(guides - rounded))]
        k_value = float(k_path[np.argmin(np.abs(k_path - guide))])
        if abs(guide - rounded) > LABEL_TOLERANCE or abs(k_value - guide) > LABEL_TOLERANCE:
            raise ValueError(f"{path}:{line_number} does not match the band path. Check the exports.")
        labels = ticks.setdefault(k_value, [])
        for name in label.split("|"):
            name = name.strip()
            if name.casefold() in {"gamma", "γ", r"\gamma"}:
                name = "Γ"
            if name and name not in labels:
                labels.append(name)
    if not any(ticks.values()):
        raise ValueError(f"No high-symmetry labels found in {path}.")
    return {value: " | ".join(names) for value, names in sorted(ticks.items())}


def draw_bands(
    axis: Axes, k_path: np.ndarray, energies: np.ndarray, ticks: dict[float, str],
    limits: tuple[float, float], spin: str | None,
) -> None:
    """Draw each k-path segment, using a shared style unless spin is requested."""
    spin_count = energies.shape[2]
    if spin in ("up", "down"):
        if spin_count == 1:
            raise ValueError("This BAND.dat has one energy column. Omit --spin or use --spin both.")
        channels = (0 if spin == "up" else 1,)
    else:
        channels = range(spin_count)
    # VASPKIT repeats the cumulative distance at segment boundaries, even at path jumps.
    split_points = np.flatnonzero(np.diff(k_path) == 0) + 1
    segment_bounds = [0, *split_points, k_path.size]
    handles = []
    for channel in channels:
        color, style = BAND_STYLES[channel if spin is not None else 0]
        channel_visible = False
        for start, stop in zip(segment_bounds, segment_bounds[1:]):
            if stop - start < 2:
                continue
            values = energies[:, start:stop, channel]
            visible = (values.max(axis=1) >= limits[0]) & (values.min(axis=1) <= limits[1])
            if visible.any():
                axis.plot(k_path[start:stop], values[visible].T, color=color,
                          linestyle=style, linewidth=BAND_LINEWIDTH, zorder=3 + channel)
                channel_visible = True
        if channel_visible:
            handles.append(Line2D([], [], label=SPIN_LABELS[channel], color=color,
                                  linestyle=style, linewidth=BAND_LINEWIDTH))
    if not handles:
        raise ValueError("No bands in the selected energy window. Adjust --energy-range or --fermi.")

    axis.set_xlim(k_path[0], k_path[-1])
    axis.set_ylim(*limits)
    axis.set_xticks(list(ticks), list(ticks.values()), fontweight="semibold")
    axis.set_xlabel("Wave vector", labelpad=8)
    axis.set_ylabel(r"$E - E_{\mathrm{F}}$ (eV)", labelpad=8)
    for coordinate in ticks:
        if k_path[0] < coordinate < k_path[-1]:
            axis.axvline(coordinate, color="#D4DDE6", linewidth=0.8, zorder=1)
    if limits[0] <= 0 <= limits[1]:
        axis.axhline(0, color=FERMI_COLOR, linewidth=FERMI_LINEWIDTH,
                     linestyle=(0, (5, 3)), zorder=2)
    axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
    axis.yaxis.set_minor_locator(AutoMinorLocator(2))
    axis.tick_params(axis="x", direction="out", length=4, pad=6)
    axis.tick_params(axis="y", direction="in", which="major", length=5, right=True)
    axis.tick_params(axis="y", direction="in", which="minor", length=2.5, right=True)
    if spin_count == 2 and spin is not None:
        axis.legend(handles=handles, loc="lower right", bbox_to_anchor=(1, 1.02),
                    borderaxespad=0, ncol=len(handles), frameon=False, handlelength=2.6)


def plot_output_path(requested: str, folder: Path) -> Path:
    """A bare output name is placed next to BAND.dat."""
    path = Path(requested).expanduser()
    if not path.is_absolute() and not any(separator in requested for separator in ("/", "\\")):
        path = folder / path
    if not path.suffix:
        path = path.with_suffix(".png")
    if path.suffix.lower() not in {".png", ".pdf", ".svg"}:
        raise ValueError("--output must use .png, .pdf, or .svg.")
    return path.resolve()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=Path("."),
                        help="BAND.dat or its directory containing KLABELS (default: current directory)")
    parser.add_argument("--energy-range", nargs=2, type=float, metavar=("MIN", "MAX"),
                        default=(-5.0, 5.0), help="Energy window relative to the Fermi level (default: -5 5 eV)")
    reference = parser.add_mutually_exclusive_group()
    reference.add_argument("--unshifted", action="store_true",
                           help="Subtract the Fermi energy from BAND_GAP for an unshifted BAND.dat")
    reference.add_argument("--fermi", type=float, metavar="EV",
                           help="Manually specify the Fermi energy to subtract (default: already shifted)")
    parser.add_argument("--spin", choices=("both", "up", "down"),
                        help="Distinguish both spin channels or select one (default: shared style)")
    parser.add_argument("--title", help="Optional figure title")
    parser.add_argument("-o", "--output", default="band.png",
                        help="PNG, PDF or SVG path. Bare filenames go beside BAND.dat (default: band.png)")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution (default: 600)")
    args = parser.parse_args()

    lower, upper = args.energy_range
    if not np.isfinite(args.energy_range).all() or lower >= upper:
        parser.error("--energy-range requires two finite, increasing energies.")
    if (args.fermi is not None and not np.isfinite(args.fermi)) or args.dpi <= 0:
        parser.error("--fermi must be finite and --dpi must be positive.")

    source = args.input.expanduser().resolve()
    band_path = source / "BAND.dat" if source.is_dir() else source
    labels_path = band_path.with_name("KLABELS")
    guides_path = band_path.with_name("KLINES.dat")
    gap_path = band_path.with_name("BAND_GAP")
    for path in (band_path, labels_path):
        if not path.is_file():
            parser.error(f"Required file not found: {path}")

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    try:
        reported_fermi = None
        if args.fermi is None and gap_path.is_file():
            reported_fermi = read_fermi_energy(gap_path)
        if args.unshifted:
            if reported_fermi is None:
                raise ValueError(f"--unshifted requires a Fermi energy in {gap_path}. Or use --fermi EV.")
            fermi_offset = reported_fermi
        else:
            # VASPKIT normally exports E - E_F in BAND.dat.
            fermi_offset = args.fermi if args.fermi is not None else 0.0
        k_path, energies = read_bands(band_path)
        ticks = read_ticks(labels_path, k_path, guides_path)
        destination = plot_output_path(args.output, band_path.parent)
        if destination in {path.resolve() for path in (band_path, labels_path, guides_path, gap_path)}:
            raise ValueError("The plot output must differ from the input files.")
        with matplotlib.rc_context(PLOT_STYLE):
            figure, axis = plt.subplots(figsize=(6.4, 4.8), constrained_layout=True)
            try:
                draw_bands(axis, k_path, energies - fermi_offset, ticks, (lower, upper), args.spin)
                if args.title:
                    figure.suptitle(args.title, fontsize=15, fontweight="semibold")
                destination.parent.mkdir(parents=True, exist_ok=True)
                figure.savefig(destination, dpi=args.dpi, facecolor="white")
            finally:
                plt.close(figure)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    band_count, k_count, spin_count = energies.shape
    print(f"Read {band_count} bands, {k_count} k-points and {spin_count} energy channel(s) from {band_path}")
    print("K path: " + " - ".join(ticks.values()))
    if reported_fermi is not None:
        print(f"Fermi energy reported in BAND_GAP: {reported_fermi:g} eV")
    print(f"Fermi energy subtracted from BAND.dat: {fermi_offset:g} eV")
    print(f"Energy window relative to the Fermi level: {lower:g} to {upper:g} eV")
    print(f"Saved: {destination}")


if __name__ == "__main__":
    main()
