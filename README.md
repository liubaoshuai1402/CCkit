<!-- Begin section: Overview -->

# CCkit

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](./LICENSE) [![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/liubaoshuai1402/cckit)

A command-line toolkit for modeling, preparing, and analyzing crystal-structure calculations. CCkit brings common tasks in DFT, molecular dynamics, NEP machine-learning potentials, and NEB workflows together behind one launcher through small Python utilities.

## What CCkit provides

- **Structure modeling**: supercells, strain and rattling, substitutions, vacancies, and structural edits.
- **VASP workflow preparation**: single-point calculation folders, pre-relaxation INCAR settings, POSCAR cleanup and sorting, surface constraints, and OUTCAR comparison.
- **NEP and GPUMD utilities**: dataset conversion, merging and splitting, configuration labels, NEP relaxation, and NPT averaging.
- **Trajectory and structure analysis**: hydrogen states, hydrogen vacancies, oxygen vacancies, bond distributions, atom displacements, and cluster connectivity.
- **NEB workflow support**: image generation, image alignment, trajectory/movie generation, and DFT-versus-NEP barrier plots.

## Project layout

| Directory | Purpose |
| --- | --- |
| Scripts/model | Build and modify crystal structures |
| Scripts/vasp | Prepare and inspect VASP calculations |
| Scripts/gpumd | GPUMD and NEP utilities |
| Scripts/neptrain | NEP dataset preparation and comparison plots |
| Scripts/neb | NEB image and visualization tools |
| Scripts/analysis | Structural and trajectory analysis |
| template/&lt;script_name&gt; | Auxiliary templates grouped by core script filename without its extension |

## Installation

Use the lowercase command `cckit` on both Linux and Windows.

#### Requirement

In CCkit, different Functions need different modules. If these modules are not in your python environment, CCkit will report errors.

In general, `ase`,`pymatgen`,`matplotlib` are often used. I recommend CCkit user to install them in your python environment.

#### Linux user

---

To install `CCkit`, follow these steps:

1. Clone the repository or download the whole project.

2. Set the `CCkit_PATHS` variable in your `~/.bashrc` file, for example:

   ```
   vi ~/.bashrc
   ```

   add these three lines

   ```bash
   export CCkit_PATHS="/your_dir_of_CCkit"
   export PATH="$CCkit_PATHS:$PATH"
   source "$CCkit_PATHS/cckit_completion.sh"
   ```

   > [!IMPORTANT]
   >
   > `/your_dir_of_CCkit` should be an actual directory path! 
   >
   > For example, `/your_dir_of_CCkit` can be `~/CCkit` if your download CCkit project in your home directory.

   then

   ```
   source ~/.bashrc
   ```

3. Add executable permissions to the `cckit` launcher:

   ```bash
   chmod +x "$CCkit_PATHS/cckit"
   ```

#### Windows user

---

Clone the repository or download the whole project. Set `CCkit_PATHS` to the repository directory (for example, `D:\your_dir_of_CCkit`) and add that same directory to your user `Path`.

Open a new terminal after changing these environment variables. The `cckit.bat` launcher runs Python from the active environment and accepts `cckit <command> ...` in both Command Prompt and PowerShell.

<img src="https://xiaoxiaobuaigugujiao.oss-cn-beijing.aliyuncs.com/img/cckit1.png"/>

Enable function-name completion in PowerShell (the equivalent of `source cckit_completion.sh` on Linux):

```powershell
. "D:\your_dir_of_CCkit\cckit_completion.ps1"
```

To make it take effect automatically in every new PowerShell session, add that line to your `$PROFILE`. The profile file may not exist yet on a fresh PowerShell installation, so create it first if needed:

```powershell
if (!(Test-Path $PROFILE)) { New-Item -ItemType File -Path $PROFILE -Force }
Add-Content -Path $PROFILE -Value '. "D:\your_dir_of_CCkit\cckit_completion.ps1"'
```

If loading the script is blocked by the execution policy, run this once:

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

After that, type `cckit fix-` and press Tab to complete function names (works in PowerShell 7 and Windows PowerShell 5.1).

#### Updating an existing installation

The launcher and completion files are now named `cckit`, `cckit.bat`, `cckit_completion.sh`, and `cckit_completion.ps1`. Update completion paths in `~/.bashrc` or `$PROFILE`, then open a new terminal. Existing Linux scripts that invoke `CCkit` must use `cckit`, because Linux command names are case-sensitive.

The repository directory can keep its current name. Existing `CCkit_PATHS` and `PATH` settings remain valid.

## Usage

CCkit provides both a menu mode and a command-line mode.

Run `cckit` without arguments to open the interactive menu.

### Command-line usage

Browse registered commands by module, with aligned descriptions:

```powershell
cckit --listall
```

For shell scripts, `cckit --list-commands` prints one command name per line. Command names, module labels, and script mappings are defined in `tools.json`. The launcher locates the mapped script under `CCkit_PATHS` and forwards the remaining arguments to it.

Check a command's help message before running it:

```powershell
cckit generate-strain -h
cckit dft1-to-nep -h
cckit dft2-to-nep -h
```

General command-line form:

```powershell
cckit <function> <arguments>
```

### Highlights

- **Build structures** — create supercells, defects, substitutions, and strained configurations.
- **Prepare and inspect VASP jobs** — set up calculations and inspect ionic-step energies and forces, convergence, stress, and atomic displacements.
- **Prepare NEP datasets** — convert DFT results, label configurations, and split training data.
- **Fit equations of state** — generate volume scans and compare DFT and NEP curves.
- **Analyze trajectories** — explore hydrogen states, vacancies, bonds, and atomic clusters.
- **Estimate grain-boundary segregation** — calculate average solute concentrations from enthalpy and entropy data.
- **Study migration barriers** — prepare NEB images and compare DFT and NEP energy barriers.

### Example workflows

Generate strained and rattled structures:

```powershell
cckit generate-strain prim.xyz 0.005 10 10 2 -o strained.xyz
```

Prepare VASP single-point calculations from a trajectory:

```powershell
cckit convert-xyz-sp trajectory.xyz --submit vasp.pbs
```

Build an NEP dataset from VASP calculations:

```powershell
cckit dft1-to-nep --pos ./vasp_calculations
cckit split-dataset dataset.xyz --valid_ratio 0.1 --test_ratio 0.1 --shuffle
```

Generate NEB images between two structures:

```powershell
cckit neb-make POSCAR_initial POSCAR_final -n 5
```

Prepare an EOS volume scan, then fit the completed calculations:

```powershell
cckit eos-maker make CONTCAR
cckit eos-maker fit .
```

Check the final cell stress and pressure after VASP relaxation:

```powershell
cckit check-stress
```

Estimate the average grain-boundary solute concentration:

```powershell
cckit seg-cal enthalpy_entropy.csv 0.01 --temperature 1000 --energy-unit eV
```

See the module references below for options, file requirements, and output details.

## VASP module: command reference

Prepare inputs, constrain structures, and inspect VASP results. Use `cckit <command> -h` for options.

### `convert-xyz-sp` — trajectory to single-point jobs

Turn trajectory frames into numbered VASP jobs. The trajectory must include cell information.

```powershell
cckit convert-xyz-sp trajectory.xyz
cckit convert-xyz-sp trajectory.xyz --submit vasp.pbs
cckit convert-xyz-sp trajectory.xyz --slice 500::100 --submit vasp.pbs --KPOINTS
```

Writes sorted structures with velocity information removed to `singlepoint/<frame>/POSCAR` beside the trajectory; existing job directories are rejected. If `INCAR` is present there, also provide `POTCAR` and the `--submit` script; `--KPOINTS` includes the k-point file. The last example selects every 100th frame from frame 500.

Use `cckit convert-xyz-sp train.xyz` in place of the removed `prepare-sp` command. ZIP packaging is no longer automatic.

### `convert-vasp-sp` — sample ionic steps into single-point jobs

Extract ionic structures from `OUTCAR`, `vasprun.xml` (also named `vasp.xml`), or `XDATCAR` using ASE:

```powershell
cckit convert-vasp-sp ../OUTCAR1 --interval 3 -o singlepoint1 --format outcar
cckit convert-vasp-sp ./run/vasprun.xml --interval 10 --submit vasp.pbs --KPOINTS
```

Sampling starts at the first ionic structure: `--interval 10` selects steps 1, 11, 21, …; the default interval is 1. By default, writes consecutive jobs to `<current-directory>/singlepoint/0/POSCAR`, `1/POSCAR`, …, preserving atom and element order, each frame's cell, and constraints available to ASE. **XDATCAR does not store constraints.** `.gz` inputs are accepted; renamed files require `--format outcar`, `xml`, or `xdatcar`. The final summary reports the total structures read, sampling interval, number converted to POSCAR, and output directory.

`INCAR` and `POTCAR` are checked independently in the command's working directory: each existing file is copied into every job, and missing files are skipped. `--submit` selects a submission script (relative paths resolve from the working directory), and `--KPOINTS` selects the local `KPOINTS`; each is copied only if it exists, independently of the other files. The input trajectory's directory is not searched for calculation inputs. With no files to copy, only POSCARs are written. Copied inputs are unchanged, so any INCAR should be suitable for single-point calculations.

Existing output directories are refused. All relative `-o` paths resolve from the command's working directory, including bare names; absolute paths are honored. The first example therefore creates `./singlepoint1/` where the command is run. If reading or writing fails partway through, already written jobs remain in the output directory.

### `prepare-vasp-batch` — distribute inputs to existing POSCAR directories

Copy shared inputs into existing calculation subdirectories containing `POSCAR`.

```powershell
cckit prepare-vasp-batch --root ./calculations --job vasp.pbs
```

The root supplies `INCAR`, `POTCAR`, and optional `KPOINTS` and job script. Searches recursively below the root and **replaces existing input copies**, keeping each `POSCAR`.

### `pre-relax` — prepare a short initial relaxation

Ease the initial relaxation of manually built magnetic structures by loosening INCAR settings:

```powershell
cckit pre-relax
cckit pre-relax D:/calculations/run/INCAR
```

Renames the original input to `INCAR-back` beside it, then writes a new INCAR with `EDIFF = 5E-05`, `NSW = 5`, `PREC = N`, and `KSPACING = 0.25`. **All four active parameters must already exist**; missing parameters or an existing backup cause an error before any file changes. `ISPIN` is retained as supplied.

An uncommented `ADDGRID` set to true (`.TRUE.`, `TRUE`, `.T.`, or `T`, case-insensitive) gets a `#` immediately before its name. Missing, false, or already commented settings stay unchanged. If other parameters follow it on the same line, a line break is inserted after the separating semicolon to keep them active.

Otherwise only the four required parameter values are replaced; line order, whitespace, comments, and line endings are preserved. Tags are case-insensitive, and all active duplicates are handled. Target values must be on one line. No third-party dependencies are required. Prepares the input only; run VASP separately.

### `fix-surface` — constrain a fractional-z interval

Fix atoms whose fractional z coordinate falls in `[ZMIN, ZMAX)`; atoms outside that interval remain free. For example, this fixes the lower part of a slab:

```powershell
cckit fix-surface POSCAR --zrange 0.0 0.3
```

Writes `POSCAR_fixed` beside the input, preserving atom order. Use `-o` for another output.

### `fix-interface` — keep the middle region movable

Fix atoms with fractional z < Z1 or z >= Z2; atoms in `[Z1, Z2)` remain free. This is useful when two outer interface regions should be constrained:

```powershell
cckit fix-interface POSCAR --z1 0.2 --z2 0.8
```

Requires `0 <= Z1 < Z2 <= 1`. Writes `POSCAR_fixed` beside the input, preserving atom order; `-o` selects another output.

### `sort-poscar` — order atoms by element

Specify the desired element order after `-s`:

```powershell
cckit sort-poscar POSCAR -s Zr Y O -o POSCAR_sorted
```

Unlisted elements follow the requested ones. Defaults to `POSCAR_sorted` in the current directory. **Atom indices change with the new order.**

### `vasp-displacement` — inspect relaxation displacements

Compare corresponding atoms in the initial `POSCAR` and relaxed `CONTCAR`:

```powershell
cckit vasp-displacement
cckit vasp-displacement ./run/POSCAR ./run/CONTCAR --top 5
```

Reports total displacement and the largest movers in Å, using periodic minimum-image distances and zero-based indices. `--top` sets the number shown (default 10). Inputs must have matching atom counts and element order.

### `compare-vasp-ef` — compare two OUTCAR results

Use two calculations of the same atom-ordered structure, for example to inspect an energy cutoff or k-point change:

```powershell
cckit compare-vasp-ef ./test-a/OUTCAR ./test-b/OUTCAR
```

Prints energy and force differences alongside `ENCUT` and `NKPTS`. Force indices are one-based; the stress row is a scaled comparison metric, **not a physical stress value**.

### `check-convergence` — check convergence and completion

Scan `OUTCAR` files to count ionic convergence and normal completion separately:

```powershell
cckit check-convergence --root ./calculations
cckit check-convergence --root ./calculations --no-recursive
```

Lists both statuses for each OUTCAR and summarizes the counts. Ionic convergence uses VASP's structural accuracy marker, while normal completion uses the `General timing and accounting` summary. A calculation can finish without reaching ionic convergence. Files without the completion marker and unreadable files are counted separately. The default scan includes the root and its descendants. `--no-recursive` checks only immediate subdirectories.

### `inspect-energy` — follow ionic relaxation energies

Plot the energy of each completed **ionic step**, plus the change between adjacent steps, while a relaxation is running:

```powershell
cckit inspect-energy ./run/OSZICAR
cckit inspect-energy ./run/OUTCAR --watch 5 --show
```

Writes `energy_vs_step.png` at 600 dpi beside the input; `-o` selects another PNG/PDF/SVG path, with bare filenames kept beside the input. Existing plots are replaced. A directory (default: `.`) prefers `OSZICAR`, then `OUTCAR`; `.gz` inputs are accepted. Requires matplotlib plus pymatgen for OSZICAR or ASE for OUTCAR.

Defaults to **F / TOTEN** (eV per cell); `--energy E0` selects sigma→0 energy. Steps start at 1 in completed-record order, excluding electronic iterations and unfinished trailing records. The lower panel shows signed adjacent-step energy changes in eV on a linear axis with scientific-notation tick labels. Energy trends alone do not establish force convergence.

`--watch` refreshes every 5 seconds unless specified, saving when energies change; Ctrl+C retains the plot. `--show` opens a GUI window; closing it stops monitoring. Omit `--show` on a headless server. See `-h` for other options, including renamed input files.

### `inspect-force` — follow maximum atomic forces

Track the largest atomic force at each completed **ionic step** of a relaxation:

```powershell
cckit inspect-force ./run/OUTCAR
cckit inspect-force ./run/OUTCAR --component total --watch 5 --show
```

By default, plots four curves in **eV/Å**: `max |Fx|`, `max |Fy|`, `max |Fz|`, and `max sqrt(Fx² + Fy² + Fz²)`, each maximum taken over all atoms independently. `--component x/y/z/total` selects one curve. Uses raw OUTCAR forces, including fixed atoms; OSZICAR is not supported. Requires ASE and matplotlib.

Writes `force_vs_step.png` at 600 dpi beside the input; `-o` selects another PNG/PDF/SVG path, with bare filenames kept beside the input. Existing plots are replaced. Accepts `OUTCAR.gz` or a directory containing `OUTCAR` (then `OUTCAR.gz`). Steps start at 1 in completed-record order; incomplete trailing force tables or ionic summaries are excluded.

`--watch` refreshes every 5 seconds unless specified, saving when maxima change; Ctrl+C retains the plot. Add `--show` for a GUI window, or omit it on a headless server. Closing the window stops monitoring.

### `check-stress` — report final cell stress

Read the final cell stress and pressure from `OUTCAR`, `OUTCAR.gz`, or a calculation directory:

```powershell
cckit check-stress
cckit check-stress ./run/OUTCAR.gz
cckit check-stress ./run --threshold 0.1
```

Defaults to local `OUTCAR`; reports stress, pressure, and shear in **GPa**, with compression positive. `--threshold` screens cell stress only for explicit `ISIF=3/6` and zero `PSTRESS`; it is not a convergence test. With `ISIF=1`, only external pressure is reliable.

### `reset-vasp` — preview and confirm directory cleanup

Run this **inside the directory to clean**:

```powershell
cckit reset-vasp -h
cckit reset-vasp 0
cckit reset-vasp 0 -remain CONTCAR vasp.pbs
```

**Preview → confirm → clean.** Mode `0` lists every file to delete: enter `y` to proceed or `n` to cancel. No arguments or `-h` shows help only.

Keeps directories and files starting with `INCAR`, `KPOINTS`, `POSCAR`, or `POTCAR`. Add `-remain` to keep extra exact filenames, as shown above. **All other files in the current directory are permanently deleted after confirmation.**

## Model module: command reference

Build and edit crystal structures. Atom indices are **zero-based**; output locations are noted below.

### `generate-strain` — strained and rattled training structures

Expand a dataset with random strains and atomic rattling:

```powershell
cckit generate-strain prim.xyz 0.005 10 10 2 --seed 1214
```

This example produces 40 variants per frame with strain components within ±0.005. Writes `rattled_strain_structures.xyz` in the current directory, or the `-o` path. Requires hiphive; use `--seed` for reproducibility.

### `generate-ysz` — substitution and vacancies together

Generate doped structures with vacancies in one step:

```powershell
cckit generate-ysz POSCAR Zr Y 10 O 3 --seed 1214
```

Here, 10 Zr atoms become Y and five O atoms are removed, producing three variants per frame. `--N2` overrides the vacancy count. Writes `ysztype.xyz` in the current directory.

### `generate-vacancy` — random vacancies

Delete `N` randomly selected atoms of one element and generate `M` variants from a **single** input structure:

```powershell
cckit generate-vacancy POSCAR O 2 5 --seed 1214
```

Writes `vacancy_structures.xyz` in the current directory; use `-o` for another output.

### `generate-substitute` — random substitutions

Replace `N` randomly selected atoms of element A with B and generate `M` variants from a **single** input structure:

```powershell
cckit generate-substitute POSCAR Zr Y 2 5 --seed 1214
```

Writes `substituted.xyz` in the current directory; use `-o` for another output. For substitutions plus vacancies, use `generate-ysz`.

### `generate-sol` — enumerate ordered doping arrangements

Use pymatgen and enumlib to enumerate symmetry-distinct arrangements after replacing a specified number of host atoms with a dopant:

```powershell
cckit generate-sol POSCAR Y 2 --host Zr --max_structures 100
```

Writes numbered `POSCAR` files to `Y2_structures/` in the current directory for this example. Requires pymatgen and enumlib; `--max_structures` limits the output count.

### `atat-sqs` — prepare fixed-cell SQS jobs

Generate ATAT inputs and a Slurm script for substitutional SQS, keeping the cell and atomic sites fixed:

```powershell
cckit atat-sqs POSCAR --solute Nb=1 Fe=1
cckit atat-sqs POSCAR --host Zr --solute Nb=2 Fe=3 Mo=1 --partition cpu1
```

`ELEMENT=COUNT` sets how many host atoms to replace. Multi-element inputs require `--host`; use a right-handed cell.

For Zr64, the first example creates `SQS_Zr62Nb1Fe1/` beside the input; existing output directories are refused. Copy it to a Linux/Slurm cluster, enter it, and run `sbatch run_sqs.sh`. The result is `runs/slurm_<jobid>_seed_<seed>/POSCAR_sqs`.

Requires Python 3.10+, NumPy and pymatgen locally and on the cluster, plus cluster-side ATAT 3.52 or a compatible version supporting `-ms`. See the generated `README.md` for setup and options. **Assess SQS quality with `bestcorr.out`; `SUCCESS` only confirms workflow and structure checks.**

### `supercell` — repeat a crystal cell

Repeat one input structure by integer factors along its three cell vectors:

```powershell
cckit supercell POSCAR 2 2 2 --output supercell.xyz
```

Reads one structure; defaults to `supercell.xyz` in the current directory.

### `vacuum-slab` — build a slab for vacuum-level calculations

Make four repeats of the input cell along its `c` axis, place the bottom layer at fractional coordinate zero, and leave 20 Å of vacuum above the slab.

```powershell
cckit vacuum-slab POSCAR c 4 20
```

Choose `a`, `b`, or `c` from the input lattice. The gap is measured perpendicular to the two unchanged lattice vectors, from the outermost atoms of one slab to those of the next. The cut follows the input cell boundary. Check whether the two exposed terminations are equivalent before computing a vacuum level.

Writes a VASP structure to `POSCAR_slab` beside the input. Use `-o` for a new name or path. Bare names stay beside the input, and existing files are kept.

### `add-atom` — place one atom by position or geometry

`position` uses Cartesian coordinates. `center`, `tricenter`, `quadcenter`, and `pentacenter` use the geometric center of two, three, four, or five indexed atoms, respectively. `OH` places an atom from O along M→O, and `rOH` places it from O along O→M.

```powershell
cckit add-atom POSCAR --mode position --position 1.0 2.0 3.0 --element H
cckit add-atom POSCAR --mode center --atomA 0 --atomB 1
cckit add-atom POSCAR --mode tricenter --atomA 0 --atomB 1 --atomC 2 --element H
cckit add-atom POSCAR --mode quadcenter --atomA 0 --atomB 1 --atomC 2 --atomD 3 --element H
cckit add-atom POSCAR --mode pentacenter --atomA 0 --atomB 1 --atomC 2 --atomD 3 --atomE 4 --element H
cckit add-atom POSCAR --mode OH --M 0 --O 1 --distance 1.0
cckit add-atom POSCAR --mode rOH --M 0 --O 1 --distance 1.0
```

Indices are **0-based**. `OH` and `rOH` default to H at 1.0 Å from O and use the stored Cartesian coordinates. In the `rOH` example, `--M 0` selects the Zr atom and the command writes `POSCAR_rOH_1_0` beside the input.

`tricenter`, `quadcenter`, and `pentacenter` require three, four, or five distinct atom indices, respectively. They average the selected positions with equal weights. With periodic boundaries, they choose images that simultaneously realize all pairwise minimum-image distances and wrap the centroid into the cell. They report an error if no such image combination exists.

The `pentacenter` example writes `POSCAR_pentacenter_0_1_2_3_4` beside the input. `--output` changes the base name while keeping the geometry suffix. Bare names are also placed beside the input, while paths containing a directory are honored as given.

### `remove-atom` — remove indexed atoms

Remove one or more atoms by index, optionally sorting the remaining elements with `-s`:

```powershell
cckit remove-atom POSCAR 0 3 -s Zr O
```

Writes `POSCAR_removed_0_3` beside the input. `-o` changes the base name; indices are still appended.

### `save-atoms` — extract a neighborhood around one atom

Keep atom 42 and all atoms within 5 Å of it, including atoms on the cutoff:

```powershell
cckit save-atoms POSCAR 42 5
cckit save-atoms POSCAR 42 5 -o neighborhood.xyz
```

The center index is **0-based**. Periodic distances use the minimum image. The selected atoms keep their stored coordinates and order, and the cell and periodic flags are retained where supported by the output format. Reads the first frame of the input.

The first example writes `POSCAR_saved_42_r5` beside the input. VASP structures default to POSCAR, and other input formats default to ExtXYZ. Bare `-o` names also go beside the input, while paths with a directory are used as given. Existing files are refused.

### `substitute-atom` — replace indexed atoms

Replace one or more indexed atoms with the element supplied to `-e`; `-s` optionally sorts the result by element:

```powershell
cckit substitute-atom POSCAR 3 5 -e Y -s Zr Y O
```

Writes `POSCAR_replaced_Y_3_5` beside the input. `-o` changes the base name; the element and indices are still appended.

### `move-crystal` — move a selected atom to the origin

Bring one selected atom to the origin and wrap the whole structure into the periodic cell:

```powershell
cckit move-crystal POSCAR 0 --output POSCAR_shifted
```

Defaults to `POSCAR_shifted_atom0` in the current directory.

### `line-dimer` — add two atoms on a line

Take the midpoint of two indexed atoms and append two atoms at `+r` and `-r` along their connecting line:

```powershell
cckit line-dimer POSCAR 0 1 --type_dimer H --r 0.37
```

Defaults to H with a 0.74 Å dimer separation (`2r`). Writes `dimer_added.xyz` in the current directory; `--output` selects another file.

## GPUMD module: command reference

Prepare NEP datasets and process GPUMD results. NEP relaxation requires calorine and a trained potential.

### `split-dataset` — make train, validation, and test sets

Split every frame of an ASE-readable dataset into three XYZ files:

```powershell
cckit split-dataset dataset.xyz --valid_ratio 0.1 --test_ratio 0.1 --shuffle --seed 1214
```

Defaults to 5% validation and 5% test data. Use `--shuffle --seed` for a reproducible random split. **Replaces** `train.xyz`, `valid.xyz`, and `test.xyz` in the current directory.

### `relax-nep` — optimize a structure with an NEP potential

Use calorine's CPU NEP calculator to relax one structure:

```powershell
cckit relax-nep -i POSCAR --nep nep.txt --isif 3 --steps 200 --fmax 0.01
```

Use `--isif 3` to relax atoms and cell, or `--isif 2` for a fixed cell. Defaults to 200 FIRE steps and a 0.01 eV/Å force target. Writes `relaxed.xyz`, `energy.txt`, `POSCAR_relaxed`, and `log.out` in the current directory.

### `average-cell` — average an NPT cell

Read `model.xyz` and `thermo.out` from one GPUMD NPT directory:

```powershell
cckit average-cell --nptdir ./npt_run
```

Scales the structure into the mean cell and writes `model_temp.xyz` in the NPT directory. **All rows are averaged**; remove equilibration data first if needed.

### `average-stress` — average NPT stress components

Read `thermo.out` from one GPUMD NPT directory:

```powershell
cckit average-stress --nptdir ./npt_run
```

Writes six mean stress components to `stress.txt` in the NPT directory, with signs reversed and original units retained. **All rows are averaged.**

### `group-type` — label XYZ atoms by element

Add a per-atom integer `group` array to every `.xyz` or `.extxyz` file directly inside a folder:

```powershell
cckit group-type ./xyz
cckit group-type ./xyz --order O Zr H Y
```

Uses one element-to-ID mapping across the folder and writes `*_group.xyz` / `*_group.extxyz` beside each source. IDs start at zero; `--order` sets element priority. Existing outputs require `--overwrite`; subdirectories are skipped.

## Analysis module: command reference

Explore bonds, hydrogen, vacancies, clusters, and segregation. Bond, hydrogen, and vacancy analyses need cell information. Outputs go to the **current directory** unless noted otherwise.

### `plot-cohp` — compare COHP and DOS

Draw −COHP alone or place −COHP and projected DOS side by side on a shared vertical energy axis, following [Tian et al., Figure 3](https://doi.org/10.1021/jacs.6c14215). The −COHP horizontal axis is symmetric and scales automatically by default. Use `--cohp-xmax 1.5` to fix it at −1.5 to +1.5 eV.

```powershell
cckit plot-cohp ./calculation --pair Zr-O --orbital all -o zr-o-all.png
cckit plot-cohp ./calculation --pair Zr-O --orbital 4d/2p --icohp 4d2p --center O2p --cohp-xmax 1.5 -o zr-o-4d-2p.png
```

The command finds a `COHPCAR.lobster` or a uniquely named COHP file, including in `cohp/`. Use `--cohp FILE` to choose among several renamed files. It looks for LOBSTER `DOSCAR.lobster` / `DOSCAR.LSO.lobster`, VASPKIT `PDOS_*.dat` / `TDOS.dat`, or VASP `DOSCAR` in the calculation folder or its `dos/` or `cohp/` subfolder. `.gz` inputs are accepted. Use `--dos PATH` for a separate DOS source and `--list` for available bond IDs and orbitals. DOS energy is relative to the Fermi level by default. Use `--fermi EV` (also `--dos-fermi EV`) if your VASPKIT export uses unshifted energies.

By default, bonds are averaged within each element pair and spin channels are added. `--pair Zr2-O4` or `--bond 1 3` restricts the bonds, `--per-bond` draws them separately, and `--aggregate sum` adds their contributions. Orbital selectors follow the order of `--pair`. Use `/` between orbitals, e.g. `4d/2p` or `dx2-y2/px`. The files must contain the requested projections. A DOS source that only contains total DOS gives a total DOS panel. COHP and DOS should come from the same structure and atom order.

`--orbital all` sums recorded components into shell pairs for COHP (e.g. `4d/2p`) and shells for pDOS (e.g. `Zr:4d` and `O:2p`). If the input omits principal quantum numbers, labels use `s`, `p`, or `d`. A shell pair recorded for only some selected bonds shows its contributing bond count. Total curves are used when orbital data were not saved, and `--pdos` can override the automatic selection.

`--icohp 4d2p` (or `4d/2p`) reports the cumulative **−ICOHP** at the Fermi level for the selected bonds. Positive values indicate net bonding, and the default is eV per bond. `--center O2p` reports the DOS-weighted band center using the recorded energies below the Fermi level, relative to that level. Use `--center O:p` when the DOS labels omit principal quantum numbers. Both options can be repeated. Their values appear below the plot and are independent of `--energy-range`.

To compare DOS between structures on a common vacuum scale, export the bulk DOS from VASPKIT with `SET_FERMI_ENERGY_ZERO .FALSE.` in `~/.vaspkit`. Point `--dos` at the resulting `PDOS_*.dat` or `TDOS.dat` files. The numbers after `--align-vacuum` are the slab's vacuum potential and solid-interior average potential in eV, in that order.

```powershell
cckit plot-cohp ./calculation --pair Zr-O --orbital 4d/2p --dos ./calculation/vaspkit_bulk --align-vacuum 7.973 -7.228 --fermi 10.9820 --center O:p
```

With vacuum alignment, use `--fermi EV` for a metal or `--vbm EV` for a semiconductor. Supply the level on the raw bulk energy scale. The function subtracts `E_vac - V_int` from the DOS energies and the supplied level. The DOS panel marks the aligned Fermi level or VBM. `--center` integrates from the lowest tabulated energy through that level and reports the center relative to vacuum. If you omit both options, the Fermi energy from a matching bulk `DOSCAR` beside the exports is used when available.

The vacuum-aligned DOS panel defaults to −14 to 0 eV. Use `--dos-energy-range MIN MAX` for DOS and `--energy-range MIN MAX` for COHP relative to its Fermi level. LOBSTER DOS inputs use the Fermi-referenced mode.

Writes `cohp_dos.png`, `cohp.png` without DOS, or `cohp_dos_vacuum.png` with vacuum alignment beside the input at 600 dpi. Bare output filenames use the same directory, and a plot at the chosen path is replaced. Requires NumPy and matplotlib, plus ASE for LOBSTER or VASP DOSCAR files.

### `plot-dos` — plot total or projected DOS

Draw a standalone DOS figure from VASP `DOSCAR`, LOBSTER `DOSCAR.lobster`, or VASPKIT `TDOS.dat` and `PDOS_*.dat`. Give a DOS file or a directory. The command also searches its `dos/` and `cohp/` subdirectories.

```powershell
cckit plot-dos ./calculation
cckit plot-dos ./calculation/vaspkit_bulk --pdos Zr:d --pdos O:p --align-vacuum 7.973 -7.228 --fermi 10.9820 --center O:p
```

Plots total DOS when available or element projections otherwise. Use `--orbital all` to plot available shells and `--list` to inspect projection names. With vacuum alignment, use unshifted VASPKIT exports and supply the raw bulk `--fermi` or `--vbm` as the integration cutoff. `--energy-range MIN MAX` sets the displayed window on the chosen energy axis. Band centers use the recorded DOS through the cutoff.

Writes `dos.png` or `dos_vacuum.png` at 600 dpi beside the selected DOS data. Use `-o` to name the figure.

### `plot-band` — plot a VASPKIT band structure

Draw a band structure from `BAND.dat` and `KLABELS` in the current directory or at a specified path. An accompanying `KLINES.dat` refines the high-symmetry tick positions. The plot uses light-blue bands and a red dashed line for the Fermi level.

```powershell
cckit plot-band
cckit plot-band ./calculation/band/BAND.dat --energy-range -3 3 --title "h-ZrO" -o band.pdf
```

The default window is −5 to 5 eV relative to the Fermi level. When present, `BAND_GAP` supplies the reported original Fermi energy (the TOTAL value for a spin-polarized calculation). VASPKIT normally shifts `BAND.dat` to the Fermi level. For an unshifted export, use `--unshifted` to subtract the value from `BAND_GAP`, or `--fermi EV` to supply it manually.

Spin channels share the same style by default. Use `--spin both` to distinguish them or `--spin up` / `--spin down` to isolate one channel.

Writes `band.png` at 600 dpi beside `BAND.dat`. Use `-o` for PNG, PDF or SVG. Bare output names go beside the data, and an existing figure at the chosen path is replaced. Requires NumPy and Matplotlib.

### `global-bond` — bond lengths across a trajectory

Collect distances from each atom of element A to neighboring atoms of element B within a cutoff, across **all frames** of an ASE-readable input:

```powershell
cckit global-bond trajectory.extxyz O Zr 2.8
cckit global-bond trajectory.extxyz O Zr 2.8 --plt
```

Writes all, short, and long bond distances to `*bands_dis_global.txt`; `--plt` adds KDE data and plots. Short/long windows are fixed at 1.80–2.20 Å and >2.20–2.60 Å, independent of the search cutoff.

### `local-bond` — bond lengths near hydrogen

For each H atom, find nearby A atoms within `cutoff1`, then measure their A–B bonds within `cutoff2`:

```powershell
cckit local-bond trajectory.extxyz O Zr 1.2 2.8
```

Writes `*bands_dis_local.txt`; `--plt` adds KDE data and plots. Uses the same short/long windows as `global-bond`. **Only the final frame is saved for trajectory input.**

### `surface-bond` — metal-oxygen lengths by slab layer

Analyze a static POSCAR with pymatgen, grouping metal atoms by Cartesian z height and plotting each layer's M–O neighbors.

```powershell
cckit surface-bond POSCAR --metals Zr
cckit surface-bond CONTCAR --cutoff 3.2 --layer-tol 1.0 --bandwidth 0.01 -o surface_bonds
```

The default M–O cutoff is **3 Å**. Each layer has a total z span of at most **1 Å**, numbered from top to bottom with the highest-z layer as layer 1. All metal elements are included by default, and `--metals Zr Hf` selects a subset. Multiple selected metals are pooled within each layer. Layers follow stored z coordinates, so place a contiguous slab parallel to xy. Neighbor searches are periodic along a/b by default. `--periodic-z` also includes c-periodic images. Distinct oxygen images count as separate neighbors, and every bond is assigned to its metal's layer.

Plots show frequency histograms on the left axis and Gaussian KDE density on the right axis, with eight layers per PNG. Each panel is taller, includes 35% vertical headroom above its peaks, and has its own legend fixed at the upper right. Near-equal lengths are grouped with a maximum total span of **0.001 Å**, adjustable with `--length-tol`, so numerical noise in equivalent bonds is counted together. Bar heights are the actual numbers of bonds, and their sum is the layer's total bond count. Bar centers and length marks use each group's mean length. Groups have visible gaps, and `--bar-width` sets their maximum display width in Å (default **0.01 Å**). The former `--bin-width` option is accepted as an alias for this width limit.

Plot text uses bold Arial, with metal-specific panel titles and axis labels such as `Al-O`. KDE curves use a thicker line for readability. Arial must be installed in the environment that generates the plots.

The absolute KDE bandwidth defaults to **0.02 Å**, adjustable with `--bandwidth` for narrow or separated peaks. This smoothing also handles a single bond or identical lengths. The bandwidth describes plotting resolution. Layers without bonds are retained in the report.

Writes `bonds.txt` (individual lengths, zero-based site indices and oxygen image shifts), `layers.txt` (membership, coordination and descriptive statistics), `histogram.txt` (group centers, counts and display widths), `kde.txt` (sampled density curves) and `distributions_*.png` into `<input-stem>_surface_bonds/` beside the input. Bare `-o` names also resolve beside the input. Existing output directories are refused. Requires pymatgen, NumPy and matplotlib.

### `oxygen-bvs` — bond-valence sums of oxygen sites

Use pymatgen to calculate the bond-valence sum (BVS) of each oxygen site in an ordered structure such as POSCAR, CONTCAR, or CIF.

```powershell
cckit oxygen-bvs CONTCAR
cckit oxygen-bvs ./strained/CONTCAR --cutoff 3.5 -o strained_bvs.txt
```

The periodic neighbor cutoff defaults to **4 Å**. The report lists each oxygen's zero-based index in the full structure, signed BVS, and absolute BVS. The terminal and report give the oxygen count and arithmetic means of both columns. POSCAR and CONTCAR inputs require element symbols.

Writes `<input-stem>_oxygen_bvs.txt` beside the structure. Bare `-o` filenames also resolve beside the input. An existing report at the chosen path is replaced.

### `hydrogen-state` — classify hydrogen in each frame

Count H bonded to O, isolated interstitial H, and other H with nearby atoms:

```powershell
cckit hydrogen-state trajectory.extxyz --OHdist 1.2 --r 2.0
```

`--OHdist` sets the O–H bonding cutoff; `--r` distinguishes isolated H from H with other neighbors. Writes per-frame counts and averages to `count_H_state.txt` and `count_H_state_avg.txt`.

### `hydrogen-vacancy` — count isolated hydrogen

Despite the command name, this script counts H atoms with **no neighboring atom** within a radius; it does not locate vacant H sites:

```powershell
cckit hydrogen-vacancy trajectory.extxyz --r 1.8
```

Writes per-frame counts and their mean to `count_H_vacancy.txt` and `count_H_vacancy_avg.txt`. The default radius is 1.8 Å.

### `cluster-connect` — scan fragmentation against distance

See how the fraction of fragmented frames changes with the connection cutoff:

```powershell
cckit cluster-connect --input dump.xyz --species H --min 1.5 --max 5.0 --points 25 --sampling_interval 10 --plot
```

Writes cutoff (Å) versus fragmented-frame percentage to `fragmentation_vs_cutoff.txt`; `--plot` adds a PNG. A frame is fragmented when the selected element forms more than one cluster, using periodic distances.

### `cluster-size` — summarize cluster sizes

Use one cutoff to count connected clusters of a selected element in sampled frames:

```powershell
cckit cluster-size --input dump.xyz --species H --cutoff 2.0 --sampling_interval 10
```

Writes cluster counts, size statistics, and the pooled size distribution to `cluster_statistics_<cutoff>.txt`. Connections use periodic distances below the cutoff; frames without the selected element are skipped.

### `find-vacancy` — locate missing element sites

Compare a defect-free reference with a defective structure or trajectory. Oxygen is the default element:

```powershell
cckit find-vacancy reference.extxyz defective.extxyz
cckit find-vacancy reference.extxyz defective.extxyz --method ws --tolerance 1.2
```

Choose density deficits (default) or reference-site matching (`--method ws`). Writes `oxygen_vacancies.extxyz` with `X` markers and `oxygen_vacancies.csv` with coordinates. Use `-o` / `--report` for other paths, or `--cores` to process frames in parallel. **Density peaks are candidate sites, not guaranteed vacancies.**

### `seg-cal` — average grain-boundary segregation concentration

Read paired segregation enthalpy and entropy values from two columns of a text or CSV file:

```powershell
cckit seg-cal enthalpy_entropy.csv 0.01 --temperature 1000 --energy-unit eV
```

Here, `0.01` is the bulk solute fraction and `1000` is temperature in K. Enthalpy and `T × entropy` must match `--energy-unit` (`eV` or `kJ/mol`). Writes the mean concentration and fit parameters to `<input-stem>_segregation.json` beside the input.

### `atom_displacement.py` — unfinished helper

Unfinished and **not available as a command**: lacks a CLI and a required NumPy import.

## NEB module: command reference

Prepare migration paths and visualize NEB images. `neb-movie` accepts `0` or `1` rather than `-h`.

### `align-neb` — align vacancy-migration endpoints

Start from a perfect structure and give the **zero-based** indices of the atoms whose sites are vacant in the initial and final states:

```powershell
cckit align-neb POSCAR 12 35 -e O
```

Writes atom-aligned endpoints to `POSCAR0` and `POSCAR1`; use `-o0` / `-o1` for other paths. Both selected sites must contain the chosen element, with at least one more atom of that element remaining.

### `neb-make` — interpolate NEB image structures

Interpolate between endpoint structures that have the same atom count, element order, and cell:

```powershell
cckit neb-make POSCAR0 POSCAR1 -n 5 -t 0.5
```

`-n 5` creates five intermediate images plus the endpoints, from `neb/00/POSCAR` through `neb/06/POSCAR` under the directory where you run the command. Uses periodic minimum-image interpolation, and `-t` sets endpoint autosort tolerance in Å. **POSCARs at the generated paths are replaced.** If you rerun with fewer images, any surplus directories from the previous run remain.

Use `neb-make` in place of `make-neb` in existing workflows.

### `neb-conti` — prepare NEB images for a restart

Run from the NEB calculation directory that contains `00`, `01`, `02`, and the other image directories:

```powershell
cckit neb-conti
```

Copies each non-empty `CONTCAR` in the numbered subdirectories directly below the current directory to `POSCAR` alongside it. **Existing POSCARs at those paths are overwritten.** Images with missing or empty `CONTCAR` files are skipped. The command lists every `POSCAR` it wrote.

### `neb-res` — summarize VASP NEB results

Run from the completed NEB calculation directory containing `00`, `01`, and the remaining image folders:

```bash
cckit neb-res
cckit neb-res --alt-dist
```

Reads VASP results using ASE, NumPy, SciPy, and Matplotlib. Writes `neb.dat`, `spline.dat`, `nebef.dat`, `exts.dat`, `mep.eps`, and structure movies (`movie.xyz`, `movie.vasp`, and `movie.XDATCAR` for fixed cells). For interior images, writes `fe.dat` and plots under `vaspgr/`. The terminal reports forward and reverse barriers using the fitted profile.

Each image, including the endpoints, needs an `OUTCAR` (plain, `.gz`, or `.bz2`) and a `CONTCAR` or `POSCAR`. Energies use the last completed ionic step's `E0` (`sigma → 0`). The interpolation uses cubic Hermite splines with tangent forces, or energy-only PCHIP when tangent forces are unavailable. `--alt-dist` projects fixed-cell displacements onto the mean force between images. For SS-NEB, the command reads the reported `NEBCELL` distances and writes additional per-atom profiles.

The original calculation files are read-only inputs. **A rerun replaces reports at the same paths.**

### `neb-movie` — collect NEB images into a trajectory

Run from a directory containing numeric image subdirectories. For images created by `neb-make`, first change to the generated `neb/` directory.

```powershell
cckit neb-movie 0
cckit neb-movie 1
```

`0` collects POSCARs; `1` prefers CONTCARs, falling back to POSCARs. Writes `movie.extxyz` in numeric image order, skipping missing structures.

### `png-to-mp4` — turn PNG files into a video

Run in the directory containing the PNG frames:

```powershell
cckit png-to-mp4 -o neb_animation.mp4 -f 10
```

Combines local PNGs in filename-number order. `-f` sets how many source images to show per second. For example, `-f 1` holds each PNG for one second. The encoder repeats each image as needed to reach at least 30 video frames per second while keeping the same display time for every image. Defaults to `animation.mp4` and 1.5 source images per second.

## NEP training module: command reference

Organize training data and compare DFT with NEP. Comparison commands require calorine and a trained potential; EOS fitting also needs pymatgen.

`dft1-to-nep` and `dft2-to-nep` write `energy` in eV, `forces` in eV/Å, and the full 3×3 `virial` tensor in eV, calculated as `-ASE stress × cell volume`. The previous `stress` and singular `force` fields are replaced by `virial` and `forces`.

Each frame also includes `virial_GPa`, the volume-normalized virial converted to GPa using ASE's unit constant (`virial / volume / ase.units.GPa`). Its nine components follow the same order as `virial`, with compression positive. This additional metadata leaves the NEP-standard `virial` field in eV.

### `dft1-to-nep` — recursively collect VASP results

Recursively collect and sample ionic frames from VASP result files under a calculation directory. For one result file with an optional initial skip, use `dft2-to-nep` instead:

```powershell
cckit dft1-to-nep --pos ./vasp_calculations --interval 10 --output dataset.xyz --flag apple
cckit dft1-to-nep --pos ./vasp_calculations --format xml --interval 10 --output dataset_xml.xyz --flag apple
```

`--interval N` samples each file independently from its first ionic step: `--interval 10` keeps steps 1, 11, 21, etc. Single-step files are always retained; the default interval 1 keeps every step. This also applies to XML inputs. The completion report lists the total frames read, interval, and frames written.

Defaults to `OUTCAR`; `--format xml` reads `vasp.xml` or `vasprun.xml`, preferring `vasp.xml` when both exist in one directory to avoid duplicate frames. Atomic positions use eight decimal places, and the per-atom force field is named `forces`. `--flag apple` adds `config_type=apple`; omit it to leave labels unset. The default `dataset.xyz` and bare `--output` filenames go under `--pos`; an output containing a directory is used as specified.

### `dft2-to-nep` — sample ionic steps from one VASP result file

Run in a calculation directory to retain relaxation or AIMD configurations from a single OUTCAR or VASP XML file:

```powershell
cckit dft2-to-nep
cckit dft2-to-nep vasp.xml --skip 5 --interval 10 --output sampled.xyz --flag apple
```

Reads only the specified file in the current directory (default `OUTCAR`). A `.xml` filename selects ASE's VASP XML reader; use `--format xml` for a renamed XML file. With no filename, `--format xml` selects `vasp.xml`, falling back to `vasprun.xml`. `--skip N` discards the first N ionic steps before `--interval N` selects every Nth remaining step; defaults keep every step. Writes extended XYZ beside the input, with eight-decimal atomic positions and the per-atom `forces` field; a bare `--output` filename also goes there. `--flag` optionally sets `config_type` on each frame.

### `merge-xyz` — combine structure datasets

Read every frame from each input file in the listed order:

```powershell
cckit merge-xyz train_a.xyz train_b.xyz -o combined.xyz
```

Writes extended XYZ; defaults to `out.xyz` in the current directory. **Existing output is replaced.**

### `config-type` — label configurations

Add the same `Config_type` metadata value to all selected frames:

```powershell
cckit config-type dataset.xyz bulk --slice 0:100
```

Labels all frames by default; the example selects frames 0–99. Writes `<input-stem>_config_type.extxyz` beside the input; `-o` selects another path.

### `eos-maker` — prepare and fit a VASP volume scan

Prepare volume-scaled VASP jobs, then fit completed calculations:

```powershell
cckit eos-maker make CONTCAR
cckit eos-maker fit .
```

`make` creates 11 volume-scaled jobs (0.97–1.02) beside the input, using local `INCAR-2` and `POTCAR`. Existing directories require `--overwrite`.

After VASP finishes, `fit` reads `V_*/OUTCAR` and writes EOS data, fit parameters, and `EOS.png` in the calculation root. Requires at least four distinct volumes; uses a Birch-Murnaghan fit.

### `eos2nep` — prepare EOS structures for NEP validation

Run from the directory containing the completed volume-scan jobs:

```powershell
cckit eos2nep
```

For each immediate subdirectory whose name starts with `V`, creates a matching directory under `eos-nep-valid/` and copies only `INCAR`, `CONTCAR`, `POSCAR`, and `OUTCAR`. ASE converts the copied `CONTCAR` to `CONTCAR.xyz` in extended XYZ format, preserving the cell and periodic boundaries for a NEP single-point energy calculation. The source directories stay untouched.

All four input files are required for each job. The command reports missing paths and refuses to overwrite an existing `eos-nep-valid/` directory.

### `neb2nep` — prepare NEB images for NEP validation

Run from the NEB calculation directory that contains the numbered image folders `00`, `01`, `02`, and so on:

```bash
cckit neb2nep
```

Creates matching copies under `neb-nep-valid/` and keeps `POSCAR` when present. If `CONTCAR` is missing or empty, copies the image's `POSCAR` to `CONTCAR` in the output folder. ASE exports each selected structure as `CONTCAR.xyz` in extended XYZ format with the cell and periodic boundaries. An image needs a non-empty `CONTCAR` or `POSCAR`.

For DFT energies, copies `OUTCAR` if present, or falls back to `vasprun.xml`. Only these exact filenames are eligible. If both are missing, the command reports that for the image and still exports its structure. The source directories and any existing `neb-nep-valid/` directory are kept intact.

### `compare-neb` — compare DFT and NEP energy barriers

Read numeric NEB image folders containing `OUTCAR` (or `OUTCAR.gz`) and `CONTCAR` or `POSCAR`:

```powershell
cckit compare-neb --neb ./neb_run --nep nep.txt --out barrier_comparison
```

Plots both energy profiles relative to their first image and reports the barriers. The example writes `barrier_comparison.txt` and `.png` in the current directory, plus `nebsample.xyz` in the NEB directory.

### `compare-eos` — compare DFT and NEP EOS curves

Read completed EOS calculations from `eos-maker`'s `V_*` subdirectories or legacy numeric subdirectories:

```powershell
cckit compare-eos --eos ./eos_runs --nep nep.txt --out eos_comparison
```

Compares fitted equilibrium volumes, bulk moduli, and per-atom energies. Each job needs `OUTCAR` (or `OUTCAR.gz`) and `CONTCAR` or `POSCAR`; at least four distinct volumes are required. The example writes `eos_comparison.txt` and `.png` in the current directory.

