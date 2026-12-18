# molsolvkit

**Two-solvent quantum solvation descriptors from SMILES** — MOPAC COSMO geometry optimization, ORCA SMD single points and Multiwfn molecular-surface analysis merged into **one CSV with 27 QM + 28 surface descriptors**.

[![CI](https://github.com/abhibiocompute/molsolvkit/actions/workflows/ci.yml/badge.svg)](https://github.com/abhibiocompute/molsolvkit/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/molsolvkit.svg)](https://pypi.org/project/molsolvkit/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

```
SMILES
  │  RDKit: charge/multiplicity, ETKDGv3 + MMFF94s 3D geometry
  ▼
For each configured solvent (one polar + one non-polar):
  1. MOPAC   PM7 optimization in COSMO with EPS=<solvent dielectric constant>
  2. ORCA    SMD single point (default B3LYP/def2-TZVP) on that MOPAC geometry
  3. orca_2mkl  job.gbw -> job.molden.input
  4. Multiwfn   quantitative surface analysis (0.001 a.u. density, ESP, 0.20 Bohr grid)
  ▼
Parse 13 QM + 14 surface descriptors per solvent
  + ΔE_SCF = E(non-polar) − E(polar)
  ▼
CSV: 27 QM + 28 surface = 55 descriptors (+ metadata / status)
```

The default solvent pair reproduces the water / 1-octanol workflow:

| slot | solvent spec | MOPAC COSMO | ORCA SMD |
|---|---|---|---|
| `--polar` | `water:78.4:WATER` | `EPS=78.4` | `SMDSOLVENT "WATER"` |
| `--nonpolar` | `octanol:9.86:1-OCTANOL` | `EPS=9.86` | `SMDSOLVENT "1-OCTANOL"` |

---

## Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Running on Linux and HPC](#running-on-linux-and-hpc)
- [Input formats](#input-formats)
- [Solvent configuration](#solvent-configuration)
- [What is computed](#what-is-computed)
- [Output columns and units](#output-columns-and-units)
- [CLI reference](#cli-reference)
- [Exploring options](#exploring-options)
- [Caching, work directory and resume](#caching-work-directory-and-resume)
- [Notes and troubleshooting](#notes-and-troubleshooting)
- [Development and tests](#development-and-tests)
- [Publishing (GitHub + PyPI)](#publishing-github--pypi)
- [Citation](#citation)

---

## Requirements

**Platform support:** **Linux is the primary platform** (workstations and HPC clusters); macOS works the same way. Windows is also supported — use the `.exe` names and PowerShell syntax shown in [Windows (PowerShell)](#windows-powershell). Note that ORCA defaults to a single thread on Windows (see [Notes and troubleshooting](#notes-and-troubleshooting)).

- Python ≥ 3.9 with `rdkit`, `pandas`, `openpyxl` (installed automatically with the package).
- **MOPAC** — MOPAC2016 or the open-source `mopac` build; must support `EPS=` COSMO geometry optimization.
- **ORCA** — with native SMD solvation and the bundled **`orca_2mkl`** utility in the same directory as `orca` (on Windows: `orca.exe` and `orca_2mkl.exe`).
- **Multiwfn** — no-GUI build recommended: `Multiwfn_noGUI` (on Windows: `Multiwfn_noGUI.exe`).

**Installing on Linux without root / on a shared cluster:** use a virtual environment or conda environment, or install for your user only:

```bash
python3 -m venv ~/venvs/molsolvkit
source ~/venvs/molsolvkit/bin/activate
pip install --upgrade pip
pip install molsolvkit

# or, without activating an environment:
pip install --user molsolvkit
```

The external programs are **not** bundled or redistributed by `molsolvkit`; install them separately (or load them via your cluster's `module load` system) and respect their licenses. `molsolvkit` only generates inputs, runs them in per-job folders, and parses their outputs.

> **Psi4 is intentionally not supported here.** Psi4 has no native SMD model (only PCM), so it cannot produce the SMD CDS correction or the SMD-corrected energies required for the 27 QM descriptors. ORCA is used for the QM stage and its `.gbw` feeds Multiwfn.

## Installation

```bash
# From PyPI (Linux, macOS, Windows)
pip install molsolvkit

# Directly from GitHub
pip install git+https://github.com/abhibiocompute/molsolvkit.git

# Development / editable install from a clone
git clone https://github.com/abhibiocompute/molsolvkit.git
cd molsolvkit
pip install -e .
```

This provides the `molsolvkit` command (and `python -m molsolvkit`).

## Quick start

The commands below use **Linux** paths and line continuations (`\`), since Linux/HPC is the primary target. Path arguments may point to an executable **or** to the folder containing it; adjust the paths to match your installation (they may be under `/opt/...`, `/apps/...`, `$HOME/...`, or a module-managed location — `which orca`, `which mopac` help).

```bash
# 1. Verify that paths, solvents and settings resolve
molsolvkit --check \
  --mopac-path "$HOME/mopac/build/mopac" \
  --orca-path "/opt/orca/orca" \
  --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI"

# 2. Explore the available choices
molsolvkit --list-solvents     # solvent presets: label, MOPAC EPS, ORCA SMD name
molsolvkit --list-methods      # MOPAC Hamiltonians, ORCA methods, suggested basis sets

# 3. Run the default two-solvent workflow on five example drugs (water + 1-octanol)
molsolvkit examples/five_drugs.csv \
  --mopac-path "$HOME/mopac/build/mopac" \
  --orca-path "/opt/orca/orca" \
  --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI" \
  --jobs 2 --qm-threads 8 \
  -o final.csv
```

The input file can be given in three equivalent ways:

```bash
molsolvkit five_drugs.csv ...              # positional
molsolvkit --input five_drugs.csv ...      # long option
molsolvkit -i five_drugs.csv ...           # short option
```

If `-o` is omitted, the CSV is written next to the input as `<input_stem>_descriptors.csv` (`descriptors.csv` in the current directory when using `--smiles`). Work files and cache go to `<output_stem>_work/` unless `--work-dir` is given.

Minimal output for one molecule:

```
id,smiles,smiles_canonical,charge,multiplicity,polar_solvent,polar_eps,polar_smd_solvent,
nonpolar_solvent,nonpolar_eps,nonpolar_smd_solvent,mopac_method,qm_method,qm_basis,
status,error,polar_status,polar_error,nonpolar_status,nonpolar_error,
E_Water_Ha,HOMO_Water_Ha,...,VirialRatio_Water,
E_Octanol_Ha,...,VirialRatio_Octanol,
Delta_E_Octanol_minus_Water_Ha,
MPI_Water_kcal_mol,...,Density_Water_g_cm3,
MPI_Octanol_kcal_mol,...,Density_Octanol_g_cm3
```

Default CSV width: **75 columns = 20 metadata + 27 QM + 28 surface**. `--rdkit-descriptors` appends 13 `rdkit_*` columns (88 total); `--no-surface` removes the 28 surface columns (47 total, no Multiwfn needed).

### Windows (PowerShell)

Every feature works on Windows too, using `.exe` paths and PowerShell's backtick (`` ` ``) as the line continuation:

```powershell
molsolvkit examples\five_drugs.csv `
  --mopac-path "C:\MOPAC2016\MOPAC2016.exe" `
  --orca-path "C:\ORCA\orca.exe" `
  --multiwfn-path "C:\Multiwfn\Multiwfn_noGUI.exe" `
  --jobs 2 --qm-threads 4 `
  -o final.csv
```

ORCA defaults to **1 thread** on Windows (parallel ORCA needs MPI); pass `--qm-threads N` explicitly if your MPI setup works. Multiwfn is usually `Multiwfn_noGUI.exe`.

## Running on Linux and HPC

- **Threads:** on Linux/macOS each ORCA job uses `logical CPUs / --jobs` threads by default (override with `--qm-threads N`); Multiwfn uses the same default (`--multiwfn-threads N`). With 32 logical CPUs and `--jobs 2 --qm-threads 8`, two molecules run concurrently with 8 ORCA threads each.
- **Long batches:** run inside `tmux`/`screen`, or under `nohup`:
  ```bash
  nohup molsolvkit molecules.csv \
    --mopac-path "$HOME/mopac/build/mopac" \
    --orca-path "/opt/orca/orca" \
    --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI" \
    --jobs 2 --qm-threads 8 --timeout 7200 \
    -o final.csv > molsolvkit.log 2>&1 &

  tail -f molsolvkit.log
  ```
- **Resume:** if the job is interrupted or some rows fail, rerun the same command with the same output/work directory; completed stages are reused and only missing/failed stages rerun. Use `--force` to recompute everything.
- **Compute nodes / schedulers:** for long batches on a cluster, run the **same `molsolvkit` command** inside your own scheduler job (PBS/Torque `qsub`, Slurm `sbatch`, etc.) on a compute node — login nodes are shared and often throttled. No scheduler scripts are shipped; keep `--jobs × --qm-threads` within the cores you requested, and optionally `export OMP_NUM_THREADS=1` before launching to stop OpenMP MOPAC from oversubscribing threads.
- **Shared clusters / no root:** install with `pip install --user molsolvkit` or activate a venv/conda environment; `module load` your MOPAC/ORCA/Multiwfn installation and pass the resulting executable paths (or put them on `PATH` and omit the path flags).
- **Scratch space:** ORCA and Multiwfn write sizeable temporary files; put `--work-dir` on a fast local disk (not a slow network mount). Spaces in installation paths are fine; if ORCA/MPI complains, use a work path without spaces.

## Input formats

| Format | Notes |
|---|---|
| `.csv`, `.tsv`, `.txt` | `.csv` comma separated, `.tsv` tab separated, `.txt` delimiter sniffed |
| `.xlsx` | first sheet by default, or `--sheet NAME` / `--sheet INDEX` |
| `.smi` | whitespace separated `SMILES [name]` per line; blank lines and `#` comments ignored |
| `--smiles "CCO" "c1ccccc1"` | one or more SMILES directly on the command line (IDs `mol_0001`, …) |

For table inputs the SMILES column is auto-detected (`smiles`, `SMI`, `canonical_smiles`, `structure`, …) or set with `--smiles-col NAME`. Optional columns:

| Column | Meaning | Default if absent |
|---|---|---|
| id | molecule ID used in the CSV and folder names | `mol_0001`, `mol_0002`, … |
| smiles | input structure | required |
| charge | total charge | formal charge encoded in the SMILES |
| multiplicity | spin multiplicity `2S+1` | inferred from radical electrons / electron parity |

Auto-detected ID names: `id`, `name`, `mol_id`, `molecule_id`, `compound_id`, `compound`, `ligand`, `title`. Auto-detected charge/multiplicity names: `charge`, `formal_charge`, `q` / `multiplicity`, `mult`, `spin_multiplicity`, `ms`. Override with `--id-col`, `--charge-col`, `--mult-col`.

Invalid SMILES, bad charge/multiplicity combinations and engine failures do not stop the batch: the row is kept with `status` `partial`/`failed` and a readable error.

## Solvent configuration

`molsolvkit` always runs **two solvent slots**:

- `--polar SPEC` (default `water:78.4:WATER`)
- `--nonpolar SPEC` (default `octanol:9.86:1-OCTANOL`)

A `SPEC` is one of:

| Form | Example | Behaviour |
|---|---|---|
| preset name | `water`, `octanol`, `hexane` | built-in EPS + ORCA SMD name |
| `PRESET:EPS` | `hexane:1.89` | overrides the dielectric constant used by MOPAC; SMD name from the preset |
| `NAME:EPS:ORCA_SMD_NAME` | `my_solvent:12.5:N-HEXANE` | complete custom specification; `NAME` becomes the column suffix (`MySolvent`) |

**Where EPS and the SMD name are used**

- **EPS** is passed to **MOPAC** as the COSMO keyword `EPS=<value>` for that solvent's geometry optimization:
  `PM7 EPS=78.4 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=1.0`.
- **ORCA_SMD_NAME** is passed to **ORCA** in the `%cpcm` block:
  ```
  %cpcm
    smd true
    SMDSOLVENT "1-OCTANOL"
  end
  ```
  ORCA's SMD model needs a valid named solvent (or the full set of SMD descriptors) for its non-electrostatic CDS term; `EPS` alone is not enough for SMD. Use names from ORCA's SMD solvent list (`molsolvkit --list-solvents` shows presets; any other valid ORCA SMD name can be used directly in the three-part form).

Each solvent gets its own MOPAC-optimized geometry, ORCA SMD single point and Multiwfn surface analysis. The polar and non-polar slots must have different names (they become column suffixes).

**`ΔE_SCF` convention:** `Delta_E_<NonPolar>_minus_<Polar>_Ha = E(non-polar) − E(polar)`; with the defaults this is `Delta_E_Octanol_minus_Water_Ha`.

### Built-in solvent presets

Run `molsolvkit --list-solvents` for the live table. EPS values are approximate dielectric constants for MOPAC COSMO (rounded for readability; edit/customise via a three-part spec if you need an exact value).

| Preset | EPS | ORCA SMD name | Aliases |
|---|---|---|---|
| `water` | 78.4 | `WATER` | `h2o` |
| `octanol` | 9.86 | `1-OCTANOL` | `1-octanol`, `1_octanol` |
| `hexane` | 1.89 | `N-HEXANE` | `n-hexane` |
| `cyclohexane` | 2.02 | `CYCLOHEXANE` | |
| `toluene` | 2.38 | `TOLUENE` | |
| `benzene` | 2.27 | `BENZENE` | |
| `chloroform` | 4.81 | `CHLOROFORM` | `chcl3` |
| `dichloromethane` | 9.08 | `DICHLOROMETHANE` | `dcm`, `ch2cl2` |
| `thf` | 7.58 | `TETRAHYDROFURAN` | `tetrahydrofuran` |
| `diethyl_ether` | 4.24 | `DIETHYL ETHER` | `ether` |
| `ethyl_acetate` | 6.02 | `ETHYL ACETATE` | `etoac` |
| `acetone` | 20.7 | `ACETONE` | |
| `acetonitrile` | 36.6 | `ACETONITRILE` | `mecn`, `ch3cn` |
| `methanol` | 32.7 | `METHANOL` | `meoh` |
| `ethanol` | 24.55 | `ETHANOL` | `etoh` |
| `propanol` | 20.1 | `1-PROPANOL` | `1-propanol`, `n-propanol` |
| `isopropanol` | 19.9 | `2-PROPANOL` | `2-propanol`, `ipa` |
| `butanol` | 17.5 | `1-BUTANOL` | `1-butanol`, `n-butanol` |
| `dmso` | 46.7 | `DIMETHYLSULFOXIDE` | `dimethylsulfoxide` |
| `dmf` | 37.2 | `N,N-DIMETHYLFORMAMIDE` | `dimethylformamide` |
| `carbon_tetrachloride` | 2.24 | `CARBON TETRACHLORIDE` | `ccl4` |
| `chlorobenzene` | 5.62 | `CHLOROBENZENE` | |
| `anisole` | 4.33 | `ANISOLE` | |
| `pyridine` | 12.9 | `PYRIDINE` | |
| `nitromethane` | 35.9 | `NITROMETHANE` | `meno2` |
| `dioxane` | 2.21 | `1,4-DIOXANE` | `1,4-dioxane` |

Examples:

```bash
# Water + n-hexane (preset)
molsolvkit mols.csv ... --polar water --nonpolar hexane

# Water + chloroform with explicit values
molsolvkit mols.csv ... --polar water:78.4:WATER --nonpolar chloroform:4.81:CHLOROFORM

# Fully custom second solvent (label, MOPAC EPS, ORCA SMD name)
molsolvkit mols.csv ... --nonpolar my_solvent:12.5:N-HEXANE
# -> columns such as E_MySolvent_Ha, MPI_MySolvent_kcal_mol,
#    Delta_E_MySolvent_minus_Water_Ha
```

## What is computed

### 1. RDKit preparation

SMILES → canonical SMILES, resolved charge/multiplicity, 3D embedding with ETKDGv3 (random-coordinate retry if needed) and MMFF94s optimization (UFF fallback, or unoptimized if no force-field parameters exist). With `--conformers N` several conformers are embedded and the lowest-energy one is used. `--largest-fragment` keeps only the largest fragment (salts/solvates).

### 2. MOPAC COSMO geometry optimization (per solvent)

Default input line (task `opt`):

```
PM7 EPS=78.4 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=1.0
```

- Available Hamiltonians: `AM1`, `PM3`, `PM6`, `PM6-D3`, `PM6-D3H4`, `PM6-D3H4X`, `PM6-DH2`, `PM7`, `PM7-TS`, `RM1`, `MNDO`, `MNDOD` (`--mopac-method`).
- `MS=(multiplicity−1)/2`; open-shell species (multiplicity > 1) also get `UHF`.
- `--mopac-keywords` replaces the default `EF GNORM=1.0` (use e.g. `--mopac-keywords "EF GNORM=0.01 PRECISE"` or `--mopac-keywords ""`).
- `--mopac-task sp` adds `1SCF` and uses the RDKit geometry for ORCA.
- Final geometry is read from the full-precision `FINAL GEOMETRY OBTAINED` block of `job.arc` (falling back to the geometry tables in `job.out`, which may be printed with fewer decimals).
- If MOPAC fails for a solvent, that solvent's ORCA/Multiwfn stages are skipped (the solvent is marked failed). With `--fallback-rdkit`, ORCA instead runs on the RDKit geometry and the solvent is marked `partial` with the MOPAC error recorded.

### 3. ORCA SMD single point (per solvent)

Default route:

```
! B3LYP def2-TZVP TightSCF
%pal nprocs <qm-threads> end        # only if --qm-threads > 1
%maxcore <memory_mb / threads, min 300>
%cpcm
  smd true
  SMDSOLVENT "WATER"                # or the configured SMD name
end
* xyz <charge> <multiplicity>
...
*
```

- `--qm-method` accepts labels mapped to ORCA keywords: `b3lyp` (`B3LYP`), `b3lyp-d3` (`B3LYP D3`), `b3lyp-d3bj` (`B3LYP D3BJ`), `b3lyp-d4`, `pbe0`, `pbe0-d3bj`, `pbe`, `pbe-d3bj`, `bp86`, `bp86-d3bj`, `tpss`, `tpssh`, `wb97x-d`, `wb97x-d3`, `wb97x-v`, `m06-2x` (`M062X`), `hf`, `mp2`; strings with spaces are passed as ORCA keywords directly.
- `--qm-basis` accepts any ORCA basis string, including compound basis/auxiliary keyword strings with spaces, e.g. `"def2-TZVP RIJCOSX def2/J"`.
- `--qm-extra` adds extra ORCA keywords: a single-line value such as `CHELPG` or `RIJCOSX def2/J` is appended to the `!` line; multi-line text or text starting with `%` is inserted verbatim after the `%cpcm` block. CHELPG is **not** needed for these descriptors and is omitted by default.
- Parsed from `job.out`:
  - `E` = ORCA `Total Energy` in the `TOTAL SCF ENERGY` block (the SMD-corrected energy; falls back to `Total Energy after SMD CDS correction` / `FINAL SINGLE POINT ENERGY` if needed);
  - HOMO/LUMO from the last `ORBITAL ENERGIES` table (for open-shell jobs the alpha / `SPIN UP` orbitals are used, matching the reference extraction scripts);
  - `Magnitude (a.u.)` dipole;
  - `SMD CDS free energy correction energy` (kcal/mol);
  - `Virial Ratio` (positive, as ORCA prints it).
- ORCA must terminate with a valid SMD output; missing SMD CDS or orbital data is reported as an ORCA parse failure.

### 4. Multiwfn molecular-surface analysis (per solvent)

1. `orca_2mkl job -molden` in a scratch folder containing a copy of the ORCA `job.gbw` → `job.molden.input`.
2. `Multiwfn_noGUI job.molden.input -nt <threads>` with the captured menu sequence on standard input:

   ```
   12     Quantitative analysis of molecular surface
   1  1   Electron density isosurface, isovalue 0.001 a.u.
   2  1   Electrostatic potential (ESP) mapped
   3  0.20 Grid spacing 0.20 Bohr
   0      Start analysis
   -1 -1  Leave menus
   q      Exit
   ```

3. The 14 requested descriptors are read from the last `Summary of surface analysis` block (the script requires `Surface analysis finished`). The scratch folder (copied `.gbw`, Molden file) is deleted afterwards; `multiwfn.out`, `multiwfn.err` and `multiwfn_commands.txt` are kept in `surface/`.

## Output columns and units

### Units summary

| Quantity | Unit |
|---|---|
| `E`, `HOMO`, `LUMO`, `Gap`, `Hardness`, `Electronegativity`, `IP`, `EA`, `Electrophilicity`, `Delta_E` | **Hartree (Ha)** |
| `Softness` | **Ha⁻¹**, default `S = 1/(2η) = 1/Gap`; `--legacy-softness` gives `S = 1/η = 2/Gap` |
| `Dipole` | **atomic units (a.u.)**; Debye = a.u. × 2.541746473 |
| `SMD_CDS` | **kcal/mol** (ORCA native) |
| `VirialRatio` | dimensionless, positive as printed by ORCA |
| `MPI`, `ESP_min`, `ESP_max`, `ESP_avg`, `ESP_avg_neg` | **kcal/mol** |
| `Sigma2_pos`, `Sigma2_neg` | **(kcal/mol)²** |
| `SA_nonpolar`, `SA_polar` | **Å²** |
| `Volume` | **Bohr³** |
| `Density` | **g/cm³** |
| `Sphericity`, `Nu`, `Skew_overall` | dimensionless |

Hartree values are rounded to 8 decimals; all other descriptor values to 6 decimals in the CSV. `{S}` below is the solvent suffix (`Water`, `Octanol`, or the CamelCase form of a custom label).

### Metadata columns (20)

`id`, `smiles`, `smiles_canonical`, `charge`, `multiplicity`, `polar_solvent`, `polar_eps`, `polar_smd_solvent`, `nonpolar_solvent`, `nonpolar_eps`, `nonpolar_smd_solvent`, `mopac_method`, `qm_method`, `qm_basis`, `status`, `error`, `polar_status`, `polar_error`, `nonpolar_status`, `nonpolar_error`.

- `status`: `ok` (both solvents ok), `partial` (at least one solvent produced some values), `failed` (no usable values, e.g. preparation failure or both solvents failed).
- `polar_status` / `nonpolar_status`: `ok` (MOPAC, ORCA and — if enabled — Multiwfn all ok), `partial` (ORCA values available but MOPAC fallback or surface failed), `failed` (no QM values for that solvent), `not_run` (preparation failed).
- `error` combines `Polar: <polar_error>; Nonpolar: <nonpolar_error>`.

### QM descriptors — 13 per solvent, 27 total

| # | Column template | Definition / formula (Hartree) |
|---|---|---|
| 1 | `E_{S}_Ha` | SCF energy in the solvent, after SMD CDS correction (`Total Energy` in ORCA's `TOTAL SCF ENERGY`) |
| 2 | `HOMO_{S}_Ha` | highest occupied orbital energy |
| 3 | `LUMO_{S}_Ha` | lowest unoccupied orbital energy |
| 4 | `Gap_{S}_Ha` | `LUMO − HOMO` |
| 5 | `Dipole_{S}_au` | dipole moment magnitude, a.u. |
| 6 | `Hardness_{S}_Ha` | `η = Gap / 2` |
| 7 | `Softness_{S}_Ha_inv` | `S = 1/(2η) = 1/Gap` (default); `1/η` with `--legacy-softness` |
| 8 | `Electronegativity_{S}_Ha` | `χ = −(HOMO + LUMO)/2` |
| 9 | `IP_{S}_Ha` | `I = −HOMO` |
| 10 | `EA_{S}_Ha` | `A = −LUMO` |
| 11 | `Electrophilicity_{S}_Ha` | `ω = χ²/(2η) = μ²/Gap` |
| 12 | `SMD_CDS_{S}_kcal_mol` | SMD cavity–dispersion–solvent-structure correction `G_cds` (kcal/mol) |
| 13 | `VirialRatio_{S}` | `−V/T` (virial ratio, positive as ORCA prints it) |

**Cross-solvent (1):**

| Column template | Definition (Hartree) |
|---|---|
| `Delta_E_{NonPolar}_minus_{Polar}_Ha` | `E(non-polar) − E(polar)`; default `Delta_E_Octanol_minus_Water_Ha` |

`13 × 2 + 1 = 27 QM descriptors`.

### Molecular-surface descriptors — 14 per solvent, 28 total

Regexes follow the reference `parse_surface.py`; where Multiwfn prints a value in two units, the parenthesised kcal/mol or second value is taken.

| # | Column template | Multiwfn quantity | Unit |
|---|---|---|---|
| 1 | `MPI_{S}_kcal_mol` | Molecular polarity index | kcal/mol |
| 2 | `ESP_min_{S}_kcal_mol` | Minimal ESP on the 0.001 a.u. isosurface | kcal/mol |
| 3 | `ESP_max_{S}_kcal_mol` | Maximal ESP | kcal/mol |
| 4 | `ESP_avg_{S}_kcal_mol` | Overall average ESP | kcal/mol |
| 5 | `ESP_avg_neg_{S}_kcal_mol` | Average ESP over negative regions | kcal/mol |
| 6 | `Sigma2_pos_{S}_kcal2_mol2` | Positive ESP variance `σ²_pos` | (kcal/mol)² |
| 7 | `Sigma2_neg_{S}_kcal2_mol2` | Negative ESP variance `σ²_neg` | (kcal/mol)² |
| 8 | `Nu_{S}` | Charge balance `ν` | dimensionless |
| 9 | `Skew_overall_{S}` | Overall ESP skewness | dimensionless |
| 10 | `SA_nonpolar_{S}_A2` | Surface area with `\|ESP\| ≤ 10 kcal/mol` | Å² |
| 11 | `SA_polar_{S}_A2` | Surface area with `\|ESP\| > 10 kcal/mol` | Å² |
| 12 | `Sphericity_{S}` | Sphericity of molecular volume | dimensionless |
| 13 | `Volume_{S}_Bohr3` | Volume enclosed by the 0.001 a.u. isosurface | Bohr³ |
| 14 | `Density_{S}_g_cm3` | Estimated density (mass / volume) | g/cm³ |

`14 × 2 = 28 surface descriptors`.

### Optional RDKit 2D descriptors (`--rdkit-descriptors`, default off)

`rdkit_formula` (string), `rdkit_mol_wt`, `rdkit_logp`, `rdkit_tpsa`, `rdkit_hbd`, `rdkit_hba`, `rdkit_rotatable_bonds`, `rdkit_rings`, `rdkit_aromatic_rings`, `rdkit_fraction_csp3`, `rdkit_heavy_atoms`, `rdkit_heteroatoms`, `rdkit_radical_electrons`.

## CLI reference

```
molsolvkit [FILE | --input FILE | -i FILE | --smiles SMILES ...] [options]
molsolvkit --check  --mopac-path ... --orca-path ... [--multiwfn-path ...] [options]
molsolvkit --list-solvents
molsolvkit --list-methods
```

### Input/output

| Option | Default | Description |
|---|---|---|
| `FILE`, `--input FILE`, `-i FILE` | – | input CSV/TSV/XLSX/TXT/SMI — positional or flag, all equivalent (mutually exclusive with `--smiles`) |
| `--smiles SMI [SMI ...]` | – | one or more SMILES strings |
| `--smiles-col`, `--id-col`, `--charge-col`, `--mult-col` | auto | explicit column names |
| `--sheet NAME_OR_INDEX` | first sheet | Excel sheet |
| `-o FILE`, `--output FILE` | `<input_stem>_descriptors.csv` | output CSV (`descriptors.csv` for `--smiles`) |
| `--work-dir DIR` | `<output_stem>_work` | inputs, raw outputs, cache |
| `--rdkit-descriptors` | off | add 13 `rdkit_*` columns |
| `--largest-fragment` | off | keep only the largest fragment |
| `--conformers N` | `1` | number of RDKit conformers ranked by MMFF94s/UFF |
| `--seed INT` | `0xF00D` | RDKit embedding seed (hex or decimal) |

### External programs

| Option | Description |
|---|---|
| `--mopac-path PATH` | MOPAC executable or folder (searched on PATH if omitted) |
| `--orca-path PATH` | ORCA executable or folder (searched on PATH if omitted) |
| `--multiwfn-path PATH` | Multiwfn executable or folder (required unless `--no-surface`) |
| `--orca-2mkl PATH` | `orca_2mkl` executable (default: beside ORCA, then PATH) |
| `--no-surface` | skip Multiwfn: output 27 QM descriptors only, no Multiwfn/orca_2mkl required |
| `--check` | resolve paths/settings, print configuration, exit |
| `--list-solvents` | print built-in solvent presets (EPS + ORCA SMD name), exit |
| `--list-methods` | print MOPAC Hamiltonians, ORCA method labels and suggested basis sets, exit |

### Solvents

| Option | Default | Description |
|---|---|---|
| `--polar SPEC` | `water:78.4:WATER` | polar solvent slot |
| `--nonpolar SPEC` | `octanol:9.86:1-OCTANOL` | non-polar/apolar solvent slot |
| `--legacy-softness` | off | use `S = 1/η` instead of default `S = 1/(2η)` (Ha⁻¹) |

### MOPAC

| Option | Default | Description |
|---|---|---|
| `--mopac-method METHOD` | `PM7` | Hamiltonian (see list above) |
| `--mopac-task {opt,sp}` | `opt` | geometry optimization or single point |
| `--mopac-threads N` | `1` | threads per MOPAC job |
| `--mopac-keywords "..."` | `EF GNORM=1.0` for opt, `""` for sp | extra MOPAC keywords; replaces the default |

### ORCA

| Option | Default | Description |
|---|---|---|
| `--qm-method METHOD` | `b3lyp` | method label or ORCA keywords |
| `--qm-basis BASIS` | `def2-TZVP` | basis set (may contain ORCA aux keywords) |
| `--qm-threads N` | auto | threads per ORCA job; on Linux/macOS defaults to logical CPUs / `--jobs`, on Windows defaults to 1 |
| `--qm-memory-mb N` | `4000` | memory budget per ORCA job (MB), divided across threads (min 300 MB/core) |
| `--qm-extra "..."` | – | extra ORCA keywords (e.g. `CHELPG`, `RIJCOSX def2/J`) or raw `%`-block lines |
| `--fallback-rdkit` | off | if MOPAC fails, run ORCA on the RDKit geometry instead of skipping that solvent |

### Multiwfn / runtime

| Option | Default | Description |
|---|---|---|
| `--multiwfn-threads N` | auto (CPUs / `--jobs`) | Multiwfn `-nt` threads |
| `--jobs N`, `-j N` | `1` | molecules processed in parallel |
| `--timeout SECONDS` | `0` (off) | timeout per external program call; process tree is killed on expiry |
| `--force` | off | ignore cached results and recompute everything |

Exit codes: `0` when the CSV was written (even if some rows failed — check `status`), `2` for configuration/input errors, `130` on Ctrl-C. Ctrl-C kills running engines; completed stages remain cached.

## Exploring options

Discover what is available without starting a calculation:

```bash
molsolvkit --help          # every option with its default, allowed values and examples
molsolvkit --list-solvents # solvent presets: label, MOPAC EPS, ORCA SMD name, aliases
molsolvkit --list-methods  # MOPAC Hamiltonians, ORCA method labels, suggested basis sets
molsolvkit --check --mopac-path ... --orca-path ... --multiwfn-path ...   # resolved settings summary
```

### MOPAC Hamiltonians (`--mopac-method`, default `PM7`)

| Method | When to use it |
|---|---|
| `PM7` (default) | general-purpose modern semiempirical model; balance of speed and accuracy |
| `PM6`, `PM6-D3`, `PM6-D3H4`, `PM6-D3H4X`, `PM6-DH2` | older parameterisation; dispersion/hydrogen-bond-corrected variants for non-covalent systems |
| `PM7-TS` | transition-state geometries only (not for minima) |
| `AM1`, `PM3` | older, very fast models; useful for quick comparisons |
| `RM1`, `MNDO`, `MNDOD` | alternative reparameterisations; `MNDOD` includes dispersion |

MOPAC only optimises the geometry (and provides the starting point for ORCA); the final descriptors come from ORCA + Multiwfn. `--mopac-task sp` skips optimisation and keeps the RDKit/MMFF geometry; `--mopac-keywords "EF GNORM=0.01 PRECISE"` gives tighter convergence than the default `EF GNORM=1.0`.

### ORCA methods (`--qm-method`) and basis sets (`--qm-basis`)

| `--qm-method` | ORCA keyword | Notes |
|---|---|---|
| `b3lyp` (default) | `B3LYP` | hybrid GGA; matches the reference 27-QM workflow |
| `b3lyp-d3bj` | `B3LYP D3BJ` | B3LYP + D3(BJ) dispersion (recommended for conformers/non-covalent) |
| `b3lyp-d3` | `B3LYP D3` | B3LYP + D3 zero-damping |
| `pbe0`, `pbe0-d3bj` | `PBE0`, `PBE0 D3BJ` | hybrid GGA alternative |
| `pbe`, `pbe-d3bj`, `bp86`, `bp86-d3bj` | `PBE`, `PBE D3BJ`, `BP86`, `BP86 D3BJ` | GGA functionals (cheaper, no exact exchange) |
| `wb97x-d`, `wb97x-d3`, `wb97x-v` | `wB97X-D`, `wB97X-D3`, `wB97X-V` | range-separated hybrids |
| `m06-2x` | `M062X` | Minnesota hybrid meta-GGA |
| `hf`, `mp2` | `HF`, `MP2` | Hartree–Fock / MP2 |

A string with spaces (e.g. `--qm-method "B3LYP D3BJ RIJCOSX"`) is passed to ORCA verbatim.

| `--qm-basis` | Speed / use |
|---|---|
| `def2-SVP` | fast screening; roughly 3–6× faster than `def2-TZVP` |
| `def2-TZVP` (default) | balanced triple-zeta for all elements |
| `def2-TZVPP` | larger triple-zeta; slower |
| `"def2-TZVP RIJCOSX def2/J"` | ORCA only: RIJCOSX approximation + auxiliary basis; often 2–5× faster hybrid SCF at essentially the same energy — **quote the string** |
| `6-31G*`, `6-31+G*`, `6-311G*` | Pople bases for light elements (`+` adds diffuse functions) |
| `cc-pVDZ`, `cc-pVTZ` | correlation-consistent bases; `cc-pVTZ` is expensive |

### What the runtime options control

| Option | Effect / guidance |
|---|---|
| `--jobs N`, `-j N` | molecules processed in parallel; each job runs its own MOPAC/ORCA/Multiwfn stages |
| `--qm-threads N` | ORCA threads per job (`%pal nprocs N end`); auto = logical CPUs / `--jobs` on Linux/macOS, 1 on Windows. Keep `--jobs × --qm-threads` within your CPU allocation. If parallel ORCA fails with an MPI/Tool-Parallel error, use `--qm-threads 1` or load the matching OpenMPI module |
| `--qm-memory-mb N` | memory budget per ORCA job (default 4000 MB), split across its threads |
| `--multiwfn-threads N` | OpenMP threads for Multiwfn (`-nt`); auto = CPUs / `--jobs` |
| `--mopac-threads N` | threads per MOPAC job (default 1; keep 1 with `--jobs > 1`) |
| `--mopac-keywords "..."` | replaces default `EF GNORM=1.0`; e.g. tighter optimisation, `PULAY` for difficult SCF |
| `--qm-extra "..."` | single line appended to ORCA's `!` line (`CHELPG`, `RIJCOSX def2/J`) or raw `%`-block lines inserted before the coordinates |
| `--timeout SECONDS` | per-call timeout for MOPAC/ORCA/orca_2mkl/Multiwfn; 0 = off; the whole process tree is killed on expiry |
| `--conformers N`, `--seed INT` | generate `N` RDKit conformers and keep the lowest MMFF94s/UFF energy (default 1, seed `0xF00D`) |
| `--largest-fragment` | keep only the largest fragment before computing (salts/solvates) |
| `--fallback-rdkit` | if MOPAC fails, still run ORCA on the RDKit geometry (row becomes `partial`) |
| `--legacy-softness` | use `S = 1/η` instead of the default `S = 1/(2η)` |
| `--rdkit-descriptors` | append 13 optional `rdkit_*` 2D descriptors (off by default, so the CSV stays at 75 columns) |
| `--force` | ignore the per-stage cache and recompute everything |
| `--no-surface` | skip Multiwfn (27 QM descriptors only; no Multiwfn/`orca_2mkl` needed) |

### Common recipes

```bash
# Fast screen (smaller basis; still PM7 geometry optimization + both solvents)
molsolvkit five_drugs.csv ... --qm-basis def2-SVP --jobs 4 --qm-threads 1

# Default production run, 4 molecules in parallel, serial ORCA (no MPI needed)
molsolvkit five_drugs.csv ... --jobs 4 --qm-threads 1 --multiwfn-threads 4

# Faster hybrid SCF at the same B3LYP/def2-TZVP level (quote the basis string)
molsolvkit five_drugs.csv ... --qm-basis "def2-TZVP RIJCOSX def2/J" --jobs 2 --qm-threads 8

# Dispersion-corrected functional
molsolvkit five_drugs.csv ... --qm-method b3lyp-d3bj

# PM6 geometry optimization with tighter convergence
molsolvkit five_drugs.csv ... --mopac-method PM6 --mopac-keywords "EF GNORM=0.01 PRECISE"

# 27 QM descriptors only (no Multiwfn); add RDKit 2D descriptors
molsolvkit five_drugs.csv ... --no-surface --rdkit-descriptors

# Custom solvent pair: water vs n-hexane
molsolvkit five_drugs.csv ... --polar water --nonpolar hexane

# CHELPG charges in ORCA output (not needed for the 55 descriptors)
molsolvkit five_drugs.csv ... --qm-extra CHELPG

# Old softness convention (S = 1/eta)
molsolvkit five_drugs.csv ... --legacy-softness
```

## Caching, work directory and resume

```
final_work/
└── 0001_ethanol/
    ├── geom.xyz                      # RDKit starting geometry
    ├── water/
    │   ├── mopac/                    # job.mop, job.out, job.arc, logs
    │   ├── orca/                     # job.inp, job.out (ORCA stdout), job.err, job.gbw
    │   ├── surface/                  # multiwfn.out, multiwfn.err, multiwfn_commands.txt
    │   ├── mopac_result.json         # cached parsed result + fingerprint
    │   ├── orca_result.json
    │   └── surface_result.json
    └── octanol/
        └── ...
```

- Each stage (MOPAC, ORCA, Multiwfn) caches its parsed result with a SHA-256 fingerprint. MOPAC: method, EPS, task, keywords, charge, multiplicity, RDKit geometry hash. ORCA: method, basis, SMD solvent name, charge, multiplicity, the exact geometry hash (MOPAC or RDKit fallback), extra keywords. Multiwfn: ORCA fingerprint + isovalue/mapped function/grid spacing.
- A stage is reused only if its fingerprint matches and its cached status is `ok`; failed stages are retried on the next run. Changing a flag, solvent, or input SMILES recomputes only the affected stages.
- If the cached ORCA result is `ok` but its `job.gbw` is missing while surface analysis is enabled, ORCA is rerun automatically.
- `--force` recomputes everything (use it after changing engine versions at the same path; the executable path/version is not part of the cache key).
- Engine jobs run inside their own folders with relative input names, so spaces in installation paths are fine.

## Notes and troubleshooting

- **No Psi4 mode.** Psi4 lacks native SMD; the 27-QM set requires ORCA's SMD output and ORCA's `.gbw` → Molden conversion for Multiwfn.
- **ORCA versions**: input uses the `%cpcm / smd true / SMDSOLVENT "..." / end` block and parsing targets the ORCA 5/6 SMD output fields (`Total Energy`, `SMD CDS free energy correction energy`, `Virial Ratio`, `Magnitude (a.u.)`, `ORBITAL ENERGIES`). If a different ORCA version renames a field, the row error reports exactly which value was missing.
- **ORCA output and logs**: ORCA writes to stdout/stderr, so `molsolvkit` captures them as `orca/job.out` and `orca/job.err` in the work directory (this is the first place to look when an ORCA step fails). A failed parallel ORCA run (e.g. `Tool-Parallel` / grid errors with a `shared_openmpi` build) usually means the matching OpenMPI runtime/module is not loaded; test with `--qm-threads 1` first, then load the OpenMPI version ORCA was built against for parallel runs, or use `--qm-threads 1 --jobs N` to parallelize across molecules instead.
- **ORCA threads**: on Linux/macOS each ORCA job defaults to logical CPUs / `--jobs` threads and runs in parallel (`%pal nprocs N end`) when that number is > 1. On Windows the default is 1 thread because parallel ORCA needs MPI; pass `--qm-threads N` if your MPI setup works, otherwise leave it at 1.
- **MOPAC keywords**: the default `EF GNORM=1.0` matches the reference workflow. For tighter geometries use e.g. `--mopac-keywords "EF GNORM=0.01 PRECISE"`; for a single point use `--mopac-task sp`.
- **CHELPG**: not an optimization keyword; it requests CHELPG charges and is not needed for the 55 descriptors. Add it manually with `--qm-extra CHELPG` if you want it in the ORCA output.
- **ORCA basis/aux keywords**: quote strings containing spaces, e.g. `--qm-basis "def2-TZVP RIJCOSX def2/J"`.
- **Multiwfn**: use a no-GUI build (`Multiwfn_noGUI`; on Windows `Multiwfn_noGUI.exe`). The copied `.gbw` and Molden file can be large but are deleted from `scratch/` after each analysis. `--multiwfn-threads` controls OpenMP threads; `OMP_STACKSIZE`/`KMP_STACKSIZE` default to 2000M if unset.
- **`orca_2mkl` not found**: pass `--orca-2mkl PATH`, or use `--no-surface` to run only the 27 QM descriptors.
- **MOPAC element coverage**: unsupported elements make that solvent's MOPAC step fail; downstream stages for that solvent are skipped (or `--fallback-rdkit` runs ORCA on the RDKit geometry).
- **Open-shell systems**: MOPAC receives `MS=(mult−1)/2` and `UHF` for multiplicity > 1; ORCA uses alpha (`SPIN UP`) orbitals for HOMO/LUMO. Specify `multiplicity` in the input for triplets and other high-spin states (e.g. O₂ `[O][O]` is detected as triplet from two radicals; `O=O` defaults to singlet).
- **Validation scope**: the parsers were developed against real-format ORCA SMD output (ORCA 6), MOPAC `.out`/`.arc` geometry blocks (MOPAC2012/2016 style, including open-shell SOMO/LUMO lines) and Multiwfn quantitative-surface summaries. CI uses realistic fixtures and fake engine wrappers, not the proprietary/external binaries. After installing with your engines, run a one-molecule smoke test (`--smiles CCO --no-surface`, then with surface) before launching a large batch.

## Development and tests

No external quantum-chemistry programs are needed for the test-suite: parser tests use realistic output snippets, and end-to-end tests use fake MOPAC / ORCA / `orca_2mkl` / Multiwfn wrappers that exercise two-solvent EPS geometries, SMD parsing, surface parsing, caching/resume, `--force`, partial failures, `--fallback-rdkit`, `--no-surface`, `--legacy-softness`, custom solvents and CLI errors.

```bash
python -m unittest discover -s tests -v     # 85 tests
```

Project layout:

```
molsolvkit/
  cli.py             argparse CLI, configuration summary, CSV writing
  config.py          engine path resolution, solvent presets/specs, run environments
  runner.py          subprocess runner (stdin forwarding, timeout/kill, logs)
  inputs.py          CSV/TSV/XLSX/TXT/SMI loading and column detection
  chem.py            RDKit parsing, descriptors, ETKDGv3/MMFF94s embedding, XYZ helpers
  mopac.py           MOPAC COSMO input/run/parsing, .arc/.out geometry extraction
  orca.py            ORCA SMD input/run/parsing (energies, orbitals, dipole, CDS, virial)
  surface.py         orca_2mkl + Multiwfn surface analysis runner and parser
  qm_descriptors.py  descriptor definitions, formulas, column templates, units, rounding
  pipeline.py        two-solvent orchestration, caching, parallelism, result table
examples/molecules.csv     sample SMILES table
examples/five_drugs.csv    five example drugs (aspirin, caffeine, ibuprofen, paracetamol, naproxen)
tests/                     unittest suite + fake engines
.github/workflows/   ci.yml (tests) and release.yml (PyPI trusted publishing)
```

## Publishing (GitHub + PyPI)

The repository is prepared for `https://github.com/abhibiocompute/molsolvkit`.

1. Create an **empty public GitHub repository** `abhibiocompute/molsolvkit` (no README/license/gitignore).
2. This folder is already a git repository (`main` branch, initial commit, `origin` remote pointing to that URL), so simply push:
   ```bash
   git push -u origin main
   ```
   If you start from a fresh copy without `.git`:
   ```bash
   git init -b main
   git add .
   git commit -m "Initial release of molsolvkit"
   git remote add origin https://github.com/abhibiocompute/molsolvkit.git
   git push -u origin main
   ```
   CI (`.github/workflows/ci.yml`) runs on Ubuntu and Windows for Python 3.10–3.12. `pip install git+https://github.com/abhibiocompute/molsolvkit.git` works immediately.
3. On PyPI, add a **pending Trusted Publisher** (PyPI → Publishing → Add a new pending publisher):
   - GitHub owner: `abhibiocompute`
   - Repository: `molsolvkit`
   - Workflow name: `release.yml`
   - Environment name: `pypi`
4. On GitHub: **Settings → Environments → New environment** → name it `pypi` (optionally restrict to tags `v*`).
5. Release:
   ```bash
   git tag v0.1.3
   git push origin v0.1.3
   ```
   `.github/workflows/release.yml` runs tests, checks that the tag matches the `pyproject.toml` version, builds sdist/wheel, validates with `twine check`, and publishes to PyPI using OIDC trusted publishing. Replace `v0.1.3` with the version in `pyproject.toml` for every new release (PyPI does not allow re-uploading an existing version).
6. Users install with `pip install molsolvkit`. For a new version, bump `version` in `pyproject.toml` (and `CITATION.cff`), commit, and push the matching `vX.Y.Z` tag.

## Citation

If you use `molsolvkit` in your research, please cite the software (see `CITATION.cff`) and the underlying methods/programs:

- A. V. Marenich, C. J. Cramer, D. G. Truhlar, *J. Phys. Chem. B* **2009**, 113, 6378–6396 (SMD solvation model).
- MOPAC (J. J. P. Stewart; MOPAC2016 / open-source MOPAC), ORCA (F. Neese et al.), Multiwfn (T. Lu, F. Chen, *J. Mol. Graph. Model.* **2012**, 38, 314–323 and related papers), RDKit.
