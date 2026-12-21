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
  1. MOPAC      PM7 optimization in COSMO with EPS=<solvent dielectric constant>
  2. ORCA       SMD single point (default B3LYP/def2-TZVP) on that MOPAC geometry
  3. orca_2mkl  job.gbw -> job.molden.input
  4. Multiwfn   quantitative surface analysis (0.001 a.u. density, ESP, 0.20 Bohr grid)
  ▼
Parse 13 QM + 14 surface descriptors per solvent
  + ΔE_SCF = E(non-polar) − E(polar)
  ▼
CSV: 27 QM + 28 surface = 55 descriptors (+ metadata / status)
```

| slot | default solvent spec | MOPAC COSMO | ORCA SMD |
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
- [Options](#options)
- [Caching, work directory and resume](#caching-work-directory-and-resume)
- [Notes and troubleshooting](#notes-and-troubleshooting)
- [Development and tests](#development-and-tests)
- [Citation](#citation)

---

## Requirements

**Platform support:** Linux is the primary platform (workstations and HPC clusters); macOS works the same way. Windows is supported using `.exe` paths and PowerShell syntax. On Linux/macOS, ORCA and Multiwfn default to logical CPUs / `--jobs` threads; on Windows ORCA defaults to 1 thread because parallel ORCA needs MPI.

- Python ≥ 3.9 with `rdkit`, `pandas`, `openpyxl` (installed with the package).
- **MOPAC** — MOPAC2016 or the open-source `mopac` build; must support `EPS=` COSMO geometry optimization.
- **ORCA** — with native SMD solvation and the bundled `orca_2mkl` in the same directory as `orca` (`orca.exe` on Windows).
- **Multiwfn** — no-GUI build recommended: `Multiwfn_noGUI` (`Multiwfn_noGUI.exe` on Windows).

On a shared cluster, install with a venv/conda environment or `pip install --user molsolvkit` (see [Installation](#installation)).

The external programs are **not** bundled; install them separately and respect their licenses.

## Installation

```bash
# From PyPI
pip install molsolvkit

# Directly from GitHub
pip install git+https://github.com/abhibiocompute/molsolvkit.git

# Development / editable install
git clone https://github.com/abhibiocompute/molsolvkit.git
cd molsolvkit
pip install -e .
```

This provides the `molsolvkit` command (and `python -m molsolvkit`). On a shared cluster without root:

```bash
python3 -m venv ~/venvs/molsolvkit && source ~/venvs/molsolvkit/bin/activate
pip install --upgrade pip && pip install molsolvkit
# or: pip install --user molsolvkit
```

## Quick start

Linux commands (paths may point to an executable **or** its folder):

```bash
# 1. Verify paths, solvents and settings
molsolvkit --check \
  --mopac-path "$HOME/mopac/build/mopac" \
  --orca-path "/opt/orca/orca" \
  --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI"

# 2. Explore choices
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

Input can be given positionally (`molsolvkit FILE ...`), with `--input FILE`, or with `-i FILE`. If `-o` is omitted, the CSV is written next to the input as `<input_stem>_descriptors.csv` (`descriptors.csv` with `--smiles`). Work files/cache go to `<output_stem>_work/` unless `--work-dir` is given.

Default CSV: **75 columns = 20 metadata + 27 QM + 28 surface**. `--rdkit-descriptors` adds 13 `rdkit_*` columns (88 total); `--no-surface` drops the 28 surface columns (47 total, no Multiwfn needed).

```csv
id,smiles,smiles_canonical,charge,multiplicity,polar_solvent,polar_eps,polar_smd_solvent,
nonpolar_solvent,nonpolar_eps,nonpolar_smd_solvent,mopac_method,qm_method,qm_basis,
status,error,polar_status,polar_error,nonpolar_status,nonpolar_error,
E_Water_Ha,HOMO_Water_Ha,...,VirialRatio_Water,
E_Octanol_Ha,...,VirialRatio_Octanol,
Delta_E_Octanol_minus_Water_Ha,
MPI_Water_kcal_mol,...,Density_Water_g_cm3,
MPI_Octanol_kcal_mol,...,Density_Octanol_g_cm3
```

### Windows (PowerShell)

Use `.exe` paths and backtick (`` ` ``) as the line continuation:

```powershell
molsolvkit examples\five_drugs.csv `
  --mopac-path "C:\MOPAC2016\MOPAC2016.exe" `
  --orca-path "C:\ORCA\orca.exe" `
  --multiwfn-path "C:\Multiwfn\Multiwfn_noGUI.exe" `
  --jobs 2 --qm-threads 4 `
  -o final.csv
```

## Running on Linux and HPC

- **Threads:** ORCA and Multiwfn default to logical CPUs / `--jobs` threads per job (override with `--qm-threads` / `--multiwfn-threads`). Keep `--jobs × --qm-threads` within your CPU allocation; if parallel ORCA fails, use `--qm-threads 1` (or load the matching OpenMPI module) and parallelize across molecules with `--jobs`.
- **Resume:** rerun the same command to reuse cached stages and retry only failed/missing ones; `--force` recomputes everything. For long batches, run inside `tmux`/`screen`/`nohup` or your own `qsub`/`sbatch` job on a compute node (login nodes are shared/throttled).
- **Cluster notes:** `module load` MOPAC/ORCA/Multiwfn and pass their paths; put `--work-dir` on a fast local disk. `export OMP_NUM_THREADS=1` is optional and stops OpenMP MOPAC from oversubscribing threads.

## Input formats

| Format | Notes |
|---|---|
| `.csv`, `.tsv`, `.txt` | `.csv` comma separated, `.tsv` tab separated, `.txt` delimiter sniffed |
| `.xlsx` | first sheet by default, or `--sheet NAME` / `--sheet INDEX` |
| `.smi` | whitespace separated `SMILES [name]` per line; blank lines and `#` comments ignored |
| `--smiles "CCO" "c1ccccc1"` | one or more SMILES directly on the command line (IDs `mol_0001`, …) |

The SMILES column is auto-detected (`smiles`, `SMI`, `canonical_smiles`, `structure`, …) or set with `--smiles-col NAME`. Optional columns:

| Column | Meaning | Default if absent |
|---|---|---|
| id | molecule ID used in the CSV and folder names | `mol_0001`, `mol_0002`, … |
| smiles | input structure | required |
| charge | total charge | formal charge encoded in the SMILES |
| multiplicity | spin multiplicity `2S+1` | 1 + radical electrons (electron-parity fallback) |

Auto-detected ID names: `id`, `name`, `mol_id`, `molecule_id`, `compound_id`, `compound`, `ligand`, `title`; charge/multiplicity: `charge`, `formal_charge`, `q` / `multiplicity`, `mult`, `spin_multiplicity`, `ms`. Override with `--id-col`, `--charge-col`, `--mult-col`.

Invalid SMILES, inconsistent charge/multiplicity and engine failures do not stop the batch: the row is kept with `status` `partial`/`failed` and an error message.

## Solvent configuration

Two solvent slots: `--polar SPEC` (default `water:78.4:WATER`) and `--nonpolar SPEC` (default `octanol:9.86:1-OCTANOL`). A `SPEC` is:

| Form | Example | Behaviour |
|---|---|---|
| preset name | `water`, `octanol`, `hexane` | built-in EPS + ORCA SMD name |
| `PRESET:EPS` | `hexane:1.89` | overrides the MOPAC COSMO dielectric constant; SMD name from the preset |
| `NAME:EPS:ORCA_SMD_NAME` | `my_solvent:12.5:N-HEXANE` | custom solvent; `NAME` becomes the column suffix (`MySolvent`) |

- **EPS** is passed to MOPAC as `EPS=<value>` for that solvent's COSMO geometry optimization.
- **ORCA_SMD_NAME** is passed to ORCA as `SMDSOLVENT "<name>"` in the `%cpcm` SMD block. SMD requires a valid named ORCA solvent (EPS alone is not enough for the non-electrostatic CDS term); any valid ORCA SMD name can be used in the three-part form.

Each solvent gets its own MOPAC geometry, ORCA single point and Multiwfn surface analysis. The two slots must have different names. `Delta_E_<NonPolar>_minus_<Polar>_Ha = E(non-polar) − E(polar)` (default `Delta_E_Octanol_minus_Water_Ha`).

Common presets (run `molsolvkit --list-solvents` for all 26 presets and aliases):

| Preset | EPS | ORCA SMD name |
|---|---|---|
| `water` | 78.4 | `WATER` |
| `octanol` | 9.86 | `1-OCTANOL` |
| `hexane` | 1.89 | `N-HEXANE` |
| `ethanol` | 24.55 | `ETHANOL` |
| `chloroform` | 4.81 | `CHLOROFORM` |
| `dmso` | 46.7 | `DIMETHYLSULFOXIDE` |

## What is computed

### 1. RDKit preparation

SMILES → canonical SMILES, resolved charge/multiplicity, 3D embedding with ETKDGv3 (random-coordinate retry if needed) and MMFF94s optimization (UFF fallback). `--conformers N` embeds several conformers and keeps the lowest-energy one; `--largest-fragment` keeps only the largest fragment (salts/solvates).

### 2. MOPAC COSMO geometry optimization (per solvent)

Default keyword line (task `opt`): `PM7 EPS=<epsilon> XYZ CHARGE=<q> MS=<(mult−1)/2> THREADS=<n> EF GNORM=1.0`.

- Hamiltonians: `AM1`, `PM3`, `PM6`, `PM6-D3`, `PM6-D3H4`, `PM6-D3H4X`, `PM6-DH2`, `PM7`, `PM7-TS`, `RM1`, `MNDO`, `MNDOD`.
- Open-shell species (multiplicity > 1) also receive `UHF`.
- `--mopac-task sp` adds `1SCF` and keeps the RDKit geometry; `--mopac-keywords` replaces the default `EF GNORM=1.0`.
- If MOPAC fails for a solvent, that solvent's ORCA/Multiwfn stages are skipped (solvent marked failed); with `--fallback-rdkit`, ORCA runs on the RDKit geometry instead and the solvent is marked `partial`.

### 3. ORCA SMD single point (per solvent)

Default route: **B3LYP/def2-TZVP TightSCF with SMD** (`%cpcm` block with the configured `SMDSOLVENT`; `%pal nprocs N end` only when `--qm-threads > 1`).

### 4. Multiwfn molecular-surface analysis (per solvent)

`orca_2mkl job -molden` → `Multiwfn_noGUI` quantitative surface analysis on the 0.001 a.u. electron-density isosurface with ESP mapped and 0.20 Bohr grid spacing (via standard input menu; outputs kept in `surface/`).

## Output columns and units

### Units summary

| Quantity | Unit |
|---|---|
| `E`, `HOMO`, `LUMO`, `Gap`, `Hardness`, `Electronegativity`, `IP`, `EA`, `Electrophilicity`, `Delta_E` | **Hartree (Ha)** |
| `Softness` | **Ha⁻¹**, default `S = 1/(2η) = 1/Gap`; `--legacy-softness` gives `S = 1/η = 2/Gap` |
| `Dipole` | **atomic units (a.u.)**; Debye = a.u. × 2.541746473 |
| `SMD_CDS` | **kcal/mol** |
| `VirialRatio` | dimensionless, positive as ORCA prints it |
| `MPI`, `ESP_min`, `ESP_max`, `ESP_avg`, `ESP_avg_neg` | **kcal/mol** |
| `Sigma2_pos`, `Sigma2_neg` | **(kcal/mol)²** |
| `SA_nonpolar`, `SA_polar` | **Å²** |
| `Volume` | **Bohr³** |
| `Density` | **g/cm³** |
| `Sphericity`, `Nu`, `Skew_overall` | dimensionless |

Hartree values are rounded to 8 decimals; other descriptors to 6 decimals. `{S}` is the solvent suffix (`Water`, `Octanol`, or the CamelCase form of a custom label).

### Metadata columns (20)

`id`, `smiles`, `smiles_canonical`, `charge`, `multiplicity`, `polar_solvent`, `polar_eps`, `polar_smd_solvent`, `nonpolar_solvent`, `nonpolar_eps`, `nonpolar_smd_solvent`, `mopac_method`, `qm_method`, `qm_basis`, `status`, `error`, `polar_status`, `polar_error`, `nonpolar_status`, `nonpolar_error`.

- `status`: `ok` (both solvents ok), `partial` (some values available), `failed` (no usable values).
- `polar_status` / `nonpolar_status`: `ok`, `partial`, `failed`, or `not_run` (preparation failed).
- `error`: combines `Polar: <polar_error>; Nonpolar: <nonpolar_error>`.

### QM descriptors — 13 per solvent, 27 total

| # | Column template | Definition / formula (Hartree) |
|---|---|---|
| 1 | `E_{S}_Ha` | SCF energy in the solvent, after SMD CDS correction |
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
| 13 | `VirialRatio_{S}` | `−V/T` (positive as ORCA prints it) |

**Cross-solvent (1):** `Delta_E_{NonPolar}_minus_{Polar}_Ha` = `E(non-polar) − E(polar)` (default `Delta_E_Octanol_minus_Water_Ha`). Total: `13 × 2 + 1 = 27 QM descriptors`.

### Molecular-surface descriptors — 14 per solvent, 28 total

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

Total: `14 × 2 = 28 surface descriptors`.

### Optional RDKit 2D descriptors (`--rdkit-descriptors`, default off)

`rdkit_formula`, `rdkit_mol_wt`, `rdkit_logp`, `rdkit_tpsa`, `rdkit_hbd`, `rdkit_hba`, `rdkit_rotatable_bonds`, `rdkit_rings`, `rdkit_aromatic_rings`, `rdkit_fraction_csp3`, `rdkit_heavy_atoms`, `rdkit_heteroatoms`, `rdkit_radical_electrons`.

## Options

Discover choices without running a calculation:

```bash
molsolvkit --help            # every option with defaults, allowed values and examples
molsolvkit --list-solvents   # all solvent presets + aliases
molsolvkit --list-methods    # MOPAC Hamiltonians, ORCA method labels, suggested bases
molsolvkit --check --mopac-path ... --orca-path ... --multiwfn-path ...
```

### Input / output

| Option | Default | Description |
|---|---|---|
| `FILE`, `--input FILE`, `-i FILE` | – | input CSV/TSV/XLSX/TXT/SMI (positional or flag; exclusive with `--smiles`) |
| `--smiles SMI [SMI ...]` | – | one or more SMILES strings |
| `--smiles-col`, `--id-col`, `--charge-col`, `--mult-col` | auto | explicit column names |
| `--sheet NAME_OR_INDEX` | first sheet | Excel sheet |
| `-o FILE`, `--output FILE` | `<input_stem>_descriptors.csv` | output CSV (`descriptors.csv` with `--smiles`) |
| `--work-dir DIR` | `<output_stem>_work` | raw engine files, logs and cache |
| `--rdkit-descriptors` | off | add 13 `rdkit_*` columns |
| `--largest-fragment` | off | keep only the largest fragment |
| `--conformers N` | `1` | RDKit conformers ranked by MMFF94s/UFF |
| `--seed INT` | `0xF00D` | RDKit embedding seed (hex or decimal) |

### External programs

| Option | Description |
|---|---|
| `--mopac-path PATH` | MOPAC executable or folder (default: search PATH) |
| `--orca-path PATH` | ORCA executable or folder (default: search PATH) |
| `--multiwfn-path PATH` | Multiwfn executable or folder (required unless `--no-surface`) |
| `--orca-2mkl PATH` | `orca_2mkl` executable (default: beside ORCA, then PATH) |
| `--no-surface` | skip Multiwfn: 27 QM descriptors only; no Multiwfn/`orca_2mkl` needed |
| `--check` | resolve paths/settings and print configuration, exit |
| `--list-solvents` | print solvent presets, exit |
| `--list-methods` | print MOPAC Hamiltonians, ORCA method labels and suggested bases, exit |

### Solvents

| Option | Default | Description |
|---|---|---|
| `--polar SPEC` | `water:78.4:WATER` | polar solvent slot |
| `--nonpolar SPEC` | `octanol:9.86:1-OCTANOL` | non-polar/apolar solvent slot |
| `--legacy-softness` | off | use `S = 1/η` instead of `S = 1/(2η)` |

### MOPAC

| Option | Default | Description |
|---|---|---|
| `--mopac-method METHOD` | `PM7` | Hamiltonian (list above) |
| `--mopac-task {opt,sp}` | `opt` | geometry optimization or single point |
| `--mopac-threads N` | `1` | threads per MOPAC job (keep 1 with `--jobs > 1`) |
| `--mopac-keywords "..."` | `EF GNORM=1.0` (opt), `""` (sp) | extra MOPAC keywords; replaces the default |

### ORCA / Multiwfn

| Option | Default | Description |
|---|---|---|
| `--qm-method METHOD` | `b3lyp` | method label or ORCA keywords |
| `--qm-basis BASIS` | `def2-TZVP` | basis set or ORCA basis/aux keywords |
| `--qm-threads N` | auto | threads per ORCA job (logical CPUs / `--jobs`) |
| `--qm-memory-mb N` | `4000` | memory budget per ORCA job (MB), split across threads (min 300 MB/core) |
| `--qm-extra "..."` | – | extra ORCA keywords appended to the `!` line (e.g. `RIJCOSX def2/J`), or raw `%`-block lines |
| `--fallback-rdkit` | off | if MOPAC fails, run ORCA on the RDKit geometry |
| `--multiwfn-threads N` | auto | Multiwfn `-nt` threads (logical CPUs / `--jobs`) |

### Runtime

| Option | Default | Description |
|---|---|---|
| `--jobs N`, `-j N` | `1` | molecules processed in parallel |
| `--timeout SECONDS` | `0` (off) | per-call timeout for each engine; process tree killed on expiry |
| `--force` | off | ignore cached results and recompute everything |

Exit codes: `0` when the CSV was written (even if some rows failed — check `status`), `2` for configuration/input errors, `130` on Ctrl-C (completed stages remain cached).

### Methods and basis sets

MOPAC Hamiltonians (`--mopac-method`): `PM7` (default, general-purpose), `PM6` / `PM6-D3` / `PM6-D3H4` / `PM6-D3H4X` / `PM6-DH2` (older and dispersion/hydrogen-bond-corrected variants), `PM7-TS` (transition states only), `AM1`, `PM3`, `RM1`, `MNDO`, `MNDOD`.

| `--qm-method` | ORCA keyword | Notes |
|---|---|---|
| `b3lyp` (default) | `B3LYP` | hybrid GGA; matches the reference workflow |
| `b3lyp-d3bj`, `b3lyp-d3` | `B3LYP D3BJ`, `B3LYP D3` | dispersion-corrected |
| `pbe0`, `pbe0-d3bj`, `pbe`, `pbe-d3bj`, `bp86`, `bp86-d3bj` | `PBE0`, `PBE0 D3BJ`, `PBE`, `PBE D3BJ`, `BP86`, `BP86 D3BJ` | hybrid / GGA alternatives |
| `wb97x-d`, `wb97x-d3`, `wb97x-v`, `m06-2x`, `hf`, `mp2` | `wB97X-D`, `wB97X-D3`, `wB97X-V`, `M062X`, `HF`, `MP2` | range-separated hybrids, meta-GGA, HF, MP2 |

A string with spaces (e.g. `--qm-method "B3LYP D3BJ RIJCOSX"`) is passed to ORCA verbatim.

| `--qm-basis` | Speed / use |
|---|---|
| `def2-SVP` | fast screening; roughly 3–6× faster than `def2-TZVP` |
| `def2-TZVP` (default) | balanced triple-zeta for all elements |
| `"def2-TZVP RIJCOSX def2/J"` | ORCA only: RIJCOSX approximation + aux basis; often 2–5× faster hybrid SCF — quote the string |
| `6-31G*`, `6-31+G*`, `6-311G*`, `cc-pVDZ`, `cc-pVTZ` | alternative Pople / correlation-consistent bases |

### Common recipes

```bash
# Fast screen (smaller basis; PM7 optimization + both solvents still run)
molsolvkit five_drugs.csv ... --qm-basis def2-SVP --jobs 4 --qm-threads 1

# Production run, 4 molecules in parallel, serial ORCA (no MPI needed)
molsolvkit five_drugs.csv ... --jobs 4 --qm-threads 1 --multiwfn-threads 4

# Faster hybrid SCF at the same B3LYP/def2-TZVP level
molsolvkit five_drugs.csv ... --qm-basis "def2-TZVP RIJCOSX def2/J" --jobs 2 --qm-threads 8

# Dispersion-corrected functional / custom solvent pair
molsolvkit five_drugs.csv ... --qm-method b3lyp-d3bj
molsolvkit five_drugs.csv ... --polar water --nonpolar hexane

# 27 QM descriptors only (no Multiwfn) + RDKit 2D descriptors
molsolvkit five_drugs.csv ... --no-surface --rdkit-descriptors

# PM6 optimization with tighter convergence
molsolvkit five_drugs.csv ... --mopac-method PM6 --mopac-keywords "EF GNORM=0.01 PRECISE"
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

- Each stage caches its parsed result with a SHA-256 fingerprint: MOPAC (method, EPS, task, keywords, charge, multiplicity, geometry), ORCA (method, basis, SMD solvent, charge, multiplicity, exact geometry, extra keywords), Multiwfn (ORCA fingerprint + surface settings).
- Only `ok` stages are reused; failed stages are retried on the next run. Changing a flag/solvent/SMILES recomputes only affected stages.
- `--force` recomputes everything (use it after upgrading an engine at the same path).
- Engine jobs run inside their own folders with relative input names, so spaces in installation paths are fine.

## Notes and troubleshooting

- **ORCA logs**: ORCA writes to stdout/stderr; `molsolvkit` captures them as `orca/job.out` and `orca/job.err` — first place to check if an ORCA step fails. For parallel ORCA errors (e.g. `Tool-Parallel`/MPI), use `--qm-threads 1` or load the matching OpenMPI module.
- **ORCA basis/aux keywords**: quote strings containing spaces, e.g. `--qm-basis "def2-TZVP RIJCOSX def2/J"`.
- **CHELPG charges**: add `--qm-extra CHELPG` (not needed for the 55 descriptors; omitted by default).
- **MOPAC keywords**: default `EF GNORM=1.0` matches the reference workflow; use `--mopac-keywords "EF GNORM=0.01 PRECISE"` for tighter geometries; `--mopac-task sp` for a single point.
- **Multiwfn**: use a no-GUI build (`Multiwfn_noGUI`; `Multiwfn_noGUI.exe` on Windows). Temporary `.gbw`/Molden scratch is deleted after each analysis; `multiwfn.out` is kept. `--multiwfn-threads` controls OpenMP threads.
- **`orca_2mkl` not found**: pass `--orca-2mkl PATH`, or use `--no-surface`.
- **MOPAC element coverage**: unsupported elements make that solvent's MOPAC step fail and skip its downstream stages (or `--fallback-rdkit` runs ORCA on the RDKit geometry).
- **Open-shell systems**: MOPAC receives `MS=(mult−1)/2` and `UHF` when multiplicity > 1; ORCA uses alpha (`SPIN UP`) orbitals for HOMO/LUMO. Set `multiplicity` in the input for triplets/high-spin states (e.g. `[O][O]` is detected as triplet; `O=O` defaults to singlet).
- **Validation**: CI uses mocked engines; run a one-molecule smoke test (`--smiles CCO --no-surface`, then with surface) before a large batch with your installation.

## Development and tests

```bash
python -m unittest discover -s tests -v     # 85 tests
```

No external quantum-chemistry programs are needed for the test-suite: parser tests use realistic output snippets, and end-to-end tests use fake MOPAC / ORCA / `orca_2mkl` / Multiwfn wrappers.

## Citation

If you use `molsolvkit` in your research, please cite the software (see `CITATION.cff`) and the underlying methods/programs:

- A. V. Marenich, C. J. Cramer, D. G. Truhlar, *J. Phys. Chem. B* **2009**, 113, 6378–6396 (SMD solvation model).
- MOPAC (J. J. P. Stewart; MOPAC2016 / open-source MOPAC), ORCA (F. Neese et al.), Multiwfn (T. Lu, F. Chen, *J. Mol. Graph. Model.* **2012**, 38, 314–323 and related papers), RDKit.
