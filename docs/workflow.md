# User-adjustable docking and molecular dynamics workflow

## 1. Setup and hardware

Use Python 3.9+ and install AutoDock Vina and GROMACS separately using their official instructions. Install matplotlib only for plots. On Windows, use a validated native build or Ubuntu/WSL2; on HPC, follow the scheduler allocation and MPI instructions. The Python CLI accepts executable names/paths. It has been tested for parsing, arithmetic and command construction but not live Vina/GROMACS execution in the packaging environment.

```bash
python3 scripts/workflow.py machine
```

CPU count is the visible/allocated logical CPUs where detectable; the suggested Vina count reserves a CPU when possible and caps the initial recommendation at 8. Override if benchmarking shows benefit. RAM and storage are approximate. A detected NVIDIA device does not mean GROMACS was compiled with GPU acceleration or that the simulation fits GPU memory. Check `gmx --version`, active device and reported performance in the log. Avoid using all allocated resources for concurrent runs; keep essential system and scratch capacity available.

## 2. Input preparation (scientific gate)

Obtain the target crystal structure from the RCSB entry and ligands from their authoritative records. Record downloaded files, identity/version, chain selection or biological assembly, mutations, missing residues/atoms, co-crystallized ligands, waters, protonation, tautomer/stereochemistry choices and chemical charges. Inspect the native ligand and structural context. For docking, create validated receptor and ligand PDBQT files using a suitable documented preparation tool (e.g. Meeko for compatible inputs). Choose a binding site and box from structural evidence such as the reference ligand: document the center and dimensions, in Å, in the editable config. Do not use invented or universal box coordinates.

Keep prepared inputs in a local `inputs/` directory. The example config intentionally cannot run until the box has been filled and the prepared structures exist.

```bash
mkdir -p inputs
cp config/docking.example.json config/docking.local.json
# Edit config/docking.local.json: paths, six box coordinates, settings, and seeds.
python3 scripts/workflow.py dock --config config/docking.local.json --out runs/new_dock
# Review the dry-run. Add --execute only after checking the inputs.
python3 scripts/workflow.py dock --config config/docking.local.json --out runs/new_dock --execute
```

Input paths are relative to the current working directory, not the config directory. Future outputs go into a new directory, never the historic data. Each run records versions, SHA-256 of input files, parameters, random seed, elapsed time, raw log and output poses. Validate the poses visually and scientifically; compare across seeds and use consistent parameter settings for cross-ligand comparisons.

## 3. Docking effort

| Example profile | Exhaustiveness | Seeds | Intended use |
|---|---:|---:|---|
| Pilot | 8 | 1 | Check input/box and measure runtime |
| Comparison | 32 | 3 | Repeated docking, compare ranking and pose consistency |
| Extended | 64 | 5 | Further search, evaluate consistency if justified |

These are configurable examples, not universal optimal values. Number of modes is the number of requested output poses (default example 9), not number of independent runs. Increase search effort only with evidence of improved repeatability. Run a known native ligand/control redocking where feasible, compare symmetry-aware pose RMSD to the experimental pose, and document the selection criterion. A low docking score can be a false positive.

To estimate effort, create a pilot config with exhaustiveness 8 and one seed, run it, and use `elapsed_seconds` from its manifest. Estimate only on the same ligand/box/software/CPU allocation:

```bash
python3 scripts/workflow.py dock-plan --pilot-seconds 120 --budget-hours 2
```

Replace 120 seconds and two hours with actual timing and budget. Approximate scaling includes a 20% time reserve; actual runtime can differ substantially. Choose a scientifically appropriate profile and edit the JSON; no automatic downgrade of chemistry or scientific validation.

## 4. Molecular dynamics prerequisites

MD requires a chemically valid, equilibrated model; a docking PDBQT is not an MD topology. Use a compatible ligand force field and validated ligand charges/parameters, explicitly documented protein force field and water model, missing-atom repair, system composition, box, ions, minimization and equilibration. Record all MDPs, topology and includes, coordinates and checkpoints. If `grompp` reports missing atoms or topology/coordinate mismatches, fix the model and repeat the relevant preparation step. Do not bypass warnings with `-maxwarn` or omit missing atoms simply to achieve a run.

The new runner accepts a prepared, inspected .tpr only. Before using it, check the TPR settings, ensure equilibration was acceptable and confirm that the trajectory output cadence is useful. Do not assume the reported original timestep remains appropriate. The script does not reconstruct the original model or supply a universal MDP.

## 5. Benchmark and choose a realistic target

Prepare a short benchmark from a validated equilibrated configuration using the same system, output cadence and runtime settings intended for production. For example, when using a fresh production TPR, a separately prepared limited-step benchmark TPR can be made with the same MDP and adjusted nsteps during preprocessing. Do not reuse benchmark dynamics as an independent production replica. Run long enough to get representative timings; record the GROMACS log's measured ns/day. Test alternative thread/GPU settings if appropriate, without changing physical model parameters.

```bash
python3 scripts/workflow.py md-run --tpr inputs/benchmark.tpr --out runs/benchmark --max-hours 1
# After inspecting the dry-run:
python3 scripts/workflow.py md-run --tpr inputs/benchmark.tpr --out runs/benchmark --max-hours 1 --execute
python3 scripts/workflow.py md-plan --benchmark-log runs/benchmark/run.log --budget-hours 12 --dt-ps 0.002 --target-ns 50
```

The values 1 h, 12 h, 0.002 ps and 50 ns are example settings, not original run specifications or universal scientific choices. The dt must match the actual validated settings. If your measured speed is 8 ns/day and you have 12 hours, the planner estimates ~3.2 ns with 20% reserve (~1.6 million steps at an explicitly chosen 0.002 ps). A target of 50 ns would take about 150 hours before reserve. This illustrates why compute constraints and scientific goals must be considered separately. Replicas multiply total cost; convergence is not dictated by a fixed trajectory length.

Choose production duration by research question and diagnostic checks; create the production TPR with appropriate `nsteps` in the MDP (steps = duration_ns × 1000 / dt_ps, if starting at step zero). For a continuation or extension, consult the GROMACS version-specific checkpoint/TPR continuation procedure, rather than altering the timestep or blindly changing total steps.

## 6. Production run and continuation

```bash
python3 scripts/workflow.py md-run --tpr inputs/production.tpr --out runs/production --max-hours 8
python3 scripts/workflow.py md-run --tpr inputs/production.tpr --out runs/production --max-hours 8 --execute
# If paused with a compatible checkpoint, continue without changing TPR:
python3 scripts/workflow.py md-run --tpr inputs/production.tpr --out runs/production --max-hours 8 --resume --execute
```

The wrapper uses `mdrun -maxh` and checkpoints every five minutes. It leaves resource tuning automatic unless the user explicitly supplies `--threads` (thread-MPI GROMACS builds supporting `-nt`; omit for external-MPI builds and use the cluster's scheduler). Runs are written to separate folders; resuming is restricted to the same TPR hash and thread option. Preserve all checkpoint-associated output files. Do not run two instances into the same directory. A normal exit can reflect a wall-time pause, not completion. Examine actual final step, log, energies, trajectory and errors.

## 7. Analysis and scientific checks

For fresh trajectories, define and record index groups, fit selections, periodic-boundary handling, and reference structure. Version-specific GROMACS analysis commands differ; consult help before choosing options. Examples used for the historical exports are recorded in their headers (`gmx rms`, `gmx rmsf`, `gmx hbond` for 2023.3). For new data, verify the export units and group definitions before using the analysis script; it expects RMSD time in ns, RMSF residue index and H-bonds time in ps with two count columns.

Inspect minimization and equilibration, temperature/pressure/energy behavior, protein and aligned ligand RMSD, ligand contact occupancy, binding-site mapping and independent replicate trajectories. A protein backbone RMSD alone cannot establish ligand binding stability. Report uncertainty and test appropriate reference/control conditions. Additional sampling, not a single threshold or docking score, is needed to support stronger claims.
