# PCSK9–Fexofenadine: molecular docking and short molecular dynamics study

**Muhammad Waqas** · BSc (Hons) Agriculture, Plant Breeding & Genetics, University of Agriculture Faisalabad, Pakistan

Computational Drug Discovery Summer School project (September 2026). This repository is an evidence-preserving research portfolio and a configurable learning workflow for rerunning docking or MD with independently prepared, validated inputs.

## Research question

Can fexofenadine adopt a plausible binding pose at human PCSK9, and what do the available short-timescale molecular dynamics (MD) outputs indicate?

The reported target was [PDB 6U2P](https://www.rcsb.org/structure/6U2P), a 2.04 Å X-ray structure of PCSK9 in complex with compound 5. Fexofenadine is [PubChem CID 3348](https://pubchem.ncbi.nlm.nih.gov/compound/3348). The deposited structure contains mutations; inspect the structural context and biological assembly rather than assuming every chain or residue is suitable.

## Original project: evidence and results

| Candidate | Reported docking score (kcal/mol) |
|---|---:|
| Fexofenadine | −10.36 |
| Glipizide | −9.847 |
| Glyburide | −9.754 |

Scores were transcribed from the submitted report. Raw Vina outputs, receptor and ligand PDBQT files, search box, seeds and full parameters are absent; the scoring numbers and ranking cannot be independently reproduced. They are not measured binding affinities.

The original report describes a 2 ns GROMACS simulation using AMBER99SB-ILDN protein force field and SPC/E water; the three supplied XVG exports identify GROMACS 2023.3. Descriptive statistics recalculated directly from those files:

| Export | Number of rows | Mean | Min–max |
|---|---:|---:|---:|
| Backbone RMSD (0–2 ns) | 201 | 0.1555 nm | ~0–0.1935 nm |
| Per-residue RMSF | 573 | 0.0703 nm | 0.0376–0.2152 nm |
| Reported H-bond count (0–2,000 ps) | 201 | 3.587 | 2–5 |

![Backbone RMSD from supplied XVG](results/rmsd.png)

![Per-residue RMSF from supplied XVG](results/rmsf.png)

![Reported H-bond count from supplied XVG](results/hbonds.png)

The backbone RMSD export indicates short-timescale structural behavior only. It does not establish equilibration, ligand stability or inhibition. The H-bond group selection is unavailable; the report describes protein–ligand H-bonds, but that assignment cannot be independently audited. No clinical or therapeutic claims are made.

See [evidence audit](docs/evidence.md) for provenance, discrepancies and missing inputs, and [results/summary.json](results/summary.json) for exact statistics and hashes.

## Reproduce the available analysis

From the repository directory, with Python 3.9+:

```bash
python3 scripts/workflow.py analyze --out runs/reanalysis
```

Optional plots:

```bash
python3 -m pip install -r requirements.txt
python3 scripts/workflow.py analyze --out runs/reanalysis-plots --plots
```

The original XVG files are retained unchanged. The analysis computes the arithmetic mean, min, max, sample standard deviation and source hashes, and exports CSV tables. The supplied trajectory itself is not present: this reproduces analysis of exported series, not simulation or trajectory reconstruction.

## Run on your own computer

The script is designed for a single computer (Linux/Ubuntu recommended; CPU-based Vina; GROMACS may use supported GPU acceleration automatically). It reports the available CPU allocation, memory where detectable, disk space, GPU detection and tool availability. It provides resource-aware estimates after a representative benchmark. No setting guarantees an optimal result.

```bash
python3 scripts/workflow.py machine
python3 scripts/workflow.py dock-plan
python3 scripts/workflow.py dock-plan --pilot-seconds 120 --budget-hours 2
python3 scripts/workflow.py md-plan --ns-per-day 8 --budget-hours 12 --dt-ps 0.002 --target-ns 50
```

**The timing/rate inputs in these examples are hypothetical, not measurements from the original project.** The MD example estimates capacity rather than scientific sufficiency.

- [Workflow and input preparation](docs/workflow.md): validation checklist, hardware tuning, docking configuration, benchmark, MD duration and safe restarts.
- [Example editable Vina configuration](config/docking.example.json): deliberately blank box values; fill from scientific evidence.
- A docking config uses explicit CPU, exhaustiveness, candidate poses, energy range and distinct seeds. The runner defaults to dry-run and logs parameters and results when executed.
- The MD runner requires an already validated GROMACS `.tpr`, runs within a wall-time budget with checkpoints, and only resumes the same input; it does not create a molecular topology or claim MD success from a process exit code.

## Repository contents

- `data/original/`: three original GROMACS XVG exports, retained byte-for-byte.
- `data/reported_docking.csv`: scores and interaction descriptions transcribed from report (not raw output).
- `results/`: reproducibly generated CSVs, plots and data summary.
- `scripts/workflow.py`: Python CLI for analysis, hardware detection, planning and future runs.
- `config/`: editable docking settings.
- `docs/`: source audit, preparation/validation guidance, and references.
- `tests/`: unit tests; run `python3 -m unittest discover -s tests -v`.

## Scientific scope

This is an undergraduate computational training project, not a peer-reviewed publication. New scripts and plots were prepared after the original submission for reproducibility and teaching. Original reported methods are distinguished from newly proposed workflows. Independent redocking, replicate simulations, proper chemical parameterization, residue/contact analyses and experimental testing remain future work.

## References

See [references](docs/references.md) and [evidence audit](docs/evidence.md).
