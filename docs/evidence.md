# Evidence audit and provenance

## Submission inventory

The September 2026 summer-school submission archive contains:
- Final report and revised final report (DOCX)
- Final presentation (PPTX)
- Comparative top-three hits table (DOCX; its filename says PCSK6, while the document itself says PCSK9)
- RMSD, RMSF and hydrogen-bond exports (XVG) and three original PNG plots
- A backup protein position-restraint include, not a complete force-field topology

The three XVG files in this repository are original supplied bytes. Their headers record GROMACS 2023.3 and analysis commands referencing a trajectory named `md_0_1.trr` and input `md_0_1.tpr`. Those files are not provided. The repository's plots and CSV/JSON outputs are newly generated from the exports. The reported docking CSV transcribes the revised report; it is not a reconstructed Vina log. The original submission is retained separately by the author; it is not repackaged as experimental input.

## What was verified

- PDB 6U2P is a human PCSK9 crystal structure in complex with compound 5, at 2.04 Å resolution (RCSB record). The structure includes mutations.
- PubChem CID 3348 is fexofenadine.
- RMSD header identifies backbone fit; 201 time points from 0 to 2 ns.
- RMSF contains 573 rows, with residue index labels 61–682 (not a continuous sequence).
- H-bond export contains 201 time points from 0 to 2000 ps and two count series.
- The revised report's rounded means and maxima agree with direct descriptive statistics from the XVG first data series.
- The H-bond count exceeds the second column labelled “Pairs within 0.35 nm” in 60 frames. The group selections and analysis details are missing; this is a reason to recover and inspect the original trajectory and selection settings, not automatically proof that the first count is invalid. Both columns are preserved.

## What is reported, not independently demonstrated

- Vina 1.2.5, candidate scores, static interaction residues and ADMET/toxicity predictions are from the reports, not independently verified tool outputs. The unusual reported score precision is preserved as submitted.
- AMBER99SB-ILDN, SPC/E, system solvation/neutralization, minimization, NVT, NPT, and production MD are reported methods; actual MDP, topology, equilibration logs and parameters were not supplied.
- The report says fexofenadine has zero Lipinski violations, but PubChem lists molecular weight 501.7 g/mol. The prediction and rule implementation require checking against the original tool output. ADMET is not used as independent evidence here.
- The RMSF residue labels cannot be mapped reliably to chains and binding-site contacts without the original topology and selection information.

## Missing for a full rerun

Prepared receptor and ligand PDBQT, exact chain/protonation/charge decisions, box center/size, seeds and Vina logs/poses; native ligand redocking and reference/control results; ligand parameterization with provenance, full topology/includes, equilibrated coordinates, MDP files, NDX selection groups, TPR, checkpoint, trajectory and energy/log files.

No partial position-restraint backup is used as a standalone topology, and no missing atoms, coordinates or parameters are invented. The future workflow is separate from the historic results. The 2 ns output does not prove PCSK9 inhibition, long-run convergence, ligand retention or binding affinity. Recover original files if possible; otherwise a rerun is a new investigation with new settings and provenance.
