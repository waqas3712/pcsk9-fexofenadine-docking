#!/usr/bin/env python3
"""Configurable research workflow; original project data are never overwritten."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]


def positive(x):
    v = float(x)
    if not math.isfinite(v) or v <= 0:
        raise argparse.ArgumentTypeError("must be a finite positive number")
    return v


def positive_int(x):
    v = int(x)
    if v <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return v


def machine():
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    # Consider common Linux cgroup v2 CPU quota, including containers/VMs.
    try:
        quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
        if quota != "max":
            cpus = min(cpus, max(1, math.floor(int(quota) / int(period))))
    except (OSError, ValueError, AttributeError):
        pass
    memory_gib = None
    try:
        memory_gib = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / 2**30
        try:
            limit = Path("/sys/fs/cgroup/memory.max").read_text().strip()
            if limit != "max":
                memory_gib = min(memory_gib, int(limit) / 2**30)
        except (OSError, ValueError):
            pass
    except (ValueError, OSError, AttributeError):
        pass
    gpu = []
    if shutil.which("nvidia-smi"):
        try:
            p = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
                               capture_output=True, text=True, timeout=5)
            if p.returncode == 0:
                gpu = p.stdout.strip().splitlines()
        except (OSError, subprocess.TimeoutExpired):
            pass
    return {"available_logical_cpus": cpus, "suggested_vina_cpu": max(1, min(8, cpus - 1)),
            "memory_gib": None if memory_gib is None else round(memory_gib, 2),
            "free_disk_gib_here": round(shutil.disk_usage(Path.cwd()).free / 2**30, 2),
            "nvidia_devices_detected": gpu,
            "vina_on_path": bool(shutil.which("vina")), "gmx_on_path": bool(shutil.which("gmx")),
            "note": "Detected resources are a starting point; benchmark on the actual prepared system. GPU detection does not establish GROMACS GPU support."}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def json_save(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def xvg(path, columns):
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "@")):
            continue
        fields = line.split()
        if len(fields) != columns:
            raise ValueError(f"{path}: expected {columns} columns, got {len(fields)}")
        row = [float(t) for t in fields]
        if not all(math.isfinite(v) for v in row):
            raise ValueError(f"{path}: non-finite value")
        rows.append(row)
    if not rows:
        raise ValueError(f"{path}: no numeric data")
    return rows


def summarize(rows, units, label):
    vals = [r[1] for r in rows]
    return {"metric": label, "unit": units, "rows": len(rows),
            "x_start": rows[0][0], "x_end": rows[-1][0],
            "mean": statistics.mean(vals), "min": min(vals), "max": max(vals),
            "sample_sd": statistics.stdev(vals) if len(vals) > 1 else None}


def analyze(data_dir, out, plots=False):
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Refusing to overwrite nonempty output directory: {out}")
    files = [("rmsd.xvg", 2, "nm", "Backbone RMSD"), ("rmsf.xvg", 2, "nm", "Per-residue RMSF"),
             ("hbonds.xvg", 3, "count", "Reported H-bond count")]
    parsed = [(name, xvg(data_dir / name, cols), unit, title) for name, cols, unit, title in files]
    for name, rows, _, _ in parsed:
        if any(r[1] < 0 for r in rows):
            raise ValueError(f"{name}: negative values")
    for name, rows, _, _ in parsed:
        if name in ("rmsd.xvg", "hbonds.xvg") and any(b[0] <= a[0] for a,b in zip(rows,rows[1:])):
            raise ValueError(f"{name}: time does not increase strictly")
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    for name, rows, unit, title in parsed:
        summary.append(summarize(rows, unit, title))
        fields = ["time_ns","rmsd_nm"] if name == "rmsd.xvg" else (
                 ["residue_index","rmsf_nm"] if name == "rmsf.xvg" else
                 ["time_ps","reported_hbonds","reported_pairs_within_0_35_nm"])
        with (out / (Path(name).stem + ".csv")).open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(fields); w.writerows(rows)
    h = parsed[2][1]
    diagnostic = {"frames_where_hbonds_exceed_reported_pairs": sum(r[1] > r[2] for r in h),
                  "group_selection_known": False,
                  "caution": "The H-bond group selection and pair-count definitions are not independently recoverable from the supplied files. Interpret the first count series only as reported; do not infer specific residue contacts. The second series is retained verbatim, not treated as a validation control."}
    json_save(out / "summary.json", {"source_sha256": {n: sha256(data_dir/n) for n,_,_,_ in parsed},
              "metrics": summary, "hydrogen_bond_diagnostic": diagnostic,
              "scope": "Descriptive statistics of supplied exported columns; no rerun of trajectory analysis."})
    if plots:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        for name, rows, unit, title in parsed:
            xs = [r[0]/1000 if name == "hbonds.xvg" else r[0] for r in rows]
            ys = [r[1] for r in rows]
            fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)
            ax.plot(xs, ys, color="#176859", linewidth=1.1)
            ax.set(xlabel="Residue index" if name == "rmsf.xvg" else "Time (ns)",
                   ylabel=unit, title=title)
            ax.grid(alpha=.2)
            fig.savefig(out / (Path(name).stem + ".png"), dpi=180)
            plt.close(fig)
    print(json.dumps(summary, indent=2))


def docking_profiles(cpu, pilot_seconds=None, budget_hours=None):
    opts = [{"name": n, "exhaustiveness": e, "replicates": reps, "cpu":cpu}
            for n,e,reps in [("pilot", 8, 1), ("comparison", 32, 3), ("extended", 64, 5)]]
    if pilot_seconds is not None:
        for p in opts:
            p["rough_estimated_minutes"] = round(pilot_seconds * (p["exhaustiveness"]/8) * p["replicates"]/60, 1)
            if budget_hours:
                p["fits_budget_with_20pct_reserve"] = p["rough_estimated_minutes"] <= budget_hours * 60 * .8
    fitting = [p["name"] for p in opts if p.get("fits_budget_with_20pct_reserve")]
    recommended = (fitting[-1] if fitting else "none of the example profiles fit") if pilot_seconds is not None and budget_hours is not None else None
    return {"profiles": opts, "highest_effort_profile_estimated_to_fit": recommended, "pilot_assumption": "Timing for one run at exhaustiveness=8, with the same receptor, ligand, box, CPU settings and software. Estimates are approximate; no guarantee of convergence."}


def load_dock(path):
    cfg=json.loads(path.read_text(encoding="utf-8"))
    for key in ("center", "size"):
        v=cfg.get(key)
        if not isinstance(v,list) or len(v)!=3 or any(isinstance(u,bool) or not isinstance(u,(int,float)) or not math.isfinite(u) for u in v):
            raise ValueError(f"{key}: supply three finite numbers in Angstrom from a justified binding pocket; no defaults")
        if key=="size" and any(u<=0 for u in v):
            raise ValueError("size: each box dimension must be positive")
    for k in ("exhaustiveness","num_modes"):
        if not isinstance(cfg.get(k),int) or isinstance(cfg[k],bool) or cfg[k]<=0:
            raise ValueError(f"{k}: positive integer required")
    seeds=cfg.get("seeds")
    if not isinstance(seeds,list) or not seeds or any(not isinstance(s,int) or isinstance(s,bool) or not 0<s<2**31 for s in seeds) or len(set(seeds))!=len(seeds):
        raise ValueError("seeds: distinct positive integers below 2^31 required")
    er=cfg.get("energy_range")
    if not isinstance(er,(int,float)) or isinstance(er,bool) or not math.isfinite(er) or er<=0:
        raise ValueError("energy_range: finite positive number required")
    cpu=cfg.get("cpu")
    if cpu is None: cpu=machine()["suggested_vina_cpu"]
    if not isinstance(cpu,int) or isinstance(cpu,bool) or not 1<=cpu<=machine()["available_logical_cpus"]:
        raise ValueError("cpu: positive integer no greater than detected CPU allocation")
    # Relative input paths refer to the caller's current directory.
    for k in ("receptor","ligand"):
        if not isinstance(cfg.get(k),str):
            raise ValueError(f"{k}: prepared PDBQT path required")
        f=Path(cfg[k]).resolve()
        if not f.is_file() or f.suffix.lower()!=".pdbqt" or f.stat().st_size==0:
            raise ValueError(f"{k}: nonempty prepared PDBQT required: {f}")
        cfg[k]=str(f)
    cfg["cpu"]=cpu
    return cfg


def dock(config, out, execute, vina):
    cfg=load_dock(config)
    out=out.resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Refusing to overwrite nonempty output directory: {out}")
    commands=[]
    for seed in cfg["seeds"]:
        cmd=[vina,"--receptor",cfg["receptor"],"--ligand",cfg["ligand"],"--scoring","vina",
             "--exhaustiveness",str(cfg["exhaustiveness"]),"--num_modes",str(cfg["num_modes"]),
             "--energy_range",str(cfg["energy_range"]),"--cpu",str(cfg["cpu"]),"--seed",str(seed),
             "--out",str(out/f"seed_{seed}.pdbqt")]
        for axis,c,s in zip("xyz",cfg["center"],cfg["size"]):
            cmd.extend([f"--center_{axis}",str(c),f"--size_{axis}",str(s)])
        commands.append(cmd)
    print(json.dumps({"execute":execute,"commands":commands},indent=2))
    if not execute: return
    if not shutil.which(vina): raise ValueError("Vina executable not found")
    out.mkdir(parents=True,exist_ok=True)
    manifest={"config":cfg,"hardware":machine(),"commands":commands,"inputs_sha256":{k:sha256(Path(cfg[k])) for k in ["receptor","ligand"]},
              "vina_version":subprocess.check_output([vina,"--version"],text=True).strip(),"runs":[]}
    json_save(out/"manifest.json",manifest)
    for seed,cmd in zip(cfg["seeds"],commands):
        started=time.monotonic()
        with (out/f"seed_{seed}.log").open("w",encoding="utf-8") as log:
            p=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        posefile=out/f"seed_{seed}.pdbqt"
        valid=p.returncode==0 and posefile.is_file() and posefile.stat().st_size>0
        scores=[] if not valid else re.findall(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)",posefile.read_text(errors="replace"))
        manifest["runs"].append({"seed":seed,"elapsed_seconds":round(time.monotonic()-started,3),
             "returncode":p.returncode,"pose_file_present":bool(valid),"reported_pose_scores_kcal_mol":[float(s) for s in scores]})
        json_save(out/"manifest.json",manifest)
        if not valid or not scores: raise RuntimeError(f"Docking did not yield parseable poses for seed {seed}; inspect the log")


def performance_from_log(path):
    matches=re.findall(r"^\s*Performance:\s+([0-9]+(?:\.[0-9]+)?)\s+",path.read_text(errors="replace"),re.MULTILINE)
    if not matches: raise ValueError("No GROMACS Performance: ns/day value found; use a completed representative benchmark log")
    v=float(matches[-1])
    if not math.isfinite(v) or v<=0: raise ValueError("Benchmark rate must be positive")
    return v


def md_plan(rate, budget_hours, dt_ps, target_ns=None):
    ns=rate*budget_hours/24*.8
    steps=math.floor(ns*1000/dt_ps)
    return {"measured_ns_per_day":rate,"wall_budget_hours":budget_hours,"reserve_fraction":0.2,
            "timestep_ps":dt_ps,"estimated_feasible_ns":round(ns,4),"estimated_feasible_steps":steps,
            "target_ns":target_ns,"target_estimated_hours_excluding_reserve":None if target_ns is None else round(24*target_ns/rate,2),
            "note":"Capacity estimate only. Use a scientifically justified target, same system and run settings; independent replicas, checks and sampling are required. Do not change timestep/force field solely for speed."}


def md_run(tpr, out, max_hours, execute, resume, gmx, threads):
    tpr=tpr.resolve(); out=out.resolve()
    if not tpr.is_file() or tpr.suffix.lower()!=".tpr" or tpr.stat().st_size==0:
        raise ValueError("A nonempty validated production or benchmark .tpr is required")
    if threads is not None and threads>machine()["available_logical_cpus"]:
        raise ValueError("threads exceed detected logical CPU allocation")
    manifest_path=out/"run_manifest.json"
    if resume:
        if not (out/"run.cpt").is_file() or not manifest_path.is_file():
            raise ValueError("Resume requires run.cpt and run_manifest.json in original run directory")
        manifest=json.loads(manifest_path.read_text())
        if manifest["tpr_sha256"]!=sha256(tpr):
            raise ValueError("TPR changed; this wrapper only resumes the same TPR. Use a separately reviewed extension procedure.")
        if manifest["threads"]!=threads:
            raise ValueError("Use the same thread option when resuming")
    elif out.exists() and any(out.iterdir()):
        raise ValueError("Use a new empty output directory or --resume")
    cmd=[gmx,"mdrun","-s",str(tpr),"-deffnm","run","-maxh",str(max_hours),"-cpt","5"]
    if threads is not None: cmd.extend(["-nt",str(threads)])
    if resume: cmd.extend(["-cpi","run.cpt","-append"])
    print(json.dumps({"execute":execute,"directory":str(out),"command":cmd},indent=2))
    if not execute: return
    if not shutil.which(gmx): raise ValueError("GROMACS executable not found")
    gmx = str(Path(shutil.which(gmx)).resolve())
    cmd[0] = gmx
    out.mkdir(parents=True,exist_ok=True)
    if not resume:
        manifest={"tpr_sha256":sha256(tpr),"tpr_path":str(tpr),"hardware":machine(),"threads":threads,
                  "gromacs_version":subprocess.check_output([gmx,"--version"],text=True).strip(),"sessions":[]}
    manifest["sessions"].append({"command":cmd,"returncode":None})
    json_save(manifest_path,manifest)
    log=out/f'launcher_{len(manifest["sessions"])}.log'
    with log.open("w",encoding="utf-8") as f:
        result=subprocess.run(cmd,cwd=out,stdout=f,stderr=subprocess.STDOUT)
    manifest["sessions"][-1]["returncode"]=result.returncode
    json_save(manifest_path,manifest)
    if result.returncode: raise RuntimeError(f"mdrun failed; inspect {log}. Do not bypass warnings or missing topology atoms.")
    print("mdrun exited normally; inspect run.log, run.cpt and actual completed steps. A wall-time stop is not evidence of a finished target trajectory.")


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest="cmd",required=True)
    sub.add_parser("machine")
    a=sub.add_parser("analyze"); a.add_argument("--data",type=Path,default=ROOT/"data/original"); a.add_argument("--out",type=Path,required=True); a.add_argument("--plots",action="store_true")
    d=sub.add_parser("dock-plan"); d.add_argument("--pilot-seconds",type=positive); d.add_argument("--budget-hours",type=positive); d.add_argument("--cpu",type=positive_int)
    d=sub.add_parser("dock"); d.add_argument("--config",type=Path,required=True); d.add_argument("--out",type=Path,required=True); d.add_argument("--vina",default="vina"); d.add_argument("--execute",action="store_true")
    m=sub.add_parser("md-plan"); g=m.add_mutually_exclusive_group(required=True); g.add_argument("--ns-per-day",type=positive); g.add_argument("--benchmark-log",type=Path); m.add_argument("--budget-hours",type=positive,required=True); m.add_argument("--dt-ps",type=positive,required=True); m.add_argument("--target-ns",type=positive)
    m=sub.add_parser("md-run"); m.add_argument("--tpr",type=Path,required=True); m.add_argument("--out",type=Path,required=True); m.add_argument("--max-hours",type=positive,required=True); m.add_argument("--threads",type=positive_int,help="Optional -nt total threads; thread-MPI builds only. Omit for automatic tuning."); m.add_argument("--gmx",default="gmx"); m.add_argument("--resume",action="store_true"); m.add_argument("--execute",action="store_true")
    args=p.parse_args()
    try:
        if args.cmd=="machine": print(json.dumps(machine(),indent=2))
        elif args.cmd=="analyze": analyze(args.data,args.out,args.plots)
        elif args.cmd=="dock-plan":
            if args.budget_hours is not None and args.pilot_seconds is None:
                raise ValueError("A representative pilot timing is required for budget estimates")
            cpu=args.cpu or machine()["suggested_vina_cpu"]
            if cpu>machine()["available_logical_cpus"]: raise ValueError("cpu exceeds detected allocation")
            print(json.dumps(docking_profiles(cpu,args.pilot_seconds,args.budget_hours),indent=2))
        elif args.cmd=="dock": dock(args.config,args.out,args.execute,args.vina)
        elif args.cmd=="md-plan":
            rate=args.ns_per_day if args.ns_per_day else performance_from_log(args.benchmark_log)
            print(json.dumps(md_plan(rate,args.budget_hours,args.dt_ps,args.target_ns),indent=2))
        elif args.cmd=="md-run": md_run(args.tpr,args.out,args.max_hours,args.execute,args.resume,args.gmx,args.threads)
    except (ValueError,OSError,KeyError,RuntimeError,subprocess.SubprocessError) as e:
        p.exit(2,f"Error: {e}\n")
if __name__=="__main__":
    main()
