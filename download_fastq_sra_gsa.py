#!/usr/bin/env python3
"""
Download NCBI/ENA (SRA) or CNCB (GSA) sequencing data.

Supported sources:
  1. NCBI/ENA: BioProject (PRJNA/PRJEB) or Run accessions (SRR/ERR/DRR)
  2. CNCB (GSA): project accession (CRAxxxxxx)

Requirements (external commands in PATH):
  - Common: gzip
  - For NCBI/ENA (SRA mode): prefetch, fasterq-dump (SRA Toolkit)
  - For NCBI/ENA (Aspera mode): ascp
  - For CNCB GSA: ascp (Aspera)

Output layout:
  - {outdir}/{ProjectID}/fastq

Author: Runze Yang
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import urllib.request
from pathlib import Path
from typing import Optional

try:
    # Optional: overall progress bar
    from tqdm import tqdm
except ImportError:  # pragma: no cover
    tqdm = None


# CNCB GSA Aspera settings
GSA_ASPERA_HOST = "download.cncb.ac.cn"
# Defaults (can be overridden via CLI flags)
DEFAULT_GSA_USER = "aspera01"
DEFAULT_GSA_SRC_PREFIX = "gsa"


def find_ena_aspera_key(user_key: Optional[str]) -> str:
    """Return a usable ENA Aspera key path (may be empty to omit -i)."""
    if user_key:
        return user_key

    candidates = [
        Path("asperaweb_id_dsa.openssh"),
        Path.home() / ".aspera" / "connect" / "etc" / "asperaweb_id_dsa.openssh",
    ]
    for p in candidates:
        if p.exists():
            return str(p)
    return ""


def find_gsa_aspera_key(user_key: Optional[str]) -> Optional[Path]:
    """Return a usable GSA Aspera key path, or None if not found."""
    candidates: list[Path] = []
    if user_key:
        candidates.append(Path(user_key))
    candidates.append(Path("aspera_gsa.openssh"))

    for p in candidates:
        if p.exists():
            return p
    return None


def run_cmd(cmd: list[str], check: bool = True, capture_output: bool = False, text: bool = True) -> subprocess.CompletedProcess:
    """Run a command and handle basic errors."""
    try:
        result = subprocess.run(
            cmd,
            check=check,
            capture_output=capture_output,
            text=text,
        )
        return result
    except subprocess.CalledProcessError as e:
        sys.stderr.write(f"Command failed: {' '.join(cmd)}\n")
        if e.stderr:
            sys.stderr.write(f"stderr: {e.stderr}\n")
        if check:
            sys.exit(e.returncode)
        return e


def check_command(name: str) -> None:
    """Ensure an external command exists in PATH."""
    from shutil import which

    if which(name) is None:
        sys.stderr.write(f"ERROR: Required command not found in PATH: {name}\n")
        sys.exit(1)


def verify_file_integrity(path: Path, verify_gzip: bool) -> bool:
    """Check existence/non-empty; optionally run `gzip -t` for *.gz files."""
    if not path.exists() or path.stat().st_size <= 0:
        return False
    if verify_gzip and path.suffix == ".gz":
        result = run_cmd(["gzip", "-t", str(path)], check=False)
        return result.returncode == 0
    return True


def safe_unlink(path: Path) -> None:
    try:
        path.unlink()
    except FileNotFoundError:
        pass


def verify_gz_in_dir(target_dir: Path, delete_bad: bool) -> int:
    """Recursively verify all *.gz under a directory; return number of bad files."""
    if not target_dir.exists():
        sys.stderr.write(f"ERROR: Directory not found: {target_dir}\n")
        sys.exit(1)

    check_command("gzip")

    gz_files = sorted([p for p in target_dir.rglob("*.gz") if p.is_file()])
    if not gz_files:
        print(f"[INFO] No .gz files found in: {target_dir}")
        return 0

    bad = 0
    iterable = tqdm(gz_files, desc="gzip -t verification", unit="file") if tqdm else gz_files
    for p in iterable:
        ok = verify_file_integrity(p, verify_gzip=True)
        if not ok:
            bad += 1
            msg = f"[BAD] {p}"
            if tqdm:
                tqdm.write(msg)
            else:
                print(msg)
            if delete_bad:
                safe_unlink(p)
                if tqdm:
                    tqdm.write(f"[DEL] Deleted: {p}")
                else:
                    print(f"[DEL] Deleted: {p}")

    print(f"[INFO] Verification finished: total={len(gz_files)}, bad={bad}")
    return bad


# =============================================================================
# ENA / NCBI helpers
# =============================================================================

def get_runs_from_bioproject(project: str) -> list[str]:
    """Fetch all run accessions under a BioProject from the ENA API."""
    print(f"[INFO] Fetching runs for BioProject {project} (ENA)...")
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={project}&result=read_run&fields=run_accession"
    )
    try:
        with urllib.request.urlopen(url) as resp:
            content = resp.read().decode("utf-8")
    except Exception as e:
        sys.stderr.write(f"ERROR: Failed to fetch run list from ENA for {project}: {e}\n")
        sys.exit(1)

    lines = [ln for ln in content.strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        sys.stderr.write(f"ERROR: ENA response for {project} contains no runs.\n")
        sys.exit(1)

    runs: list[str] = []
    reader = csv.DictReader(lines, delimiter="\t")
    for row in reader:
        acc = row.get("run_accession")
        if acc and acc.startswith(("SRR", "ERR", "DRR")):
            runs.append(acc)

    if not runs:
        sys.stderr.write(f"ERROR: No runs found under BioProject {project}.\n")
        sys.exit(1)

    print(f"[INFO] Found {len(runs)} run(s).")
    return runs


def infer_bioproject_from_run(run_id: str) -> str:
    """Infer BioProject/Study accession from a single run accession (ENA)."""
    print(f"[INFO] Inferring BioProject/Study for run {run_id} (ENA)...")
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={run_id}&result=read_run&fields=run_accession,study_accession"
    )
    try:
        with urllib.request.urlopen(url) as resp:
            content = resp.read().decode("utf-8")
    except Exception as e:
        sys.stderr.write(
            f"[WARN] Failed to fetch project info from ENA for {run_id}: {e}\n"
            f"[WARN] Using {run_id} as the project directory name.\n"
        )
        return run_id

    lines = [ln for ln in content.strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        return run_id

    reader = csv.DictReader(lines, delimiter="\t")
    for row in reader:
        proj = row.get("study_accession")
        if proj:
            print(f"[INFO] Inferred project accession: {proj}")
            return proj

    return run_id


def get_ena_fastq_urls(run_id: str) -> list[str]:
    """Fetch FASTQ URLs for a run accession from the ENA API."""
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={run_id}&result=read_run&fields=run_accession,fastq_ftp"
    )
    try:
        with urllib.request.urlopen(url) as resp:
            content = resp.read().decode("utf-8")
    except Exception as e:
        sys.stderr.write(f"ERROR: Network request failed for {run_id}: {e}\n")
        sys.exit(1)

    lines = [ln for ln in content.strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        sys.stderr.write(f"ERROR: ENA returned no data for {run_id}.\n")
        sys.exit(1)

    header = lines[0].split("\t")
    data = lines[1].split("\t")
    try:
        ftp_idx = header.index("fastq_ftp")
    except ValueError:
        sys.stderr.write("ERROR: ENA response is missing the fastq_ftp field.\n")
        sys.exit(1)

    ftp_field = data[ftp_idx].strip()
    if not ftp_field:
        sys.stderr.write(f"ERROR: No FASTQ records for {run_id}.\n")
        sys.exit(1)

    urls = [u for u in ftp_field.split(";") if u]
    return urls


def prefetch_run(run_id: str, sra_dir: Path, max_size: str) -> None:
    """Download *.sra using prefetch (SRA Toolkit)."""
    sra_file = sra_dir / f"{run_id}.sra"
    if sra_file.exists():
        print(f"[SKIP] Already exists: {sra_file}")
        return
    print(f"[DOWNLOAD] prefetch {run_id} ...")
    cmd = [
        "prefetch",
        "-p",
        "--max-size", max_size,
        "--output-directory", str(sra_dir),
        run_id,
    ]
    run_cmd(cmd)


def convert_sra_to_fastq(run_id: str, sra_dir: Path, fastq_dir: Path, threads: int, verify_gzip: bool) -> None:
    """Convert *.sra to fastq.gz via fasterq-dump; optionally verify with `gzip -t`."""
    fq1_gz = fastq_dir / f"{run_id}_1.fastq.gz"
    fq2_gz = fastq_dir / f"{run_id}_2.fastq.gz"

    # Skip if existing files are present and pass verification
    existing = [f for f in [fq1_gz, fq2_gz] if f.exists()]
    if existing and all(verify_file_integrity(f, verify_gzip) for f in existing):
        print(f"[SKIP] Existing fastq.gz for {run_id} passed verification; skipping conversion.")
        return
    else:
        for f in existing:
            print(f"[WARN] Incomplete file detected; deleting and retrying: {f}")
            safe_unlink(f)

    sra_file = sra_dir / f"{run_id}.sra"
    if not sra_file.exists():
        # prefetch may create a subdirectory
        sra_subdir_file = sra_dir / run_id / f"{run_id}.sra"
        if sra_subdir_file.exists():
            sra_file = sra_subdir_file
        else:
            sys.stderr.write(f"ERROR: {run_id}.sra not found; please run prefetch first.\n")
            sys.exit(1)

    # Retry conversion+gzip up to 3 times
    for attempt in range(1, 4):
        print(f"[CONVERT] fasterq-dump {run_id} (attempt {attempt}/3) ...")
        cmd = [
            "fasterq-dump",
            "--split-files",
            "--threads", str(threads),
            "--outdir", str(fastq_dir),
            str(sra_file),
        ]
        run_cmd(cmd)

        print(f"[GZIP] Compressing FASTQ files for {run_id} ...")
        for fq in fastq_dir.glob(f"{run_id}*.fastq"):
            if not fq.name.endswith(".gz"):
                run_cmd(["gzip", "-1", str(fq)])

        gz_files = list(fastq_dir.glob(f"{run_id}*.fastq.gz"))
        if gz_files and all(verify_file_integrity(f, verify_gzip) for f in gz_files):
            if verify_gzip:
                print(f"[OK] {run_id} fastq.gz verification passed.")
            return

        # Cleanup and retry
        if verify_gzip:
            print(f"[WARN] {run_id} fastq.gz verification failed; deleting and retrying.")
        for f in gz_files:
            safe_unlink(f)

    sys.stderr.write(f"ERROR: {run_id} conversion/compression failed repeatedly; check data or disk.\n")
    sys.exit(1)


def download_ena_aspera(run_id: str, fastq_dir: Path, aspera_key: str, bandwidth: str, verify_gzip: bool) -> None:
    """Download FASTQ from ENA via Aspera; optionally verify with `gzip -t`."""
    urls = get_ena_fastq_urls(run_id)
    print(f"[INFO] {run_id} has {len(urls)} file(s).")

    for url in urls:
        filename = url.split("/")[-1]
        dest_file = fastq_dir / filename

        # If the file exists and passes verification, skip; otherwise delete and retry.
        if dest_file.exists():
            if verify_file_integrity(dest_file, verify_gzip):
                print(f"[SKIP] Already exists and looks complete: {filename}")
                continue
            else:
                print(f"[WARN] Incomplete file detected; deleting and re-downloading: {filename}")
                safe_unlink(dest_file)

        if "ftp.sra.ebi.ac.uk" in url:
            path_part = url.split("ftp.sra.ebi.ac.uk")[-1]
        else:
            parts = url.split("/", 3)
            path_part = "/" + parts[-1] if len(parts) > 3 else url

        ascp_source = f"era-fasp@fasp.sra.ebi.ac.uk:{path_part}"
        
        max_try = 3
        for attempt in range(1, max_try + 1):
            print(f"[ASCP] Downloading {filename} (attempt {attempt}/{max_try}) ...")
            cmd = [
                "ascp", "-QT", "-l", bandwidth, "-P", "33001",
                "-k", "1",
                "-i", aspera_key,
                ascp_source, str(fastq_dir)
            ]
            if not aspera_key:
                cmd = [c for c in cmd if c != "-i" and c != aspera_key]

            result = run_cmd(cmd, check=False)
            if result.returncode != 0:
                print(f"[WARN] ascp exited with {result.returncode}; retrying.")
            else:
                if verify_file_integrity(dest_file, verify_gzip):
                    break
                else:
                    print(f"[WARN] Verification failed; deleting and re-downloading: {filename}")
                    safe_unlink(dest_file)

            if attempt == max_try:
                sys.stderr.write(f"ERROR: {filename} download/verification failed repeatedly.\n")
                sys.exit(1)


# =============================================================================
# GSA / CNCB helpers
# =============================================================================

def download_gsa_recursive(cra_id: str, fastq_dir: Path, key_file: str, 
                         bandwidth: str, gsa_user: str, gsa_src_prefix: str) -> bool:
    """
    Recursively download a full GSA project directory via Aspera.
    Returns True on success, False on failure.
    """
    
    # Remote source path
    ascp_source = f"{gsa_user}@{GSA_ASPERA_HOST}:{gsa_src_prefix}/{cra_id}/"
    
    print(f"[ASCP-GSA] Trying source: {ascp_source}")
    
    # Check key file
    k_path = Path(key_file)
    if not k_path.exists():
        sys.stderr.write(f"ERROR: GSA Aspera key file not found: {key_file}\n")
        sys.exit(1)

    # Ensure destination exists
    fastq_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "ascp",
        "-QT",              # encrypted transfer (T) + quiet (Q)
        "-l", bandwidth,    # bandwidth limit
        "-P", "33001",      # port
        "-k", "1",          # resume
        "-d",               # create target directory structure
        "-i", str(k_path),  # key
        ascp_source,        # source
        str(fastq_dir)      # destination
    ]
    
    # Run without raising to handle return codes ourselves.
    result = run_cmd(cmd, check=False) 
    
    if result.returncode != 0:
        print(f"[WARN] Failed for partition {gsa_src_prefix} (return code: {result.returncode}).")
        return False
    else:
        print(f"[SUCCESS] Download finished for {cra_id}.")
        return True


# =============================================================================
# Main
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download sequencing data from NCBI/ENA (SRA) or CNCB (GSA).",
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    # Input group
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("-p", "--project", help="BioProject (PRJNA/PRJEB) or GSA project (CRAxxxxxx)")
    group.add_argument("-r", "--run-list", help="Text file containing run accessions (SRA/ENA only)")
    group.add_argument("--verify-dir", help="Only run gzip -t verification on all *.gz under this directory")

    # Common options
    parser.add_argument("-o", "--outdir", default=".", help="Output base directory (default: current directory)")
    parser.add_argument("--delete-bad", action="store_true", help="With --verify-dir: delete bad .gz files")
    parser.add_argument("--verify-gzip", action="store_true", help="After download/convert, run gzip -t (slow)")
    
    # SRA Toolkit options
    parser.add_argument("-t", "--threads", type=int, default=8, help="Threads for fasterq-dump (default: 8)")
    parser.add_argument("--max-size", default="500G", help="Maximum size for prefetch (default: 500G)")
    
    # Download method (NCBI/ENA only; GSA always uses Aspera)
    parser.add_argument("--method", choices=["sra", "aspera"], default="sra", 
                        help="NCBI/ENA download method (GSA always uses ascp)")
    
    # Aspera options
    parser.add_argument(
        "--aspera-key",
        help="ENA Aspera key file (asperaweb_id_dsa.openssh). If omitted, the script tries to auto-detect.",
    )
    parser.add_argument(
        "--gsa-key",
        help="GSA Aspera key file. If omitted, the script tries ./aspera_gsa.openssh.",
    )
    parser.add_argument("--bandwidth", default="300m", help="Aspera bandwidth limit (default: 300m)")
    
    # GSA-specific options
    parser.add_argument("--gsa-user", default=DEFAULT_GSA_USER, 
                        help=f"GSA Aspera username (default: {DEFAULT_GSA_USER})")
    parser.add_argument("--gsa-src", default=DEFAULT_GSA_SRC_PREFIX, 
                        help=f"GSA remote prefix (default: {DEFAULT_GSA_SRC_PREFIX}; if default, auto-try gsa/gsa2/gsa3)")

    args = parser.parse_args()

    if args.verify_dir:
        verify_gz_in_dir(Path(args.verify_dir), delete_bad=args.delete_bad)
        return

    # ---------------------------------------------------------
    # 1) Identify task type
    # ---------------------------------------------------------
    is_gsa = False
    project_id = None
    runs = []

    if args.project:
        project_id = args.project
        if project_id.upper().startswith("CRA"):
            is_gsa = True
            print(f"[MODE] Detected GSA project: {project_id}")
    elif args.run_list:
        pass

    # ---------------------------------------------------------
    # 2) Check dependencies
    # ---------------------------------------------------------
    if is_gsa:
        check_command("ascp")
    else:
        if args.method == "aspera":
            check_command("ascp")
        else:
            check_command("prefetch")
            check_command("fasterq-dump")
            check_command("gzip")

    # ---------------------------------------------------------
    # 3) Prepare output directories
    # ---------------------------------------------------------
    base_dir = Path(args.outdir)
    
    if not is_gsa and not project_id and args.run_list:
        run_list_path = Path(args.run_list)
        if not run_list_path.exists():
            sys.stderr.write(f"ERROR: File not found: {run_list_path}\n")
            sys.exit(1)
        with run_list_path.open() as f:
            runs = [x.strip() for x in f if x.strip()]
        if runs:
            project_id = infer_bioproject_from_run(runs[0])
        else:
            sys.stderr.write("ERROR: Run list is empty.\n")
            sys.exit(1)

    if not project_id:
        sys.stderr.write("ERROR: Could not determine a project ID.\n")
        sys.exit(1)

    if str(base_dir) == ".":
        project_dir = Path(project_id)
    else:
        project_dir = base_dir / project_id

    fastq_dir = project_dir / "fastq"
    fastq_dir.mkdir(parents=True, exist_ok=True)
    
    if not is_gsa and args.method == "sra":
        sra_dir = project_dir / "sra"
        sra_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Output directory: {project_dir}")

    # ---------------------------------------------------------
    # 4) Download
    # ---------------------------------------------------------
    
    # === Branch A: GSA (recursive download) ===
    if is_gsa:
        gsa_key_path = find_gsa_aspera_key(args.gsa_key)
        if not gsa_key_path:
            sys.stderr.write("ERROR: GSA Aspera key file not found. Provide --gsa-key or place aspera_gsa.openssh here.\n")
            sys.exit(1)

        # Auto-retry across common partitions (gsa/gsa2/gsa3) when using the default prefix.
        prefixes_to_try = []
        if args.gsa_src != DEFAULT_GSA_SRC_PREFIX:
            print(f"[INFO] Using user-specified prefix: {args.gsa_src}")
            prefixes_to_try = [args.gsa_src]
        else:
            print("[INFO] No custom prefix provided; auto-trying: gsa, gsa2, gsa3")
            prefixes_to_try = ["gsa", "gsa2", "gsa3"]

        success = False
        for prefix in prefixes_to_try:
            print(f"\n--- Trying prefix: {prefix} ---")
            if download_gsa_recursive(
                project_id,
                fastq_dir,
                str(gsa_key_path),
                args.bandwidth,
                args.gsa_user,
                prefix
            ):
                success = True
                break
        
        if not success:
            print("\n[ERROR] All prefix attempts failed.")
            print("Check:")
            print("1) Project ID is correct (CRAxxxxxx)")
            print("2) Username is correct (try --gsa-user aspera01)")
            print("3) Network connectivity to CNCB Aspera (port 33001)")
            sys.exit(1)

    # === Branch B: NCBI/ENA ===
    else:
        if args.project and not runs:
            runs = get_runs_from_bioproject(project_id)
            with (project_dir / "run.list").open("w") as f:
                for r in runs:
                    f.write(r + "\n")

        total = len(runs)
        if tqdm:
            iter_obj = tqdm(runs, desc="SRA/ENA progress", unit="run")
        else:
            iter_obj = runs

        for idx, run_id in enumerate(iter_obj):
            if not tqdm:
                print(f"\n--- Processing {run_id} ({idx+1}/{total}) ---")
            
            if args.method == "sra":
                prefetch_run(run_id, sra_dir, args.max_size)
                convert_sra_to_fastq(run_id, sra_dir, fastq_dir, args.threads, args.verify_gzip)
            else:
                key = find_ena_aspera_key(args.aspera_key)
                if not key:
                    print("[WARN] ENA Aspera key not provided/found; running ascp without -i.")

                download_ena_aspera(run_id, fastq_dir, key, args.bandwidth, args.verify_gzip)

    print("\n[DONE] All tasks finished.")


if __name__ == "__main__":
    main()
