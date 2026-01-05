#!/usr/bin/env python3

"""
QIIME 2 ASV remedy workflow.

This script starts from existing DADA2 outputs:
  - table.qza
  - rep-seqs.qza

It generates:
  - Taxonomy (QZA/QZV) + exported taxonomy files
  - Phylogenetic tree (QZA) + exported tree files
  - Exported ASV table (BIOM + TSV)

Author: Runze Yang
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path
from shlex import quote


def format_cmd(cmd: list[str]) -> str:
    return " ".join(quote(x) for x in cmd)


def run(cmd: list[str], *, dry_run: bool) -> None:
    print(f"[CMD] {format_cmd(cmd)}")
    if dry_run:
        return
    subprocess.run(cmd, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate taxonomy, phylogenetic tree, and exported ASV table from an existing DADA2 output folder."
        )
    )
    parser.add_argument("qza_dir", type=Path, help="Directory containing table.qza and rep-seqs.qza")
    parser.add_argument("classifier", type=Path, help="QIIME 2 classifier (e.g., *.qza)")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing")
    args = parser.parse_args()

    qza_dir = args.qza_dir.resolve()
    classifier_path = args.classifier.resolve()

    if not qza_dir.is_dir():
        sys.stderr.write(f"[ERROR] QZA directory not found: {qza_dir}\n")
        sys.exit(1)
    if not classifier_path.is_file():
        sys.stderr.write(f"[ERROR] Classifier file not found: {classifier_path}\n")
        sys.exit(1)

    table_qza = qza_dir / "table.qza"
    rep_seqs_qza = qza_dir / "rep-seqs.qza"
    if not table_qza.is_file() or not rep_seqs_qza.is_file():
        sys.stderr.write(
            f"[ERROR] Required inputs not found in {qza_dir}: table.qza and/or rep-seqs.qza\n"
        )
        sys.exit(1)

    tax_qza_out = qza_dir / "taxonomy-asv.qza"
    tax_qzv_out = qza_dir / "taxonomy-asv.qzv"
    tax_export_out = qza_dir / "exported-taxonomy-asv"

    align_out = qza_dir / "aligned-rep-seqs-asv.qza"
    mask_align_out = qza_dir / "masked-aligned-rep-seqs-asv.qza"
    unrooted_tree_out = qza_dir / "unrooted-tree-asv.qza"
    rooted_tree_out = qza_dir / "rooted-tree-asv.qza"
    tree_export_out = qza_dir / "exported-rooted-tree-asv"

    table_export_out = qza_dir / "exported-asv-table"
    biom_file = table_export_out / "feature-table.biom"
    asv_table_tsv = table_export_out / "asv_table.tsv"

    try:
        print("[INFO] Step 1/3: Taxonomy classification (ASV)")
        run(
            [
                "qiime",
                "feature-classifier",
                "classify-sklearn",
                "--i-classifier",
                str(classifier_path),
                "--i-reads",
                str(rep_seqs_qza),
                "--o-classification",
                str(tax_qza_out),
            ],
            dry_run=args.dry_run,
        )
        run(
            [
                "qiime",
                "metadata",
                "tabulate",
                "--m-input-file",
                str(tax_qza_out),
                "--o-visualization",
                str(tax_qzv_out),
            ],
            dry_run=args.dry_run,
        )
        run(
            [
                "qiime",
                "tools",
                "export",
                "--input-path",
                str(tax_qza_out),
                "--output-path",
                str(tax_export_out),
            ],
            dry_run=args.dry_run,
        )

        print("[INFO] Step 2/3: Phylogenetic tree (ASV)")
        run(
            [
                "qiime",
                "phylogeny",
                "align-to-tree-mafft-fasttree",
                "--i-sequences",
                str(rep_seqs_qza),
                "--o-alignment",
                str(align_out),
                "--o-masked-alignment",
                str(mask_align_out),
                "--o-tree",
                str(unrooted_tree_out),
                "--o-rooted-tree",
                str(rooted_tree_out),
            ],
            dry_run=args.dry_run,
        )
        run(
            [
                "qiime",
                "tools",
                "export",
                "--input-path",
                str(rooted_tree_out),
                "--output-path",
                str(tree_export_out),
            ],
            dry_run=args.dry_run,
        )

        print("[INFO] Step 3/3: Export ASV table (BIOM -> TSV)")
        run(
            [
                "qiime",
                "tools",
                "export",
                "--input-path",
                str(table_qza),
                "--output-path",
                str(table_export_out),
            ],
            dry_run=args.dry_run,
        )
        run(
            [
                "biom",
                "convert",
                "--input-file",
                str(biom_file),
                "--output-file",
                str(asv_table_tsv),
                "--to-tsv",
            ],
            dry_run=args.dry_run,
        )
    except subprocess.CalledProcessError as e:
        cmd = e.cmd if isinstance(e.cmd, list) else [str(e.cmd)]
        sys.stderr.write(f"[ERROR] Command failed ({e.returncode}): {format_cmd(cmd)}\n")
        sys.exit(e.returncode)

    print(f"[DONE] Outputs written to: {qza_dir}")


if __name__ == "__main__":
    main()
