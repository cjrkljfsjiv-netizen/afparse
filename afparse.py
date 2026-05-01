#!/usr/bin/env python3
"""
afparse — batch parser and visualizer for AlphaFold3 prediction results.

Subcommands:
    summary   Scan an AF3 output directory and produce a CSV summary table.
    plddt     Plot per-residue pLDDT confidence for one prediction.
    pae       Plot the Predicted Aligned Error (PAE) heatmap for one prediction.

Usage:
    python afparse.py summary -d af_output/ -o results.csv
    python afparse.py plddt   -d af_output/A1L0T0 -o plddt.png
    python afparse.py pae     -d af_output/A1L0T0 -o pae.png
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# ═══════════════════════════════════════════════════════════════════════
# Parsers — read AF3 output files
# ═══════════════════════════════════════════════════════════════════════

def find_file(directory, suffix):
    """Find a file ending with *suffix* inside *directory*."""
    for f in os.listdir(directory):
        if f.endswith(suffix):
            return os.path.join(directory, f)
    return None


def load_json(path):
    with open(path) as f:
        return json.load(f)


def parse_summary_confidences(directory):
    """Extract metrics from *_summary_confidences.json."""
    path = find_file(directory, "_summary_confidences.json")
    if not path:
        return None
    data = load_json(path)
    return {
        "ptm": data.get("ptm"),
        "iptm": data.get("iptm"),
        "ranking_score": data.get("ranking_score"),
        "fraction_disordered": data.get("fraction_disordered"),
        "has_clash": data.get("has_clash"),
        "chain_ptm": data.get("chain_ptm", [None])[0],
    }


def parse_confidences(directory):
    """Extract per-residue pLDDT and PAE matrix from *_confidences.json."""
    path = find_file(directory, "_confidences.json")
    # Skip per-sample confidences files
    if path and "seed-" in path:
        path = None
    # Prefer top-level confidences file
    for f in os.listdir(directory):
        if f.endswith("_confidences.json") and "seed-" not in f:
            path = os.path.join(directory, f)
            break
    if not path:
        return None
    return load_json(path)


def parse_ranking_scores(directory):
    """Read *_ranking_scores.csv and return list of (seed, sample, score)."""
    path = find_file(directory, "_ranking_scores.csv")
    if not path:
        return []
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append({
                "seed": int(row["seed"]),
                "sample": int(row["sample"]),
                "ranking_score": float(row["ranking_score"]),
            })
    return rows


# ═══════════════════════════════════════════════════════════════════════
# Subcommand: summary
# ═══════════════════════════════════════════════════════════════════════

def cmd_summary(args):
    """Scan all protein subdirectories and emit a CSV summary."""
    base = Path(args.dir)
    if not base.is_dir():
        sys.exit(f"Error: '{base}' not found.")

    entries = sorted(
        d.name for d in base.iterdir()
        if d.is_dir() and not d.name.startswith(".")
    )
    if not entries:
        sys.exit(f"No protein subdirectories found in '{base}'.")

    rows = []
    for entry in entries:
        entry_dir = base / entry

        # Summary confidences
        metrics = parse_summary_confidences(entry_dir)
        if metrics is None:
            print(f"[SKIP] {entry}: no summary_confidences.json")
            continue

        # Per-residue pLDDT
        conf = parse_confidences(entry_dir)
        if conf and "atom_plddts" in conf:
            plddts = conf["atom_plddts"]
            metrics["mean_plddt"] = round(np.mean(plddts), 2)
            metrics["min_plddt"] = round(np.min(plddts), 2)
            metrics["plddt_above_70_pct"] = round(
                sum(1 for p in plddts if p >= 70) / len(plddts) * 100, 1
            )
            metrics["n_residues"] = len(conf.get("token_res_ids", []))
        else:
            metrics["mean_plddt"] = None
            metrics["min_plddt"] = None
            metrics["plddt_above_70_pct"] = None
            metrics["n_residues"] = None

        # Ranking scores across samples
        samples = parse_ranking_scores(entry_dir)
        if samples:
            scores = [s["ranking_score"] for s in samples]
            metrics["best_sample_score"] = round(max(scores), 4)
            metrics["n_samples"] = len(samples)
        else:
            metrics["best_sample_score"] = None
            metrics["n_samples"] = None

        metrics["protein_id"] = entry
        rows.append(metrics)

    if not rows:
        sys.exit("No valid results found.")

    # Sort by ranking_score descending
    rows.sort(key=lambda r: r.get("ranking_score") or 0, reverse=True)

    # Write CSV
    columns = [
        "protein_id", "ranking_score", "ptm", "iptm", "mean_plddt",
        "min_plddt", "plddt_above_70_pct", "n_residues",
        "fraction_disordered", "has_clash",
        "best_sample_score", "n_samples", "chain_ptm",
    ]
    output = args.output or "af_summary.csv"
    with open(output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Done. {len(rows)} proteins -> {output}")

    # Quick stats
    scores = [r["ranking_score"] for r in rows if r["ranking_score"]]
    plddts = [r["mean_plddt"] for r in rows if r["mean_plddt"]]
    if scores:
        print(f"\nRanking score: mean={np.mean(scores):.3f}  "
              f"min={min(scores):.3f}  max={max(scores):.3f}")
    if plddts:
        print(f"Mean pLDDT:    mean={np.mean(plddts):.1f}  "
              f"min={min(plddts):.1f}  max={max(plddts):.1f}")


# ═══════════════════════════════════════════════════════════════════════
# Subcommand: plddt
# ═══════════════════════════════════════════════════════════════════════

PLDDT_BANDS = [
    (90, 100, "#0053d6", "Very high (>90)"),
    (70,  90, "#65cbf3", "Confident (70-90)"),
    (50,  70, "#ffdb13", "Low (50-70)"),
    ( 0,  50, "#ff7d45", "Very low (<50)"),
]


def cmd_plddt(args):
    """Plot per-residue pLDDT for a single prediction."""
    conf = parse_confidences(args.dir)
    if not conf:
        sys.exit(f"Error: no confidences.json found in '{args.dir}'.")

    plddts = conf["atom_plddts"]
    res_ids = conf.get("token_res_ids", list(range(1, len(plddts) + 1)))

    # Aggregate to per-residue (atom_plddts is per-atom; average per residue)
    from collections import defaultdict
    residue_plddt = defaultdict(list)
    chain_ids = conf.get("atom_chain_ids", ["A"] * len(plddts))
    # token-level pLDDT (if same length as token_res_ids, use directly)
    if len(plddts) != len(res_ids):
        # atom-level: need to aggregate — use token_res_ids length as guide
        # For simplicity, just plot atom-level and label x as "atom index"
        x = list(range(len(plddts)))
        y = plddts
        xlabel = "Atom index"
    else:
        x = list(range(len(plddts)))
        y = plddts
        xlabel = "Residue index"

    protein_id = Path(args.dir).name

    fig, ax = plt.subplots(figsize=(12, 4))

    # Background colour bands
    for lo, hi, colour, label in PLDDT_BANDS:
        ax.axhspan(lo, hi, color=colour, alpha=0.15)

    ax.plot(x, y, linewidth=0.6, color="black", alpha=0.8)
    ax.set_xlim(0, len(x))
    ax.set_ylim(0, 100)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("pLDDT")
    ax.set_title(f"Per-residue pLDDT: {protein_id}")

    # Legend for bands
    from matplotlib.patches import Patch
    legend = [Patch(facecolor=c, alpha=0.3, label=l) for _, _, c, l in PLDDT_BANDS]
    ax.legend(handles=legend, loc="lower left", fontsize=8)

    plt.tight_layout()
    output = args.output or f"plddt_{protein_id}.png"
    plt.savefig(output, dpi=150)
    print(f"Saved {output}  (mean pLDDT: {np.mean(y):.1f})")
    if args.show:
        plt.show()
    plt.close()


# ═══════════════════════════════════════════════════════════════════════
# Subcommand: pae
# ═══════════════════════════════════════════════════════════════════════

def find_chain_boundaries(conf):
    """
    Detect chain boundaries from token_chain_ids in the confidences JSON.

    Returns a list of token indices where one chain ends and the next begins,
    suitable for drawing separator lines on PAE heatmaps.
    """
    chain_ids = conf.get("token_chain_ids", [])
    if not chain_ids:
        return [], []

    boundaries = []
    labels = []
    prev = chain_ids[0]
    labels.append(prev)
    for i, cid in enumerate(chain_ids):
        if cid != prev:
            boundaries.append(i)
            labels.append(cid)
            prev = cid
    return boundaries, labels


def cmd_pae(args):
    """Plot the PAE heatmap for a single prediction."""
    conf = parse_confidences(args.dir)
    if not conf:
        sys.exit(f"Error: no confidences.json found in '{args.dir}'.")
    if "pae" not in conf:
        sys.exit("Error: 'pae' matrix not found in confidences.json.")

    pae = np.array(conf["pae"])
    protein_id = Path(args.dir).name

    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=args.vmax)
    ax.set_xlabel("Scored residue")
    ax.set_ylabel("Aligned residue")
    ax.set_title(f"Predicted Aligned Error: {protein_id}")

    # Draw chain boundary lines for multi-chain complexes
    boundaries, chain_labels = find_chain_boundaries(conf)
    if boundaries:
        for b in boundaries:
            ax.axhline(b - 0.5, color="red", linewidth=1, alpha=0.7)
            ax.axvline(b - 0.5, color="red", linewidth=1, alpha=0.7)
        # Label chains along the top edge
        starts = [0] + boundaries
        ends = boundaries + [pae.shape[0]]
        for label, s, e in zip(chain_labels, starts, ends):
            mid = (s + e) / 2
            ax.text(mid, -pae.shape[0] * 0.02, label,
                    ha="center", va="bottom", fontsize=8, color="red",
                    fontweight="bold")
        print(f"Chains: {' | '.join(chain_labels)} "
              f"(boundaries at tokens {boundaries})")

    cbar = fig.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label("Expected position error (A)")

    plt.tight_layout()
    output = args.output or f"pae_{protein_id}.png"
    plt.savefig(output, dpi=150)
    print(f"Saved {output}  (matrix: {pae.shape[0]}x{pae.shape[1]}, "
          f"mean PAE: {pae.mean():.2f} A)")
    if args.show:
        plt.show()
    plt.close()


# ═══════════════════════════════════════════════════════════════════════
# CLI
# ═══════════════════════════════════════════════════════════════════════

def main():
    ap = argparse.ArgumentParser(
        prog="afparse",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = ap.add_subparsers(dest="command", required=True)

    # ── summary ──
    p_summary = sub.add_parser("summary",
                               help="Batch-extract metrics from an AF3 output directory")
    p_summary.add_argument("-d", "--dir", required=True,
                           help="AF3 output root (contains one subdir per protein)")
    p_summary.add_argument("-o", "--output", default=None,
                           help="Output CSV path (default: af_summary.csv)")

    # ── plddt ──
    p_plddt = sub.add_parser("plddt",
                             help="Plot per-residue pLDDT for one prediction")
    p_plddt.add_argument("-d", "--dir", required=True,
                         help="Single protein result directory")
    p_plddt.add_argument("-o", "--output", default=None,
                         help="Output PNG path")
    p_plddt.add_argument("--show", action="store_true",
                         help="Show plot interactively")

    # ── pae ──
    p_pae = sub.add_parser("pae",
                           help="Plot PAE heatmap for one prediction")
    p_pae.add_argument("-d", "--dir", required=True,
                       help="Single protein result directory")
    p_pae.add_argument("-o", "--output", default=None,
                       help="Output PNG path")
    p_pae.add_argument("--vmax", type=float, default=30.0,
                       help="Max PAE value for colour scale (default: 30)")
    p_pae.add_argument("--show", action="store_true",
                       help="Show plot interactively")

    args = ap.parse_args()

    if args.command == "summary":
        cmd_summary(args)
    elif args.command == "plddt":
        cmd_plddt(args)
    elif args.command == "pae":
        cmd_pae(args)


if __name__ == "__main__":
    main()
