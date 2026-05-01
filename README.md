# afparse

Batch parser and visualizer for AlphaFold3 prediction results.

After running AlphaFold3 on hundreds of proteins, results are scattered
across subdirectories with nested JSONs and CSVs. `afparse` extracts the
metrics you care about — ranking scores, pLDDT, PAE — and turns them
into a sortable summary table or publication-ready plots, in one command.

## Three subcommands

| Command | What it does | Output |
|---------|-------------|--------|
| `afparse summary` | Scan all proteins, extract confidence metrics | CSV table |
| `afparse plddt` | Per-residue pLDDT plot with confidence bands | PNG |
| `afparse pae` | Predicted Aligned Error heatmap | PNG |

## Quick start

```bash
git clone https://github.com/cjrkljfsjiv-netizen/afparse.git
cd afparse
pip install -r requirements.txt

# Batch summary across all predictions
python afparse.py summary -d examples -o af_summary.csv

# Per-residue pLDDT plot for one protein
python afparse.py plddt -d examples/A1L0T0

# PAE heatmap for one protein
python afparse.py pae -d examples/A1L0T0
```

## Example output

### Summary CSV

```
protein_id  ranking_score  ptm   mean_plddt  fraction_disordered  has_clash  n_samples
A1L0T0      0.96           0.94  90.35       0.04                 0.0        5
A5PLL7      0.89           0.85  —           0.08                 0.0        5
B7ZAQ6      0.78           0.73  —           0.09                 0.0        5
```

### pLDDT plot

![pLDDT example](examples/plddt_example.png)

Colour bands follow the AlphaFold confidence scheme:
blue (>90, very high), light blue (70–90), yellow (50–70), orange (<50).

### PAE heatmap

![PAE example](examples/pae_example.png)

Low PAE (dark green) = high confidence in relative positioning between
residue pairs. Distinct blocks along the diagonal indicate domain
boundaries.

## Metrics extracted by `summary`

| Column | Source | Description |
|--------|--------|-------------|
| `ranking_score` | summary_confidences.json | Overall prediction quality (0–1) |
| `ptm` | summary_confidences.json | Predicted TM-score |
| `iptm` | summary_confidences.json | Interface pTM (multimer only) |
| `mean_plddt` | confidences.json | Mean per-atom pLDDT (0–100) |
| `min_plddt` | confidences.json | Lowest pLDDT in the prediction |
| `plddt_above_70_pct` | confidences.json | % of atoms with pLDDT ≥ 70 |
| `n_residues` | confidences.json | Number of residue tokens |
| `fraction_disordered` | summary_confidences.json | Fraction predicted disordered |
| `has_clash` | summary_confidences.json | Steric clash indicator |
| `best_sample_score` | ranking_scores.csv | Best ranking score across samples |
| `n_samples` | ranking_scores.csv | Number of seed/sample runs |

## Expected input layout

```
af_output/
├── PROTEIN_A/
│   ├── PROTEIN_A_summary_confidences.json
│   ├── PROTEIN_A_confidences.json
│   ├── PROTEIN_A_ranking_scores.csv
│   ├── PROTEIN_A_model.cif              (not read by afparse)
│   └── seed-1_sample-*/                 (not read by afparse)
├── PROTEIN_B/
│   └── ...
```

This is the default output layout of AlphaFold3. No renaming needed.

## Requirements

- Python 3.8+
- `numpy`, `matplotlib`

## Roadmap

- [x] Multi-chain PAE with chain boundary lines (red lines at chain boundaries)
- [ ] AlphaFold2 / ColabFold format support
- [ ] Batch pLDDT overlay (multiple proteins on one plot)
- [ ] HTML report generation

## License

MIT
