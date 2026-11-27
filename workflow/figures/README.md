# Figure renderers

The release candidates here adapt the archived producers of Figure 6 and Supplementary Figure 1. Their command-line paths point to authorised, frozen inputs. Use a fresh output directory for every run. The analytical figures and Supplementary Figures 1–4 are indexed by their submitted PDFs and Source Data in the study resource index.

## Figure 6

```sh
python workflow/figures/plot_figure6_abc.py \
  --baseline APPROVED_PRODUCER_TREE \
  --font-dir ARIAL_DIRECTORY \
  --pdftoppm "$(command -v pdftoppm)" \
  --output NEW_RUN
```

The renderer expects SHA256-bound inputs in the original `Figure6/`, `Data/` and `SHA256SUMS.txt` layout. These comprise the producer PDF, its original scored geometry, frozen panel tables, full sample scores and full model scores. Some inputs require controlled access. It uses existing fixed human-reference rZ values and checks the 510 model–programme keys and availability. It creates the audited three-panel producer export in PDF and PNG and writes plot tables and verification receipts. The author’s subsequent Illustrator artwork is tracked independently; the retained plot values match the audited producer, and the copyedited display label Unassigned has a separate provenance entry.

## Supplementary Figure 1

```sh
python workflow/figures/plot_supplementary_figure1.py \
  --data APPROVED_FROZEN_S1_SOURCE_DATA \
  --fonts ARIAL_DIRECTORY \
  --human-only --output NEW_HUMAN_RUN

python workflow/figures/assemble_supplementary_figure1.py \
  --human-pdf NEW_HUMAN_RUN/Supplementary_Figure1_Human_V2.pdf \
  --human-png NEW_HUMAN_RUN/Supplementary_Figure1_Human_V2_a.png NEW_HUMAN_RUN/Supplementary_Figure1_Human_V2_b.png \
  --mouse-pdf APPROVED_FROZEN_MOUSE_PANEL.pdf \
  --mouse-png APPROVED_FROZEN_MOUSE_PANEL.png \
  --out NEW_ASSEMBLY
```

The released renderer expects the archived `full_marker_matrix.tsv`, `human_pooled_marker_values.tsv`, `figure2_row_order.tsv`, `matplotlib_Reds_lut.tsv`, `figure2_display_palette.tsv` and applicable species display mapping tables. It plots the frozen marker summaries. The assembler keeps the accepted mouse panel c and verifies native geometry, text, vector streams and rendered equivalence. It uses the separately approved marker replay outputs. The 11.26 submission binds its own separately formatted a, b and c PDF pages. Point the Arial options to locally installed font files obtained through an authorised operating-system or font-vendor distribution. Follow the applicable licence terms for use and embedding. This repository supplies no font files or redistribution permission.

## Validation and remaining scope

Create a Python 3.12 environment using `environments/figures_requirements.txt`. Figure 6 needs an independently installed Poppler `pdftoppm` executable. In this release preparation, synthetic unit and CLI checks exercise deterministic plot-input, label, colour scale and missingness handling. The earlier controlled Figure 6 producer replay gave identical PDF and PNG bytes. Exact replay of the later hand-edited submission layout is outside that receipt. No real-data fixtures are included here. Other figures remain documented through the frozen Source Data and the identified historical or manual assembly evidence.
