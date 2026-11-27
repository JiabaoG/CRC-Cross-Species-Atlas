# QC, Mouse integration and annotation production recovery

## Quality control

| Source | Recovered release material | Evidentiary boundary |
| --- | --- | --- |
| Human discovery | Portable reapplication of 01import_py.ipynb C5/In[6] and C6/In[7]. Input is the already source-processed, unnormalised matrix on the source feature axis or its per-cell metric export. | Strictly >200 and <9,000 genes and MT <30%. The applied predicate includes no total-UMI or doublet gate. The original source-study QC is external. |
| Human external | Historical metadata selector from 06fib_h0903-2.ipynb In[128]. | The archived selector predates V2 deduplication. The external reconstruction used loader-stage integer X on the frozen roster. Use the separately authorised V2 roster for final membership. Later QC diagnostics were not exclusion criteria. |
| GSE198758 | Final scDblFinder-positive exclusion and freeze script. Original numeric gate excerpt. | The separate Scrublet-filtered output is a different branch. Full invocation of the scDblFinder run is unavailable. |
| GSE213567 | Numeric-flag selection and final QC scripts. Verified original flag expression and scDblFinder call excerpts. | The preserved QC inputs and stage-specific doublet records are required in the original layout. |
| GSE249625 | Mito flag, numeric gate and final freeze scripts. | The first gate uses positive UMI and MT ≤20%. Then genes ≥300 and UMI ≥500, followed by saved scDblFinder calls. |
| GSE253907 | Exact Flox numeric logic in the producer fragments. | The original downstream code combines audit paths from multiple projects. It remains private. |
| GSE260801 | Author whitelist raw-count restoration workflow identified. | The original script and library routing are retained privately. This restoration used the source whitelist and applied no new numerical or doublet filter. |
| GSE280631, GSE307774 | Numeric and final scDblFinder-based QC scripts, with archived scDblFinder call excerpts. | The final gate uses scDblFinder positives. Scrublet-only calls and Hb risk flags are review signals. GSE307774 stage 04 additionally takes the frozen GSE280631 reference H5AD explicitly. |
| CT26, MC38-Sham | Exact executed DoubletFinder call and sham selection excerpts. | CT26's final shNC preparation stages require the authorised source state. MC38-Sham was selected from a previously processed Seurat object. The complete raw-to-frozen MC38 filtering and doublet trajectory remains unbound. |

Each date-bound Mouse Python script implements one stage, with the original QC, count, identity, and freeze checks. The original machine-root expression was replaced by a required working-root path. Choose a separate writable working copy with the original relative input and metadata layout; these stages write inside that copy. No raw or derived study inputs are bundled. Four recovered R scripts preserve the recorded scDblFinder calls for GSE213567, GSE249625, GSE280631 and GSE307774. Run a dataset's R file with Rscript, a writable staged working root and, for GSE213567 only, the optional original GSM selector. These entries require zellkonverter, SingleCellExperiment, SummarizedExperiment, scDblFinder and BiocParallel in the approved environment. Historical exact version locks for all four R studies are unbound. The recovered R entries were checked with the Rscript parser and help interface. No production R runtime or real study input was replayed. The Markdown fragments remain non-executable provenance.

Upstream Human source code was previously identified in the public icbi-lab/crc-atlas snapshot at revision 82c15ecc2ea36baa0c4cffe8818bf58e21dcfc48. It is an external dependency with its own licensing and access conditions. No upstream source code is redistributed in these additions.

## Mouse 57-batch scVI evidence

The accepted archive binds observable fitted feature and latent dimensions, realised registered groups, loss traces, and an archived checkpoint digest. The ordered cell roster binds the saved latent used in muscvi_1104.ipynb C10/In[11]. C10 and C45/In[46] bind the portable graph parameters. The graph script reads the saved latent with ordered IDs and writes a graph-only H5AD. It neither opens weights nor trains a model.

The same-directory checkpoint's identity is verified. Whether that specific checkpoint generated the saved X_scVI, its selected epoch, the setup and fit invocation, the HVG recipe, training seed and fit-time software are not evidenced by the reviewed sources. Earlier models and 9-batch comparisons do not fill these gaps.

## Cell annotation

Human exact-ID transfer, curated major/detailed input fields, executed epithelial harmonisation and V2 preservation by roster have distinct roles. The Human harmonisation adapter operates on already labelled pre-map metadata. Mouse notebook excerpts recover early and final global maps, a stromal-to-epithelial correction, aggregation of reviewed lineages and display rules. Intermediate states, investigator decisions and authorised annotation checkpoints remain necessary. The current Figure 2 display refinements for unresolved labels are a separate downstream producer.
