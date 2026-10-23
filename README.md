# AlphaFold 3 Confidence Analysis

`analyze_af3.py` reads AlphaFold 3 confidence JSON files and generates PNG plots for selected models. It also prints global confidence statistics to the terminal.

## Features

For each selected model, the script generates:

- A chain-pair ipTM heatmap.
- A separate per-atom pLDDT line plot for each chain.
- A predicted aligned error (PAE) heatmap.
- A contact probability heatmap.

The terminal output includes `fraction_disordered`, `has_clash`, `iptm`, `num_recycles`, `ptm`, and `ranking_score`. These statistics are printed but are not saved to a table.

## Requirements

Use Python 3 with these packages:

```bash
python3 -m pip install numpy pandas seaborn matplotlib ipywidgets
```

`ipywidgets` is imported by the script even when running from a terminal. The script creates a dropdown widget, but does not display or connect it to an interactive interface; the plots are generated automatically for all chains.

## Input files

For each selected model number, the script expects two files in the current working directory:

```text
<prefix>_full_data_<number>.json
<prefix>_summary_confidences_<number>.json
```

For example:

```text
prediction_full_data_0.json
prediction_summary_confidences_0.json
prediction_full_data_1.json
prediction_summary_confidences_1.json
```

The full-data JSON must contain:

```text
atom_chain_ids
atom_plddts
token_res_ids
pae
contact_probs
```

The summary-confidence JSON must contain:

```text
chain_iptm
chain_pair_iptm
chain_ptm
fraction_disordered
has_clash
iptm
num_recycles
ptm
ranking_score
```

Although the script constructs a `<prefix>_model_<number>.cif` path, it does not open or analyze that structure file. The JSON files provide all data used by this script.

## Configuration

Edit these variables in `analyze_af3.py` before running:

```python
output_folder = "analysis"
model = "prediction"
model_list = ['0', '1', '2', '3', '4']
```

| Variable | Purpose |
| --- | --- |
| `output_folder` | Directory where plots are saved, relative to the current working directory unless an absolute path is supplied. |
| `model` | Shared input filename prefix, excluding `_full_data_...` and `_summary_confidences_...`. |
| `model_list` | Model numbers to process, expressed as strings. |

For one model, use:

```python
model_list = ['0']
```

The script has no command-line arguments. Settings are changed directly in the file.

## Running the analysis

Change to the directory containing the input JSON files, then run the script:

```bash
cd /path/to/prediction_files
python3 /path/to/analyze_af3.py
```

Input paths are resolved from the current working directory, not from the directory containing the script. To save terminal output as well as plots:

```bash
python3 /path/to/analyze_af3.py > analysis_log.txt 2>&1
```

On a machine without a graphical display, use Matplotlib's noninteractive backend:

```bash
MPLBACKEND=Agg python3 /path/to/analyze_af3.py
```

## Outputs

Each selected model receives its own directory:

```text
analysis/
    Model_0/
        iptm_matrix_heatmap_Model_0.png
        pae_heatmap_Model_0.png
        contact_probs_heatmap_Model_0.png
        plDDT/
            analysis_pLDDT_Model_0_Chain_A.png
            analysis_pLDDT_Model_0_Chain_B.png
    Model_1/
        iptm_matrix_heatmap_Model_1.png
        pae_heatmap_Model_1.png
        contact_probs_heatmap_Model_1.png
        plDDT/
            Model_0_pLDDT_Model_1_Chain_A.png
            Model_0_pLDDT_Model_1_Chain_B.png
```

This example assumes the default `output_folder="analysis"`, models processed in order starting at zero, and two chains labeled A and B.

**Current filename behavior:** the script reuses a `folder_prefix` variable. The first model's pLDDT filenames start with the output-folder name; later models' pLDDT filenames start with the previously processed model's folder name. The containing `Model_<number>` directory and the `_Model_<number>_` portion of each filename identify the model being plotted. Heatmap filenames use the current model number consistently.

Existing files with matching output paths are overwritten when the script runs again.

## Plot details

| Plot | Data used | Axes and labels |
| --- | --- | --- |
| ipTM matrix | `chain_pair_iptm` | Chains are labeled A, B, ..., Z, AA, AB, ... by matrix position. |
| pLDDT | `atom_plddts`, grouped using `atom_chain_ids` | One line plot per chain. The x-axis uses the original zero-based atom-array index, not residue numbering or an atom identifier read from the structure. |
| PAE | `pae` | Full input matrix; numerical axis ticks are hidden. The color bar is labeled in angstroms. |
| Contact probability | `contact_probs` | Full input matrix, with sequential one-based position labels and a contact probability color bar. |

## Current assumptions and limitations

- **Chain labels:** pLDDT data groups are relabeled A, B, C, and so on, but the plotting loop looks them up using the original `atom_chain_ids`. Input chain labels must match the generated labels and grouping order. Other labels, including gaps such as A and C, can cause a `KeyError`.
- **Token numbering:** the script infers chain lengths from breaks in consecutive `token_res_ids`. Nonconsecutive numbering and nonstandard tokenization can give misleading chain-length and contact-map axis labels. Protein residue numbering is not read from the CIF file.
- **Missing or incompatible input:** all selected files and required keys must be present. A JSON read error is printed, but processing does not recover gracefully; missing keys or files can stop the run.
- **Large predictions:** the script loads complete matrices and draws full heatmaps. Large complexes may require substantial memory and plotting time.
- **No structural analysis:** the script does not modify structures, calculate atomic contacts from coordinates, perform docking, or compare models by structural alignment.
- **No combined results table:** plots are saved separately for each model; global statistics are available in terminal output or a redirected log.

This README describes the supplied script as written, including its existing filename and chain-label behavior.
