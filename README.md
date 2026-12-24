# Derivatization-node

**Processing Node for Derivatization-Driven Annotation via Functional Group-Specific Reactions Using Compound Discoverer Software**

## Overview
The **Expected Compounds 2.0** node is an R-based Scripting Node designed to integrate seamlessly with Thermo Fisher's Compound Discoverer software. It facilitates the discovery and annotation of derivatized compounds by detecting mass shifts associated with specific functional group reactions (one, two or three reagent molecules added, each with a user-defined mass shift, plus optional extra reactions).

By comparing potential products against precursors found in control samples, the node effectively filters out noise and highlights chemically and biologically relevant derivatization pairs.

## Key Features
* **Automated Mass Shift Detection:** Identifies potential products of derivatization reactions based on specific, user-defined mass shifts.
* **Control Sample Filtering:** Uses Control samples (input files whose `Sample Type` contains "Control") to locate original precursor compounds, ensuring that matched products are derived from actual sample components rather than background noise.
* **Precursor-Product Pair Linking:** Automatically generates paired links (e.g., `Product_1x_1`) between the suspected precursor and the resulting derivatized product.
* **Flexible Configuration:** Easily customize mass shifts and mass matching tolerances directly from the Compound Discoverer user interface.

## Prerequisites
* **Compound Discoverer** (Thermo Fisher) installed.
* **R (v4.0 or higher)** installed on the machine running Compound Discoverer.
* Required R packages: `data.table`, `RJSONIO`, `dplyr`, `stringr`, `tidyr`. Install them before first use (the script also tries to install missing packages from CRAN).

## Installation & Setup
1. Clone or download this repository to your local machine.
2. Run `Rscript setup_node.R` from the repository folder. It fills in the paths of your `Rscript.exe` and of the node script and writes `Node files/node.local.json` (an existing one is backed up to `node.local.json.bak`).
   *Manual alternative:* copy `Node files/node.json.template` to `node.json`, replace `<PATH_TO_Rscript.exe>` with the full path of your `Rscript.exe` (e.g. `"C:\\Program Files\\R\\R-4.5.2\\bin\\Rscript.exe"`) and `<PATH_TO_REPO>` with the absolute path of the repository folder.
3. Register the generated `node.local.json` (or your edited `node.json`) in Compound Discoverer as a custom Scripting Node.

## Data for testing
Data presented in the manuscript can be downloaded at **insert the link when published**

## Usage
1. Add the **"Expected Compounds 2.0"** node to your Compound Discoverer workflow as a Post-Processing node.
2. Ensure it is connected to upstream nodes that output the **Compounds**, **Compounds per File**, and **Input Files** tables.
3. Select the node in your workflow to configure its parameters:
   * **Tolerance:** Mass tolerance for matching precursors to products, in the unit set below. (Default: `0.005` Da)
   * **Thiol Mass** (`Product_1x`): Mass shift for adding one reagent molecule. Set to `0` to disable. (The parameters keep their original names for compatibility with saved workflows; they are not limited to thiols, and any reagent mass can be entered.)
   * **DiThiol Mass** (`Product_2x`): Mass shift for adding two reagent molecules. Set to `0` to disable.
   * **Custom 1** (`Product_3x`): Mass shift for adding three reagent molecules. Set to `0` to disable.

   * **Tolerance Unit:** `Da` (default) or `ppm` (relative to the expected mass).
   * **Extra Reactions** (optional): any number of additional reactions as `Label=Mass` pairs separated by semicolons, e.g. `Acetyl=42.01056; Methyl=14.01565`. Each gets its own product/precursor flag columns and pair labels, in addition to the three slots above.
   * **Estimate False Pairs** (optional, default off): repeats the search with decoy mass shifts (the real shift plus integer-Da offsets of ±5 to ±10 Da) and reports how many "products" appear by chance. The summary goes to the node log and to `false_pair_estimate.csv` next to the other node output files. Use it to report a target-decoy false-pair estimate for your data and tolerance.

## How the matching works
For each active reaction (mass shift `Δ`), using the neutral `Calc MW` of every compound:
1. **Expected products:** every compound detected in the **Control** files (not only those unique to them) gets an expected product mass, `Calc MW + Δ`.
2. **Products and precursors, from one join:** the expected masses are matched against all compounds in the *Compounds* table (within the tolerance). A compound that matches is a **product**. A control compound that has at least one matching product is a **suspected precursor**; control compounds with no detected product are *not* flagged. This is why precursors are determined from the matches and not simply from the Control list.
3. **Pairs:** products are linked to their precursors (`Product = Precursor + Δ`), producing the `Pairs` labels (e.g. `Product_1x_1`).

The mass shifts are reagent-specific (for example +78.0139 for 2-mercaptoethanol or +119.0405 for N-acetylcysteamine, per reactive site). `Product_1x`, `Product_2x` and `Product_3x` are the three built-in slots (1, 2 or 3 reagent molecules added).

## Output
Upon successful execution, the node will append new data to your Compound Discoverer result tables:
* **Boolean Flags:** New columns indicating whether a compound is a product (e.g., `Product_1x = True`) or a precursor (e.g., `Suspected_precursor_Product_1x = True`).
* **Pairs Column:** A `Pairs` column detailing specific Precursor-Product linkages, allowing for easy sorting and filtering of successfully derivatized components.

## Tests
A dependency-free test suite (base R) checks the matching functions and runs the node end-to-end on synthetic Compound Discoverer tables built from exact masses of deoxynivalenol and four methacrylate standards (HEMA, TEGDMA, UDMA, BisGMA) with 2-mercaptoethanol adducts, including negative controls (wrong reagent shift, mismatched control):

```
Rscript tests/run_tests.R
```

## Advanced settings (environment variables)
* `CD_NODE_OUTDIR`: base folder for node output files (default `c:/temp/cd_out`; a subfolder per workflow is created).
* `CD_NODE_DEBUG=1`: also save the R session image (`CD node Rimage.dat`) next to the node input JSON.

## AI assistance disclosure
AI tools were used in developing this software; the author reviewed the results and is responsible for the content.
* **Version 1.0 (tag `v1.0-paper`):** the script was optimized with the help of an AI tool other than Claude (stated in the script header).
* **Development after v1.0** (input validation, single-join matching refactor, test suite, optional false-pair estimate, ppm tolerance, extra reactions, `setup_node.R`, reaction labels and README updates): written with Claude Code (Anthropic, model Claude Sonnet 5.5) under the author's direction. Commits made with this assistance carry a `Co-Authored-By` trailer. Every change was checked against the previous script's output and the tests in `tests/`.

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
