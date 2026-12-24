# Derivatization-node

**Processing Node for Derivatization-Driven Annotation via Functional Group-Specific Reactions Using Compound Discoverer Software**

## Overview
The **Expected Compounds 2.0** node is an R-based Scripting Node designed to integrate seamlessly with Thermo Fisher's Compound Discoverer software. It facilitates the discovery and annotation of derivatized compounds by detecting mass shifts associated with specific functional group reactions (1-nitrogen, 2-nitrogen, or 3-nitrogen derivatization reactions, each with a user-defined mass shift).

By comparing potential products against precursors found in control samples, the node effectively filters out noise and highlights chemically and biologically relevant derivatization pairs.

## Key Features
* **Automated Mass Shift Detection:** Identifies potential products of derivatization reactions based on specific, user-defined mass shifts.
* **Control Sample Filtering:** Uses Control samples (input files whose `Sample Type` contains "Control") to locate original precursor compounds, ensuring that matched products are derived from actual sample components rather than background noise.
* **Precursor-Product Pair Linking:** Automatically generates paired links (e.g., `1_nitrogen_1`) between the suspected precursor and the resulting derivatized product.
* **Flexible Configuration:** Easily customize mass shifts and mass matching tolerances directly from the Compound Discoverer user interface.

## Prerequisites
* **Compound Discoverer** (Thermo Fisher) installed.
* **R (v4.0 or higher)** installed on the machine running Compound Discoverer.
* Required R packages: `data.table`, `RJSONIO`, `dplyr`, `stringr`, `tidyr`. Install them before first use (the script also tries to install missing packages from CRAN).

## Installation & Setup
1. Clone or download this repository to your local machine.
2. Copy `Node files/node.json.template` to `node.json` (or `node.local.json`) and open it in a text editor.
3. Replace the `<PATH_TO_Rscript.exe>` placeholder in `ExecutablePath` to point to your local `Rscript.exe` (e.g., `"C:\\Program Files\\R\\R-4.5.2\\bin\\Rscript.exe"`).
4. Replace `<PATH_TO_REPO>` in `ExecutableCommandLineArguments` with the absolute path of the `ExpectedCompounds_Node_Paper.R` script on your machine.
5. Register the `node.json` file in Compound Discoverer as a custom Scripting Node.

## Data for testing
Data presented in the manuscript can be downloaded at **insert the link when published**

## Usage
1. Add the **"Expected Compounds 2.0"** node to your Compound Discoverer workflow as a Post-Processing node.
2. Ensure it is connected to upstream nodes that output the **Compounds**, **Compounds per File**, and **Input Files** tables.
3. Select the node in your workflow to configure its parameters:
   * **Tolerance:** Mass tolerance in Daltons (Da) for matching precursors to products. (Default: `0.005`)
   * **Thiol Mass** (1_nitrogen): Mass shift for the 1-nitrogen reaction. Set to `0` to disable. (The parameter keeps its original name for compatibility with saved workflows.)
   * **DiThiol Mass** (2_nitrogen): Mass shift for the 2-nitrogen reaction. Set to `0` to disable.
   * **Custom 1** (3_nitrogen): Mass shift for the 3-nitrogen reaction. Set to `0` to disable.

## Output
Upon successful execution, the node will append new data to your Compound Discoverer result tables:
* **Boolean Flags:** New columns indicating whether a compound is a product (e.g., `1_nitrogen = True`) or a precursor (e.g., `Suspected_precursor_1_nitrogen = True`).
* **Pairs Column:** A `Pairs` column detailing specific Precursor-Product linkages, allowing for easy sorting and filtering of successfully derivatized components.

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
