# EXPECTED COMPOUNDS 2.0 - SpectraMinds  
#===============================================================================
# Name   : SpectraMinds Expected Compounds (Registered Node Version)
# Author : Oscar Daniel Rangel Huerta (SpectraMinds), Optimized by AI
# Version: v4.0
# AI assistance: see "AI assistance disclosure" in the repository README.
# ===============================================================================

needed_pkgs <- c("data.table", "RJSONIO")
for (p in needed_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
library(data.table)
library(RJSONIO)

# Set CD_NODE_DEBUG=1 in the environment to also save the R session image.
debug_mode <- identical(Sys.getenv("CD_NODE_DEBUG"), "1")

#------------------#
# Helper Functions #
#------------------#
safe_fread <- function(path) {
  if (!file.exists(path)) {
    log_msg(sprintf("Error: File not found: %s", path))
    stop(sprintf("File not found: %s", path))
  }
  tryCatch(
    {
      dt <- fread(path)
      log_msg(sprintf("Read %s: %d rows, %d cols", basename(path), nrow(dt), ncol(dt)))
      return(dt)
    },
    error = function(e) {
      log_msg(sprintf("Read error %s: %s", path, e$message))
      stop(sprintf("Read error %s: %s", path, e$message))
    }
  )
}

safe_write <- function(df, path) {
  tryCatch(
    {
      write.table(df, file = path, sep = "\t", row.names = FALSE, quote = TRUE)
      log_msg(sprintf("Wrote %s", basename(path)))
    },
    error = function(e) {
      log_msg(sprintf("Write error %s: %s", path, e$message))
      stop(sprintf("Write error %s: %s", path, e$message))
    }
  )
}

insert_col_desc <- function(cd, newcol) append(cd, list(newcol))

# All pairs (a, b) with |b_mw - (a_mw + shift)| <= tol, as row indices into the
# input vectors. Single non-equi join; every flag below is derived from it.
# tol is in Da, or in ppm of the expected mass when ppm = TRUE.
mass_shift_pairs <- function(a_mw, b_mw, shift, tol, ppm = FALSE) {
  target <- a_mw + shift
  t <- if (ppm) abs(target) * tol / 1e6 else tol
  A <- data.table(a = seq_along(a_mw), lo = target - t, hi = target + t)
  B <- data.table(b = seq_along(b_mw), mw = b_mw)
  B[A, on = .(mw >= lo, mw <= hi), .(a = i.a, b = x.b), nomatch = NULL, allow.cartesian = TRUE]
}

# Parse "Label=Mass; Label2=Mass2" (the 'Extra Reactions' parameter) into a table.
parse_reactions <- function(x) {
  empty <- data.table(Label = character(), Mass = numeric())
  if (is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(trimws(x[1]))) return(empty)
  parts <- trimws(strsplit(x[1], ";", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  kv <- strsplit(parts, "=", fixed = TRUE)
  ok <- vapply(kv, function(k) length(k) == 2 && nzchar(trimws(k[1])) &&
                 !is.na(suppressWarnings(as.numeric(k[2]))), logical(1))
  if (!all(ok)) stop(sprintf("Cannot parse Extra Reactions entry '%s'. Use Label=Mass pairs separated by ';' (e.g. Acetyl=42.01056; DTT=153.99).", parts[!ok][1]))
  data.table(Label = trimws(vapply(kv, `[`, "", 1)), Mass = as.numeric(vapply(kv, `[`, "", 2)))
}

# Target-decoy estimate of chance matches. The same search is repeated with decoy
# shifts (real shift + integer-Da offsets, which keep the mass-defect distribution
# but correspond to no real reaction; |offset| >= 5 stays clear of isotope spacings).
# Decoy hits estimate how many of the real hits are expected by chance.
decoy_summary <- function(comp_mw, ctrl_mw, shift, tol, offsets = c(-10:-5, 5:10), ppm = FALSE) {
  per_decoy <- rbindlist(lapply(offsets, function(o) {
    fl <- flag_reaction(comp_mw, ctrl_mw, shift + o, tol, ppm)
    data.table(offset = o, decoy_shift = shift + o,
               products = sum(fl$is_product), control_precursors = sum(fl$is_ctrl_prec))
  }))
  real <- flag_reaction(comp_mw, ctrl_mw, shift, tol, ppm)
  n_real <- sum(real$is_product)
  list(per_decoy = per_decoy,
       summary = data.table(shift = shift, real_products = n_real,
                            decoy_mean = mean(per_decoy$products), decoy_max = max(per_decoy$products),
                            est_false_fraction = if (n_real > 0) min(1, mean(per_decoy$products) / n_real) else NA_real_))
}

# One reaction: control compounds (ctrl_mw) are paired with Compounds (comp_mw)
# whose mass equals control mass + shift, in ONE join. That single result gives
#  - products:           Compounds with at least one control compound as precursor
#  - control precursors: control compounds with at least one detected product
#                        (precursors without a detected product are not flagged)
#  - comp_precursors:    Compounds matching a control precursor's own mass
flag_reaction <- function(comp_mw, ctrl_mw, shift, tol, ppm = FALSE) {
  pr <- mass_shift_pairs(ctrl_mw, comp_mw, shift, tol, ppm)
  is_ctrl_prec <- seq_along(ctrl_mw) %in% pr$a
  same <- mass_shift_pairs(ctrl_mw[is_ctrl_prec], comp_mw, 0, tol, ppm)
  list(is_product = seq_along(comp_mw) %in% pr$b,
       is_ctrl_prec = is_ctrl_prec,
       is_comp_prec = seq_along(comp_mw) %in% same$b)
}

#---------------------------#
# 1. Argument & JSON Parsing #
#---------------------------#
# Read arguments and parse JSON input
# Use trailingOnly so we don't have to know which index holds the script
# vs JSON path vs params (Rscript on Windows shuffles indices based on flags
# like --vanilla/--no-restore, so hard-coded args[6] breaks when those flags
# are present).
args <- commandArgs(trailingOnly = TRUE)
inputFile <- args[1]
#inputFile <- "D:/Metabolomics/CompoundDiscoverer_Scripts/registered_node/node_args.json" # use instead for testing with a local file

# Read JSON
json_content <- readLines(inputFile, warn = FALSE)
json_content <- paste(json_content, collapse = "\n")
json_content <- gsub("\u00A0", "", json_content) # Clean non-breaking spaces
CD_json_in <- fromJSON(json_content, simplify = FALSE)

# Setup Output Directory.
# Default is c:/temp/cd_out (CD sometimes cannot write to its own directories);
# override with the CD_NODE_OUTDIR environment variable. Each workflow gets its
# own subfolder so concurrent runs do not overwrite each other. If the folder
# cannot be created, fall back to the folder holding node_args.json.
outbase <- Sys.getenv("CD_NODE_OUTDIR", unset = "c:/temp/cd_out")
wf_id <- gsub("[^A-Za-z0-9_-]", "_", as.character(CD_json_in$CurrentWorkflowID)[1])
if (is.na(wf_id) || !nzchar(wf_id)) wf_id <- "workflow"
outdir <- file.path(outbase, wf_id)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(outdir)) outdir <- dirname(inputFile)

# Setup Logging
log_file <- file.path(outdir, "script_log.txt")
log_msg <- function(msg) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", timestamp, msg), file = log_file, append = TRUE)
  message(msg)
}

# Clear previous log
if (file.exists(log_file)) file.remove(log_file)
log_msg("Script started.")
log_msg(sprintf("Input file: %s", inputFile))

result_out <- file.path(outdir, "result_out.csv")
cmpdsperfile_out <- file.path(outdir, "CmpdsPerFile_out.csv")
pairs_out <- file.path(outdir, "Pairs_table_out.csv")
pairs_long_out <- file.path(outdir, "Pairs_long_out.csv")


#---------------------------#
# 2. Build Reaction Config  #
#---------------------------#
params <- CD_json_in$NodeParameters

##read node parameters 
tol <- as.numeric(CD_json_in$NodeParameters[["Tolerance"]])
# Optional (default off; absent in workflows saved by earlier versions)
estimate_fp <- isTRUE(as.logical(CD_json_in$NodeParameters[["Estimate False Pairs"]]))
tol_unit <- CD_json_in$NodeParameters[["Tolerance Unit"]]
if (is.null(tol_unit) || !nzchar(trimws(tol_unit))) tol_unit <- "Da"
if (!tolower(trimws(tol_unit)) %in% c("da", "ppm")) {
  log_msg(sprintf("Error: Tolerance Unit must be 'Da' or 'ppm' (got '%s').", tol_unit))
  stop("Invalid Tolerance Unit parameter.")
}
tol_ppm <- tolower(trimws(tol_unit)) == "ppm"
if (length(tol) != 1 || is.na(tol) || tol <= 0) {
  log_msg(sprintf("Error: Tolerance must be a positive number (got '%s').",
                  paste(CD_json_in$NodeParameters[["Tolerance"]], collapse = ",")))
  stop("Invalid Tolerance parameter.")
}

# Construct config table from UI parameters
# Three built-in reaction slots (one, two or three reagent molecules added:
# Product_1x, Product_2x, Product_3x), plus any number of user-defined reactions
# from the "Extra Reactions" parameter. The parameter Names in node.json
# (Thiol Mass / DiThiol Mass / Custom 1) are the JSON keys CD sends and are kept
# unchanged so workflows saved with earlier versions still load.
potential_reactions <- list(
  list(Label = "Product_1x", Mass = as.numeric(CD_json_in$NodeParameters[["Thiol Mass"]])),
  list(Label = "Product_2x", Mass = as.numeric(CD_json_in$NodeParameters[["DiThiol Mass"]])),
  list(Label = "Product_3x", Mass = as.numeric(CD_json_in$NodeParameters[["Custom 1"]]))
)

# Convert to data.table and filter out disabled (Mass = 0) reactions
reaction_config <- rbindlist(potential_reactions)
extra_rxn <- tryCatch(parse_reactions(CD_json_in$NodeParameters[["Extra Reactions"]]),
                      error = function(e) { log_msg(paste("Error:", conditionMessage(e))); stop(e) })
reaction_config <- rbind(reaction_config, extra_rxn)
reaction_config <- reaction_config[Mass != 0 & !is.na(Mass)]
if (anyDuplicated(reaction_config$Label)) {
  log_msg(sprintf("Error: reaction labels must be unique (duplicated: %s).",
                  paste(unique(reaction_config$Label[duplicated(reaction_config$Label)]), collapse = ", ")))
  stop("Duplicated reaction labels.")
}
if (nrow(reaction_config) == 0) {
  log_msg("Warning: all reaction mass shifts are 0/NA; no reactions are active, only an empty 'Pairs' column will be added.")
}

message(sprintf("Running with Tolerance=%s %s", format(tol), if (tol_ppm) "ppm" else "Da"))
message("Active Reactions:")
print(reaction_config)

#---------------------------#
# 3. Data Import            #
#---------------------------#
Compounds <- safe_fread(CD_json_in$Tables[[1]]$DataFile)
CmpdsPerFile <- safe_fread(CD_json_in$Tables[[2]]$DataFile)
InpFile <- safe_fread(CD_json_in$Tables[[3]]$DataFile)

setDT(Compounds)
setDT(CmpdsPerFile)
setDT(InpFile)

# Fail early with a clear message if CD table columns are not as expected
require_cols <- function(dt, cols, tbl) {
  missing_cols <- setdiff(cols, names(dt))
  if (length(missing_cols) > 0) {
    msg <- sprintf("Table '%s' is missing required column(s): %s. Available: %s",
                   tbl, paste(missing_cols, collapse = ", "), paste(names(dt), collapse = ", "))
    log_msg(paste("Error:", msg))
    stop(msg)
  }
}
require_cols(Compounds, c("Compounds ID", "Calc MW"), "Compounds")
require_cols(CmpdsPerFile, c("Compounds per File ID", "Study File ID", "Calc MW"), "Compounds per File")
require_cols(InpFile, c("Study File ID", "Sample Type"), "Input Files")

# Reaction labels become new columns; they must not overwrite existing CD columns
reserved <- c(names(Compounds), names(CmpdsPerFile), "Pairs")
clash <- reaction_config$Label[reaction_config$Label %in% reserved |
                                 paste0("Suspected_precursor_", reaction_config$Label) %in% reserved]
if (length(clash) > 0) {
  msg <- sprintf("Reaction label(s) clash with existing table columns: %s. Choose different labels.", paste(clash, collapse = ", "))
  log_msg(paste("Error:", msg))
  stop(msg)
}

#---------------------------#
# 4. Processing Logic       #
#---------------------------#

# Calculate Expected Masses in CmpdsPerFile
for (i in seq_len(nrow(reaction_config))) {
  rxn <- reaction_config[i]
  col_name <- paste0("Expected_", rxn$Label)
  CmpdsPerFile[, (col_name) := `Calc MW` + rxn$Mass]
}

# Identify Controls
ControlSampleIDs <- InpFile[grepl("Control", `Sample Type`, ignore.case = TRUE), `Study File ID`]
ControlCmpds <- CmpdsPerFile[`Study File ID` %in% ControlSampleIDs]
if (length(ControlSampleIDs) == 0) {
  log_msg("Warning: no input file has 'Control' in its Sample Type; no precursors can be found and all flags will be FALSE.")
} else {
  log_msg(sprintf("Control files: %d (%d compound rows)", length(ControlSampleIDs), nrow(ControlCmpds)))
}

# Loop Reactions for Matching
for (i in seq_len(nrow(reaction_config))) {
  rxn <- reaction_config[i]
  col_is_prod <- rxn$Label
  col_is_prec <- paste0("Suspected_precursor_", rxn$Label)

  fl <- flag_reaction(Compounds$`Calc MW`, ControlCmpds$`Calc MW`, rxn$Mass, tol, tol_ppm)

  Compounds[, (col_is_prod) := fl$is_product]
  Compounds[, (col_is_prec) := fl$is_comp_prec]
  CmpdsPerFile[, (col_is_prec) := `Compounds per File ID` %in%
                 ControlCmpds[fl$is_ctrl_prec, `Compounds per File ID`]]
  log_msg(sprintf("%s (shift %.5f): %d products, %d control precursors",
                  rxn$Label, rxn$Mass, sum(fl$is_product), sum(fl$is_ctrl_prec)))
}

# Optional false-pair estimate (target-decoy); written to false_pair_estimate.csv and the log
if (estimate_fp && nrow(reaction_config) > 0) {
  fp <- rbindlist(lapply(seq_len(nrow(reaction_config)), function(i) {
    rxn <- reaction_config[i]
    d <- decoy_summary(Compounds$`Calc MW`, ControlCmpds$`Calc MW`, rxn$Mass, tol, ppm = tol_ppm)$summary
    d[, reaction := rxn$Label]
    d
  }))
  setcolorder(fp, "reaction")
  safe_write(fp, file.path(outdir, "false_pair_estimate.csv"))
  for (i in seq_len(nrow(fp))) {
    log_msg(sprintf("False-pair estimate %s: %d real products vs %.1f mean (max %d) at decoy shifts -> ~%s expected by chance",
                    fp$reaction[i], fp$real_products[i], fp$decoy_mean[i], fp$decoy_max[i],
                    if (is.na(fp$est_false_fraction[i])) "n/a" else sprintf("%.0f%%", 100 * fp$est_false_fraction[i])))
  }
}

#---------------------------#
# 5. Pairs Logic            #
#---------------------------#
Compounds[, Pairs := ""]
pair_matches_list <- list()

for (i in seq_len(nrow(reaction_config))) {
  rxn <- reaction_config[i]
  col_prod <- rxn$Label
  col_prec <- paste0("Suspected_precursor_", rxn$Label)

  # Skip if cols missing (safety)
  if (!col_prod %in% names(Compounds) || !col_prec %in% names(Compounds)) next

  prec_idx <- which(Compounds[[col_prec]])
  prod_idx <- which(Compounds[[col_prod]])
  if (length(prec_idx) == 0 || length(prod_idx) == 0) next

  # Product = Precursor + Mass
  pr <- mass_shift_pairs(Compounds$`Calc MW`[prec_idx], Compounds$`Calc MW`[prod_idx], rxn$Mass, tol, tol_ppm)
  matches <- data.table(Prod_ID = Compounds$`Compounds ID`[prod_idx[pr$b]],
                        Prec_ID = Compounds$`Compounds ID`[prec_idx[pr$a]])

  matches <- matches[Prod_ID != Prec_ID]
  if (nrow(matches) > 0) {
    matches[, PairLabel := paste0(rxn$Label, "_", 1:.N)]
    pair_matches_list[[rxn$Label]] <- matches
  }
}

if (length(pair_matches_list) > 0) {
  all_pairs <- rbindlist(pair_matches_list)
  stack <- rbind(
    all_pairs[, .(ID = Prec_ID, Label = PairLabel)],
    all_pairs[, .(ID = Prod_ID, Label = PairLabel)]
  )
  labels_per_id <- stack[, .(NewPairs = paste(unique(Label), collapse = ", ")), by = ID]
  # Update-join keeps the original row and column order of Compounds
  Compounds[labels_per_id, Pairs := i.NewPairs, on = .(`Compounds ID` = ID)]
}

#---------------------------#
# 6. Save & Update JSON     #
#---------------------------#
safe_write(Compounds, result_out)
safe_write(CmpdsPerFile, cmpdsperfile_out)

# Construct Response JSON
node_response <- list(
  CurrentWorkflowID = CD_json_in$CurrentWorkflowID,
  ExpectedResponsePath = CD_json_in$ExpectedResponsePath,
  ResultFilePath = CD_json_in$ResultFilePath,
  NodeParameters = CD_json_in$NodeParameters,
  Version = CD_json_in$Version,
  Tables = CD_json_in$Tables
)

# -- Update Compounds (Table 1) --
cd1 <- node_response$Tables[[1]]$ColumnDescriptions
for (i in seq_len(nrow(reaction_config))) {
  rxn <- reaction_config[i]
  # Boolean Product
  cd1 <- insert_col_desc(cd1, list(
    ColumnName = rxn$Label, ID = "", DataType = "Boolean",
    Options = list(PositionAfter = "Calc MW", SpecialCellRenderer = "330D9522-50CC-41B7-9D45-5E5D8F708103")
  ))
  # Boolean Precursor
  cd1 <- insert_col_desc(cd1, list(
    ColumnName = paste0("Suspected_precursor_", rxn$Label), ID = "", DataType = "Boolean",
    Options = list(PositionAfter = "Calc MW", SpecialCellRenderer = "4B8956F1-3A54-423D-8654-60676825230F")
  ))
}
cd1 <- insert_col_desc(cd1, list(ColumnName = "Pairs", ID = "", DataType = "String", Options = list(PositionAfter = "Calc MW")))
node_response$Tables[[1]]$ColumnDescriptions <- cd1
node_response$Tables[[1]]$DataFile <- result_out

# -- Update CmpdsPerFile (Table 2) --
cd2 <- node_response$Tables[[2]]$ColumnDescriptions
for (i in seq_len(nrow(reaction_config))) {
  rxn <- reaction_config[i]
  cd2 <- insert_col_desc(cd2, list(
    ColumnName = paste0("Suspected_precursor_", rxn$Label), ID = "", DataType = "Boolean",
    Options = list(SpecialCellRenderer = "4B8956F1-3A54-423D-8654-60676825230F")
  ))
}
node_response$Tables[[2]]$ColumnDescriptions <- cd2
node_response$Tables[[2]]$DataFile <- cmpdsperfile_out


#---------------------------#
##We remove the tables 3, 4 and 5 to avoid problems when importing the data into the results table.
node_response$Tables <- node_response$Tables[1:2]

# Define 'ExpectedResponsePath' location.
json_out_file <- node_response$ExpectedResponsePath

# Write Response
response_json <- toJSON(node_response, indent = 1)
response_json <- gsub("\\[\\s*\\]", "{}", response_json)
jsonfileconn <- file(json_out_file) # jsonOutFile is the full path of the node_response.json file.  This needs to be in the same folder as node_args.json
writeLines(response_json, jsonfileconn)
close(jsonfileconn)


###save an image in the same directory to check on R
# Only when CD_NODE_DEBUG=1. Uses the node_args.json directory (inputFile) so
# this works regardless of how many flags Rscript was launched with.
if (debug_mode) save.image(file = paste0(dirname(inputFile), "/CD node Rimage.dat"))

message("Node execution complete.")
