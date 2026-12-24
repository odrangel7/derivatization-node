# Creates "Node files/node.local.json" from node.json.template with the paths of THIS machine
# (Rscript.exe of the R that runs this script, and this repository's node script).
# Run from anywhere:  Rscript setup_node.R
# Then register node.local.json in Compound Discoverer as a custom Scripting Node.
args_all <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", args_all, value = TRUE)[1]), mustWork = TRUE))
node_dir <- file.path(here, "Node files")
tmpl <- file.path(node_dir, "node.json.template")
out  <- file.path(node_dir, "node.local.json")

rscript <- normalizePath(file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"), mustWork = TRUE)
repo    <- normalizePath(here, mustWork = TRUE)
esc <- function(x) gsub("\\", "\\\\", x, fixed = TRUE)   # JSON string escaping of backslashes

txt <- paste(readLines(tmpl, warn = FALSE), collapse = "\n")
txt <- gsub("<PATH_TO_Rscript.exe>", esc(rscript), txt, fixed = TRUE)
txt <- gsub("<PATH_TO_REPO>", esc(repo), txt, fixed = TRUE)
if (grepl("<PATH_TO", txt, fixed = TRUE)) stop("Unreplaced placeholder left in template.")

if (requireNamespace("RJSONIO", quietly = TRUE)) invisible(RJSONIO::fromJSON(txt))   # sanity: must parse
if (file.exists(out)) {
  file.copy(out, paste0(out, ".bak"), overwrite = TRUE)
  cat("Existing node.local.json backed up to node.local.json.bak\n")
}
writeLines(txt, out)
cat("Wrote ", out, "\n  Rscript : ", rscript, "\n  Script  : ", file.path(node_dir, "ExpectedCompounds_Node_Paper.R"), "\n", sep = "")
