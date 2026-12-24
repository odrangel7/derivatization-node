# Base-R test suite for the Expected Compounds 2.0 node (no testthat needed).
# Run from the repo root:  Rscript tests/run_tests.R
suppressMessages(library(data.table))
suppressMessages(library(RJSONIO))

here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = TRUE))
script <- normalizePath(file.path(here, "..", "Node files", "ExpectedCompounds_Node_Paper.R"), mustWork = TRUE)

# Load only the function definitions from the node script (the rest is the CD I/O body)
for (e in parse(file = script)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e)
}

n_fail <- 0L
check <- function(desc, cond) {
  ok <- isTRUE(cond)
  if (!ok) n_fail <<- n_fail + 1L
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", desc))
}

# ---- Exact monoisotopic masses (from formulas, independent of the node) -----
el <- c(H = 1.00782503, C = 12, N = 14.003074, O = 15.9949146, S = 31.9720707)
mass <- function(...) { f <- c(...); sum(el[names(f)] * f) }
ME   <- mass(C = 2, H = 6, O = 1, S = 1)            # 2-mercaptoethanol, 78.0139
NAC  <- mass(C = 4, H = 9, N = 1, O = 1, S = 1)     # N-acetylcysteamine, 119.0405
std <- list(
  DON    = mass(C = 15, H = 20, O = 6),
  HEMA   = mass(C = 6,  H = 10, O = 3),
  TEGDMA = mass(C = 14, H = 22, O = 6),
  UDMA   = mass(C = 23, H = 38, N = 2, O = 8),
  BisGMA = mass(C = 29, H = 36, O = 8)
)
n_add <- c(DON = 1, HEMA = 1, TEGDMA = 2, UDMA = 2, BisGMA = 2)  # Michael-addition sites

# ---- Unit tests: mass_shift_pairs / flag_reaction ---------------------------
p <- mass_shift_pairs(a_mw = c(100, 200), b_mw = c(219.0409, 219.0460, 319.0400, 300), shift = 119.04046, tol = 0.005)
check("mass_shift_pairs finds in-tolerance pairs only", identical(as.integer(p$a), c(1L, 2L)) && identical(as.integer(p$b), c(1L, 3L)))
p <- mass_shift_pairs(100, c(100.0050, 100.0051), 0, 0.005)
check("mass_shift_pairs is inclusive at the tolerance edge", 1L %in% p$b)
p <- mass_shift_pairs(c(100, 100.001), c(100.0005), 0, 0.005)
check("mass_shift_pairs returns many-to-many matches", nrow(p) == 2)
check("mass_shift_pairs handles empty input", nrow(mass_shift_pairs(numeric(0), c(1, 2), 1, 0.005)) == 0 &&
                                                nrow(mass_shift_pairs(c(1, 2), numeric(0), 1, 0.005)) == 0)

fl <- flag_reaction(comp_mw = c(100, 119.04046 + 100, 500), ctrl_mw = c(100, 250), shift = 119.04046, tol = 0.005)
check("flag_reaction: product flagged", identical(fl$is_product, c(FALSE, TRUE, FALSE)))
check("flag_reaction: control precursor without product is NOT flagged", identical(fl$is_ctrl_prec, c(TRUE, FALSE)))
check("flag_reaction: Compounds matching the precursor mass flagged", identical(fl$is_comp_prec, c(TRUE, FALSE, FALSE)))

# ---- End-to-end: write CD-style tables + node_args.json, run the node -------
run_node <- function(compounds, cmpdsperfile, inputfiles, tol, shifts, tag, extra = list()) {
  d <- file.path(tempdir(), tag); dir.create(d, showWarnings = FALSE)
  f <- function(n, x) { fn <- file.path(d, n); write.table(x, fn, sep = "\t", row.names = FALSE, quote = TRUE); fn }
  cd <- function(x) lapply(names(x), function(n) list(ColumnName = n, ID = "", DataType = "String", Options = setNames(list(), character(0))))
  args <- list(CurrentWorkflowID = tag, ExpectedResponsePath = file.path(d, "resp.json"), ResultFilePath = "x", Version = 1,
               NodeParameters = list(Tolerance = as.character(tol), `Thiol Mass` = as.character(shifts[1]),
                                     `DiThiol Mass` = as.character(shifts[2]), `Custom 1` = as.character(shifts[3]))[c(1:4)],
               Tables = list(list(TableName = "Compounds", DataFile = f("c.txt", compounds), ColumnDescriptions = cd(compounds)),
                             list(TableName = "CmpdsPerFile", DataFile = f("p.txt", cmpdsperfile), ColumnDescriptions = cd(cmpdsperfile)),
                             list(TableName = "InputFiles", DataFile = f("i.txt", inputfiles), ColumnDescriptions = cd(inputfiles))))
  args$NodeParameters <- c(args$NodeParameters, extra)
  writeLines(toJSON(args), file.path(d, "args.json"))
  Sys.setenv(CD_NODE_OUTDIR = file.path(d, "out"))
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script), shQuote(file.path(d, "args.json"))),
                                  stdout = TRUE, stderr = TRUE))
  res <- file.path(d, "out", tag, "result_out.csv")
  list(ok = file.exists(res) && file.exists(file.path(d, "resp.json")), log = out,
       res = if (file.exists(res)) fread(res) else NULL,
       per_file = if (file.exists(res)) fread(file.path(d, "out", tag, "CmpdsPerFile_out.csv")) else NULL)
}

# Control = underivatized standards + one unrelated compound; Sample = standards + their thiol adducts
build <- function(reagent_mass, control_names = names(std)) {
  comps <- data.table(name = c(names(std), "unrelated"), mw = c(unlist(std), 333.3333))
  for (s in names(std)) for (k in seq_len(n_add[s]))
    comps <- rbind(comps, data.table(name = sprintf("%s+%dx", s, k), mw = std[[s]] + k * reagent_mass))
  comps[, `Compounds ID` := .I]
  Compounds <- comps[, .(`Compounds ID`, `Calc MW` = mw, Name = name)]
  ctrl_rows <- comps[name %in% c(control_names, "unrelated")]
  smp_rows  <- comps[!name %in% "unrelated" | TRUE]
  per_file <- rbind(ctrl_rows[, .(`Study File ID` = 1L, `Compounds ID`, `Calc MW` = mw)],
                    smp_rows[, .(`Study File ID` = 2L, `Compounds ID`, `Calc MW` = mw)])
  per_file[, `Compounds per File ID` := .I]
  list(Compounds = Compounds, CmpdsPerFile = per_file[, .(`Compounds per File ID`, `Study File ID`, `Compounds ID`, `Calc MW`)],
       InputFiles = data.table(`Study File ID` = 1:2, `Sample Type` = c("Control", "Sample"), `File Name` = c("ctrl", "smp")))
}
# Control must not contain the adducts themselves
build_ctrl_clean <- function(reagent_mass) {
  b <- build(reagent_mass)
  keep_ids <- b$Compounds[!grepl("\\+\\dx$", Name), `Compounds ID`]
  b$CmpdsPerFile <- b$CmpdsPerFile[`Study File ID` == 2L | `Compounds ID` %in% keep_ids]
  b$CmpdsPerFile[, `Compounds per File ID` := .I]
  b
}

# 1) Mercaptoethanol adducts of the reviewer's standards, searched with the ME shifts
b <- build_ctrl_clean(ME)
r <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "me_correct")
check("node runs end-to-end (ME data, ME shifts)", r$ok)
if (r$ok) {
  one <- r$res[`Product_1x` == TRUE, Name]; two <- r$res[`Product_2x` == TRUE, Name]
  check("1x products: DON, HEMA, TEGDMA, UDMA, BisGMA each +1 ME",
        setequal(one, c("DON+1x", "HEMA+1x", "TEGDMA+1x", "UDMA+1x", "BisGMA+1x")))
  check("2x products: only the three dimethacrylates +2 ME", setequal(two, c("TEGDMA+2x", "UDMA+2x", "BisGMA+2x")))
  check("precursors are the 5 standards, not the unrelated compound",
        setequal(r$res[Suspected_precursor_Product_1x == TRUE, Name], names(std)))
  check("unrelated compound has no flags and no pairs",
        r$res[Name == "unrelated", !`Product_1x` & !Suspected_precursor_Product_1x & Pairs == ""])
  check("13 compounds carry a pair label (5 precursors + 5 x1 + 3 x2 products)", r$res[Pairs != "", .N] == 13)
  check("per-file precursor flags only on control rows",
        r$per_file[Suspected_precursor_Product_1x == TRUE, all(`Study File ID` == 1L)])
}

# 2) Negative control: same data, wrong reagent (NAC shifts) -> nothing should match
r2 <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(NAC, 2 * NAC, 0), tag = "wrong_reagent")
check("wrong reagent: node runs", r2$ok)
if (r2$ok) check("wrong reagent (NAC shift on ME data): zero products and zero pairs",
                 r2$res[, sum(`Product_1x`) + sum(`Product_2x`)] == 0 && r2$res[Pairs != "", .N] == 0)

# 3) Negative control: control that does not contain the standards -> no precursors
bc <- build_ctrl_clean(ME)
bc$CmpdsPerFile <- bc$CmpdsPerFile[`Study File ID` == 2L | `Compounds ID` == bc$Compounds[Name == "unrelated", `Compounds ID`]]
bc$CmpdsPerFile[, `Compounds per File ID` := .I]
r3 <- run_node(bc$Compounds, bc$CmpdsPerFile, bc$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "wrong_control")
if (r3$ok) check("mismatched control: zero products and zero pairs",
                 r3$res[, sum(`Product_1x`) + sum(`Product_2x`)] == 0 && r3$res[Pairs != "", .N] == 0) else check("mismatched control: node runs", FALSE)

# 4) Bad inputs fail loudly
r4 <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = "abc", shifts = c(ME, 2 * ME, 0), tag = "bad_tol")
check("non-numeric tolerance stops with a clear error", !r4$ok && any(grepl("Tolerance must be a positive number", r4$log)))
bad <- copy(b$Compounds); setnames(bad, "Calc MW", "CalcMW")
r5 <- run_node(bad, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "bad_col")
check("missing required column stops with a clear error", !r5$ok && any(grepl("missing required column", r5$log)))

# ---- Decoy (false-pair) estimate ----------------------------------------------
set.seed(1)
ctrl <- runif(40, 150, 600)
comp <- c(ctrl + 119.04046, runif(300, 100, 900))   # 40 planted products + background
ds <- decoy_summary(comp, ctrl, 119.04046, 0.002)
check("decoy_summary: real products >= planted products", ds$summary$real_products >= 40)
check("decoy_summary: decoy hits are far below real hits", ds$summary$decoy_mean < 0.25 * ds$summary$real_products)
check("decoy_summary: false fraction in [0, 1]", ds$summary$est_false_fraction >= 0 && ds$summary$est_false_fraction <= 1)
check("decoy_summary: no real hits gives NA fraction", is.na(decoy_summary(c(10, 20), c(500), 119.04046, 0.002)$summary$est_false_fraction))
dense <- decoy_summary(seq(100, 900, by = 0.001), c(300, 400), 119.04046, 0.002)   # chance matches everywhere
check("decoy_summary: dense data gives a high false fraction", dense$summary$est_false_fraction > 0.5)

# end-to-end with the option on
b <- build_ctrl_clean(ME)
args_on <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "fp_on", extra = list(`Estimate False Pairs` = "True"))
fpf <- file.path(tempdir(), "fp_on", "out", "fp_on", "false_pair_estimate.csv")
check("false_pair_estimate.csv written when enabled", args_on$ok && file.exists(fpf))
if (file.exists(fpf)) check("standards data: ~0 chance matches", all(fread(fpf)$decoy_mean < 1))
check("false_pair_estimate.csv NOT written by default", !file.exists(file.path(tempdir(), "me_correct", "out", "me_correct", "false_pair_estimate.csv")))

# ---- ppm tolerance and extra reactions --------------------------------------------
pp <- mass_shift_pairs(500, c(500 + 100 + 0.0005, 500 + 100 + 0.002), 100, 2, ppm = TRUE)   # 2 ppm of 600 = 0.0012 Da
check("ppm tolerance: 0.5 mDa inside, 2 mDa outside (2 ppm at m/z 600)", identical(as.integer(pp$b), 1L))
pp2 <- mass_shift_pairs(c(100, 1000), c(200.0015, 1100.0015), 100, 2, ppm = TRUE)          # same offset, scales with mass
check("ppm tolerance scales with mass", identical(as.integer(pp2$b), 2L))
pr <- parse_reactions("Acetyl=42.01056; Methyl = 14.01565 ;")
check("parse_reactions: labels and masses", identical(pr$Label, c("Acetyl", "Methyl")) && isTRUE(all.equal(pr$Mass, c(42.01056, 14.01565))))
check("parse_reactions: empty/NULL gives empty table", nrow(parse_reactions("")) == 0 && nrow(parse_reactions(NULL)) == 0)
check("parse_reactions: malformed entry is rejected", inherits(try(parse_reactions("Acetyl:42"), silent = TRUE), "try-error") &&
                                                       inherits(try(parse_reactions("A=abc"), silent = TRUE), "try-error"))

b <- build_ctrl_clean(ME)
rp <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 20, shifts = c(0, 0, 0), tag = "extra_ppm",
               extra = list(`Tolerance Unit` = "ppm", `Extra Reactions` = sprintf("Thiol_ME=%.5f; Thiol_2ME=%.5f", ME, 2 * ME)))
check("extra reactions + ppm: node runs", rp$ok)
if (rp$ok) {
  check("extra reactions create their own flag columns", all(c("Thiol_ME", "Suspected_precursor_Thiol_ME", "Thiol_2ME") %in% names(rp$res)))
  check("extra reaction finds the same 5 +1 ME products", setequal(rp$res[Thiol_ME == TRUE, Name], c("DON+1x", "HEMA+1x", "TEGDMA+1x", "UDMA+1x", "BisGMA+1x")))
  check("pair labels use the custom label", rp$res[Pairs != "", all(grepl("Thiol_2?ME_", Pairs))])
}
rbad <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "bad_unit", extra = list(`Tolerance Unit` = "mDa"))
check("invalid Tolerance Unit stops with a clear error", !rbad$ok && any(grepl("Tolerance Unit must be", rbad$log)))
rdup <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "dup_label", extra = list(`Extra Reactions` = "Product_1x=50"))
check("duplicate reaction label stops with a clear error", !rdup$ok && any(grepl("labels must be unique", rdup$log)))
rclash <- run_node(b$Compounds, b$CmpdsPerFile, b$InputFiles, tol = 0.002, shifts = c(ME, 2 * ME, 0), tag = "clash_label", extra = list(`Extra Reactions` = "Pairs=50"))
check("reaction label clashing with an existing column stops with a clear error", !rclash$ok && any(grepl("clash with existing", rclash$log)))

cat(sprintf("\n%d failure(s)\n", n_fail))
quit(status = if (n_fail == 0) 0L else 1L)
