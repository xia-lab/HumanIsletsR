# ==============================================================================
# kg_functions/kg_enrichment.R  --  pathway ENRICHMENT (op#5).
# Frames: F12 (disease pathways) - F27 (mechanism) - F4/F7/F14 (enrichment after a set).
#
# ⚠ THIS FUNCTION NEVER COMPUTES A DIFFERENTIAL -- IT CONSUMES ONE THAT ALREADY EXISTS.
# (user ruling 2026-07-20). It is the same pattern the deployed performGSEA follows: that
# function reads dea_results.csv -- the file DonorRegression already wrote -- and refuses
# with "run the regression first" when it is not there. Enrichment is downstream by nature;
# re-fitting a differential inside it duplicates work and can silently disagree with the
# numbers the user was just shown.
#
# TWO SOURCES, resolved by `input`:
#   1. USER FOLDER   kg_assoc.csv     -- a previous kgAssoc SCREEN run (custom cov / subset)
#   2. PRECOMPUTE    omics_outcomes   -- HI_precomputed_v2.sqlite, the default spec
# Neither holds it -> RES-NO-DIFFERENTIAL, and the CALLER runs kgAssoc first. The frames
# already emit A(1) then A(5) as two separate calls, so the chaining belongs to the caller.
#
# ------------------------------------------------------------------------------
# PARAMETERS
# ------------------------------------------------------------------------------
# phenotype     A metadata_sum_norm column (diagnosis, hba1c, donorage, ...).
#               MATCHING KEY ONLY -- nothing is fitted here, so this selects WHICH stored
#               differential to read, it is never a model term.
#
# contrast      ""      -> continuous phenotype
#               "A-B"   -> that group contrast (A vs B)
#               "anova" -> omnibus
#               MATCHING KEY. ⚠ An omnibus carries NO signed effect, so analysisType is
#               forced to "ora" -- there is nothing to rank. (Same rule as before; it is
#               §K's method-by-INPUT, not a preference.)
#
# ref           Reference level. The "A-B" contrast string already carries it, so `ref` is
#               only consulted when `contrast` is not in A-B form. Kept for call
#               compatibility.
#
# omics_layer   rnaseq | nanostring | protein | pbrna_alpha | pbrna_beta
#               | metabolite_hg | metabolite_lg | metabolite_ratio
#               MATCHING KEY, and it also selects the annotation table that supplies the
#               enrichment identifier (see "THE ENRICHMENT KEY" below).
#               ⚠ protein and metabolite resolve to the _combat tables -- per the user
#               ruling (2026-07-20) those are the only correct ones for ALL downstream
#               analysis, not merely for pathways.
#
# library       gene layers:       kegg | reactome | go_bp | go_mf
#               metabolite layers: hsa_kegg  -- THE ONLY ONE (user ruling 2026-07-20; §P says
#                                  the same: metabolite sets are KEGG-only). It loads
#                                  kegg_hsa_met.qs; hsaGem_metabolite.* is NOT reachable.
#               ⚠ ONE LIBRARY PER CALL, TESTED ALONE. §P: every library has its OWN
#               background and its OWN multiple-testing correction and is NEVER pooled --
#               the caller loops over libraries, and the result NAMES which one it is
#               (the Library column below).
#               ⚠ go_cc is deliberately NOT offered: CellularComponent describes where a
#               protein sits, not what it does, and §P excludes it from enrichment.
#
# analysisType  "gsea" -> ranked test; needs a signed effect
#               "ora"  -> over-representation of the significant set against the universe
#               Forced to "ora" for an omnibus contrast.
#
# covariates    MATCHING KEY ONLY -- nothing is adjusted here; the differential was already
#               fitted with whatever covariates it used. "default" means the standard 5
#               minus the tested variable.
#               Used to accept or reject a USER-FOLDER result.
#               ⚠ The PRECOMPUTE cannot be checked this way -- omics_outcomes carries no
#               covariates column -- so on that path the documented default set is trusted,
#               and the output records Source="precompute" so the answer can say so.
#
# fdr           Significance threshold. Used for the reported count and, for ORA, to pick
#               the significant set. It never filters the GSEA input (§K: GSEA needs no
#               significance cutoff, and the whole ranked universe is what it consumes).
#
# features      OPTIONAL. A LIST of features, "|"-separated (user ruling 2026-09-19: "add the feature
#               list input to kgEnrichment"). When given, THE LIST IS THE QUERY SET and the test is
#               ORA: a list carries no single rank, so §K's method-by-INPUT makes it over-representation
#               (the same rule as the omnibus). Each name is matched, case-insensitively, to the layer's
#               own FeatureId or symbol. The UNIVERSE is every feature TESTED for the phenotype(s):
#                 phenotype "a|b"      -> tested for EVERY one of them (a set shared by several
#                                         phenotypes is tested against what all of them measured -- the
#                                         F10 rule for an intersection)
#                 phenotype "a1,a2"    -> the members of ONE phenotype (a concept's children): tested
#                                         for ANY member
#                 phenotype "a:local_a"-> alternative SPELLINGS of one key: the first that holds a
#                                         differential is used
#               `contrast` is one value for all, or "|"-aligned with the phenotypes.
#               Absent/empty -> the function is exactly the single-phenotype call it always was.
#
#               ⚠ WITH AN EMPTY `phenotype` THE BACKGROUND IS THE LIBRARY'S OWN UNIVERSE (user
#               ruling 2026-09-22). There is then no cohort differential to build a universe from --
#               the case of a subject the cohort holds no data on at all -- so the test becomes a
#               statement about PUBLIC KNOWLEDGE and implies no cohort link. On this path the list
#               must already be in the library's key space (entrez), because the only symbol map
#               here is the omics annotation and using it would reimpose the measured background.
#               Fewer than 5 of the given genes in the library universe -> RES-TOO-FEW-GENES.
#               See `.kgEnrichListLibrary`.
#
# input         auto (DEFAULT) | userfolder | precompute
#
#               auto        USER FOLDER FIRST, then the precompute. Rationale: a user who
#                           has just run a custom limma is asking about THEIR result; only
#                           when no matching prior result exists do we fall back to the
#                           default-spec precompute.
#               userfolder  Force the prior result. Typed refusal if it is absent, does not
#                           match the question, or is not a valid universe.
#               precompute  Force the default-spec result.
#
#               ⚠ A USER-FOLDER RESULT MUST BE A FULL-LAYER SCREEN (Method == "limma").
#               A targeted kgAssoc run writes only the named features' rows. Enriching a
#               handful of named genes against a whole library is a meaningless test that
#               still returns confident-looking numbers, so it is refused with
#               RES-NO-UNIVERSE rather than run. (kg_assoc.R applies the same principle from
#               the other side: it always fits the FULL layer and then extracts the named
#               rows, because eBayes borrows its variance prior across features.)
#
# ------------------------------------------------------------------------------
# THE ENRICHMENT KEY -- read from the omics table, not from the differential
# ------------------------------------------------------------------------------
# Neither source carries the identifier a library is keyed on: kg_assoc.csv holds
# Feature/Symbol, and omics_outcomes holds Feature/ID. So the key is looked up from the
# layer's own annotation columns (a light 2-3 column read, no donor matrix):
#     gene layers        -> gene_id   (entrez)     for kegg / reactome / go_bp / go_mf
#     metabolite layers  -> kegg_id                for hsa_kegg
# Verified present on proc_metabolite_combat_* (compound, hmdb_id, kegg_id, gem_id, ...),
# so metabolite enrichment needs NO external id mapping.
#
# RANKING  GSEA ranks by the limma t-statistic (2026-11-27, user: "Yes, apply it", after the comparison of both rankings in
#          knowledge_graph/ingestion/mig_qc/ranking_compare_20261127/; the Omics View switched the same day: t-statistic for every
#          limma layer, the coefficient for single-cell and contaminants). Both stores carry it: the answer's own screen as
#          `Statistic` (kg_assoc.csv), the precompute as `Test_statistic`. A layer whose differential has no t-statistic ranks by
#          Effect, as before. Until 2026-11-27 GSEA ranked by Effect (user ruling 2026-07-20; backup
#          kg_enrichment.R.bak_20261127_1700_pre_tstat_ranking).
#
# Result:  kg_enrichment.csv + a timestamped copy. Returns "RES-OK;<n_sig>".
#          With `features`, four columns say what was tested: Features_given, Features_matched (of
#          those, found in the universe), Query_n and Universe_n (library identifiers). The
#          library-background path adds Background="library" and Source="knowledge_graph", so a
#          reader can never mistake it for a cohort result.
# Refusals: RES-NO-OMICS | RES-NO-LIBRARY | RES-NO-DIFFERENTIAL | RES-NO-UNIVERSE
#         | RES-NO-KEY | RES-NO-ENRICH
#         | RES-NO-FEATURES (with `features`: none of the listed features is in the universe)
#         | RES-TOO-FEW-GENES;<matched>;<given>  (library background: fewer than 5 of the given
#           genes are in the library universe -- too few for the test to mean anything)
# ==============================================================================

.kgEnrichDefaultCovs <- c("donorage", "donorsex", "bodymassindex",
                          "predistributionculturetime")   # purity dropped 2026-09-04 to match the precompute default (4 covariates)

# ⚠ SMALL-SAMPLE LAYERS ARE FITTED WITHOUT THE DEFAULT COVARIATES (2026-10-28, item 27). kgAssoc drops the DEFAULT set for entity
# types whose donor n is too small to spend it (kg_assoc.R `.kgSmallNTypes`: metabolite ~37 donors, contaminants ~31) and writes
# Covariates = "none" for them. The user-folder match expected the 4 default covariates, so every COMPUTED comparison answered
# RES-NO-DIFFERENTIAL on the metabolite layers (MEASURED on live 8001, 10-28: DCD-NDD, MAID-rest, Roche-VitaCyte ... 215 rows
# each, all rejected). The user folder is now matched on what kgAssoc fits for the same request. An explicit covariate list is
# unchanged (kgAssoc honours it on every layer), and so is the precompute check.
.kgEnrichSmallNEntities <- c("metabolite", "contaminant")

# layer key -> precompute Omics_ID + annotation table + id column + entity class.
# ⚠ protein and metabolite are the _combat tables (user ruling 2026-07-20).
#
# ⚠ `omics_id` AND `tbl` ARE TWO DIFFERENT KEYS AND USED TO BE ONE FIELD. `omics_id` is what
# HI_precomputed_v2.omics_outcomes stores in `Omics_ID`; `tbl` is the annotation table to read in
# HI_omics_v2.sqlite. For rnaseq and pbrna they happen to be the same string, which is why the
# single field survived — but for protein the id is `proc_prot_v2` while the table is
# `proc_prot_combat` (the id retrieves the combat table), and every metabolite layer is stored as
# `proc_metabolite_*` while its annotation lives in `proc_metabolite_combat_*`. Using one field for
# both made the precompute lookup miss and the layer answered RES-NO-DIFFERENTIAL for every
# phenotype. MEASURED 2026-08-08 on hba1c: Omics_ID proc_prot_v2 = 7,822 rows, proc_prot_combat = 0.
#
# ⚠ `id` MUST NAME THE COLUMN THAT HOLDS THE PRECOMPUTE'S OWN `ID` VALUES — it is the merge key, and
# a wrong column empties the join and answers RES-NO-KEY. MEASURED on hba1c:
#   protein     ID = "A1CF"                        -> `symbol`   (NOT `id`, which is UniProt Q9NQ94)
#   nanostring  ID = "ABCC8"                       -> `symbol`   (NOT `gene_id`, which is entrez 6833)
#   metabolite  ID = "AGPKZVBTJJNPAG-WHFBIAKZSA-N" -> `inchikey` (NOT `compound`, "Isoleucine")
#   rnaseq      ID = "ENSG00000000003"             -> `accession` (unchanged, already correct)
#   pbrna_*     ID = "A1BG"                        -> `symbol`    (unchanged, already correct)
.kgEnrichLayer <- function(omics_layer){
  switch(tolower(omics_layer),
    "rnaseq"           = list(omics_id="proc_rnaseq",           tbl="proc_rnaseq",                  id="accession", entity="gene"),
    "nanostring"       = list(omics_id="proc_nanostring_merge", tbl="proc_nanostring_merge",        id="symbol",    entity="gene"),
    "protein"          = list(omics_id="proc_prot_v2",          tbl="proc_prot_combat",             id="symbol",    entity="gene"),
    "pbrna_alpha"      = list(omics_id="proc_pbrna_Alpha",      tbl="proc_pbrna_Alpha",             id="symbol",    entity="gene"),
    "pbrna_beta"       = list(omics_id="proc_pbrna_Beta",       tbl="proc_pbrna_Beta",              id="symbol",    entity="gene"),
    # Delta and PP were missing while Alpha and Beta were here, so a delta- or PP-cell question had
    # no layer this endpoint would accept and its enrichment refused -- MEASURED 2026-09-25 on F4:
    # 101 of 1382 records, almost all of them delta/PP. The tables are the SAME SHAPE as Alpha/Beta
    # (symbol, gene_id, ensembl, name) and donor-level, so they need no other handling.
    # NOTE this is PSEUDOBULK (one value per donor), NOT the per-cell single-cell data, which lives
    # in hdf5_V2/sc_<cell>_<glucose>.h5 as feature x CELL and is a different shape entirely -- see
    # `_omics_token` in api/routes/agent.py, which returns None for single-cell on purpose.
    "pbrna_delta"      = list(omics_id="proc_pbrna_Delta",      tbl="proc_pbrna_Delta",             id="symbol",    entity="gene"),
    "pbrna_pp"         = list(omics_id="proc_pbrna_PP",         tbl="proc_pbrna_PP",                id="symbol",    entity="gene"),
    # `screen_id` (2026-10-28, item 27): the column kgAssoc's SCREEN writes in `Feature` for this table (kg_assoc.R
    # `.kgScreenLayer`: `compound`). The layer is keyed on `inchikey`, so a computed differential is translated through the
    # table's own rows (`.kgEnrichFromUserFolder`). The precompute already stores inchikey and is read as before.
    "metabolite_hg"    = list(omics_id="proc_metabolite_HG",    tbl="proc_metabolite_combat_HG",    id="inchikey",  entity="metabolite", screen_id="compound"),
    "metabolite_lg"    = list(omics_id="proc_metabolite_LG",    tbl="proc_metabolite_combat_LG",    id="inchikey",  entity="metabolite", screen_id="compound"),
    "metabolite_ratio" = list(omics_id="proc_metabolite_ratio", tbl="proc_metabolite_combat_ratio", id="inchikey",  entity="metabolite", screen_id="compound"),
    # DNA methylation (2026-10-19): one row per CpG, mapped to genes by the collaborator's CpG map (`.kgMethylEnrich`).
    # Never precomputed (no omics_id); the differential is always this answer's own screen in its user folder.
    "methylation"          = list(omics_id=NA_character_, tbl=NA_character_, id="cpg", entity="gene", methyl=TRUE),
    "methylation_promoter" = list(omics_id=NA_character_, tbl=NA_character_, id="cpg", entity="gene", methyl=TRUE),
    NULL)
}

# ---- DNA METHYLATION PATHWAYS: the website's methylation GSEA, reimplemented here (user 2026-10-19, Q5: "go ahead with
# the pathway") ------------------------------------------------------------------------------------------------------------
# The same statistic as the Omics View (humanislets_statistics.R `.runMethylationGSEA`, = methylGSA methylRRA "GSEA"): each
# gene's CpG p-values -> one Robust Rank Aggregation score (RobustRankAggreg::rhoScores) -> z = qnorm(rho / 2, upper) ->
# preranked fgsea with scoreType "pos". CpG -> gene from the collaborator's map (libraries/methylation_cpg_anno.qs, the
# user's ruled annotation), a CpG feeding EVERY gene it is annotated to. ⚠ UNSIGNED: a high score means the pathway's
# genes carry more strongly changed CpGs, never "lower" or "higher" methylation -- the caller must say so.
.kgMethylEnrich <- function(de, library, fdr.n){
  .kgSetPaths()
  suppressPackageStartupMessages(library(RobustRankAggreg))
  pv <- setNames(suppressWarnings(as.numeric(de$P_value)), as.character(de$FeatureId))
  pv <- pv[!is.na(pv) & pv > 0]
  if(length(pv) < 100) return(NULL)
  f <- paste0(other.tables.path, "libraries/methylation_cpg_anno.qs"); if(!file.exists(f)) return(NULL)
  map <- qs::qread(f)
  mp <- map[map$cpg %in% names(pv) & !is.na(map$entrez), , drop = FALSE]
  if(!nrow(mp)) return(NULL)
  mp$entrez <- as.character(mp$entrez)
  rho <- vapply(split(unname(pv[mp$cpg]), mp$entrez), function(p) RobustRankAggreg::rhoScores(p), numeric(1))
  z <- stats::qnorm(rho / 2, lower.tail = FALSE)
  fin <- is.finite(z); if(!any(fin)) return(NULL)
  z[!fin] <- max(z[fin])
  sym <- setNames(as.character(mp$symbol), mp$entrez); sym <- sym[!duplicated(names(sym))]
  .kgFgsea(z, library, fdr.n, sym = sym, score_type = "pos")
}

# library -> the annotation column it is keyed on, and the entity class it belongs to.
# ⚠ hsa_kegg (file kegg_hsa_met.qs) is the ONLY metabolite library -- user ruling 2026-07-20,
# and §P says the same: metabolite sets are KEGG-only.
.kgEnrichKey <- function(library){
  switch(tolower(library),
    "hsa_kegg" = list(col="kegg_id", entity="metabolite"),
    list(col="gene_id", entity="gene"))     # kegg / reactome / go_bp / go_mf
}

# FeatureId -> (Symbol, Key) from the layer's annotation columns. Reads 2-3 columns of the
# proc_* table -- never the donor matrix.
.kgEnrichAnnot <- function(con, tbl, id_col, key_col){
  have <- try(DBI::dbListFields(con, tbl), silent = TRUE)
  if(inherits(have, "try-error")) return(NULL)
  if(!(id_col %in% have) || !(key_col %in% have)) return(NULL)
  cols <- unique(c(id_col, key_col, if("symbol" %in% have) "symbol"))
  q <- sprintf('SELECT %s FROM %s', paste(sprintf('"%s"', cols), collapse = ", "), tbl)
  a <- try(DBI::dbGetQuery(con, q), silent = TRUE)
  if(inherits(a, "try-error") || nrow(a) == 0) return(NULL)
  data.frame(FeatureId = as.character(a[[id_col]]),
             Key       = as.character(a[[key_col]]),
             Symbol    = if("symbol" %in% names(a)) as.character(a$symbol) else as.character(a[[id_col]]),
             stringsAsFactors = FALSE)
}

# are two covariate specifications the same SET? (order and spacing are irrelevant)
.kgCovSetEq <- function(written, expected){
  w <- trimws(strsplit(ifelse(is.na(written) | written == "", "none", written), "[,;]")[[1]])
  w <- sort(unique(tolower(w[nzchar(w)])))
  e <- sort(unique(tolower(expected[nzchar(expected)])))
  if(length(e) == 0) e <- "none"
  if(length(w) == 0) w <- "none"
  identical(w, e)
}

# the archive file's name must fit the file system (found 2026-09-26). The name carries every
# phenotype key used, and a concept with many children (Calcium entry: 9, first second phase: 13)
# made names of 297-301 characters; Mac and Linux refuse a file name over 255 bytes, so write.csv
# failed with "cannot open the connection" AFTER the enrichment had run. Only a name that would not
# fit is cut; every name that fits is unchanged. Nothing reads the archive by name (the contract is
# kg_enrichment.csv), and the tail keeps library + timestamp so runs stay apart.
.kgFitName <- function(stem, tail){
  room <- 255L - nchar(tail, type = "bytes")
  if(nchar(stem, type = "bytes") > room) stem <- substr(stem, 1L, room)
  paste0(stem, tail)
}

# ---- source 1: the USER FOLDER (a previous kgAssoc SCREEN run) ----------------
# Returns data.frame(FeatureId, Effect, P_value, Adjusted_p_value) or a refusal string.
.kgEnrichFromUserFolder <- function(phenotype, layer_key, contrast, cov_expected){
  f <- "kg_assoc.csv"
  if(!file.exists(f)) return(NULL)
  d <- try(utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE), silent = TRUE)
  if(inherits(d, "try-error") || nrow(d) == 0) return(NULL)
  need <- c("Feature", "Layer", "Phenotype", "Effect", "P_value", "Method", "Comparison")
  if(!all(need %in% names(d))) return(NULL)

  # match the QUESTION first -- this is what stops a stale result from an earlier,
  # different question in the same folder being enriched by accident.
  d <- d[.kgNorm(d$Phenotype) == .kgNorm(phenotype), , drop = FALSE]
  if(nrow(d) == 0) return(NULL)
  d <- d[.kgNorm(d$Layer) == .kgNorm(layer_key), , drop = FALSE]
  if(nrow(d) == 0) return(NULL)
  want.cmp <- if(!nzchar(contrast)) "continuous" else contrast
  d <- d[.kgNorm(d$Comparison) == .kgNorm(want.cmp), , drop = FALSE]
  if(nrow(d) == 0) return(NULL)
  if("Covariates" %in% names(d)){
    d <- d[vapply(d$Covariates, .kgCovSetEq, logical(1), expected = cov_expected), , drop = FALSE]
    if(nrow(d) == 0) return(NULL)
  }

  # ⚠ it must be a FULL-LAYER SCREEN. A targeted lm result is not a universe.
  if(!any(.kgNorm(d$Method) == "limma")) return("RES-NO-UNIVERSE")
  d <- d[.kgNorm(d$Method) == "limma", , drop = FALSE]

  adj <- if("Adjusted_p_value" %in% names(d)) d$Adjusted_p_value
         else if("P_family" %in% names(d))    d$P_family
         else rep(NA_real_, nrow(d))
  # ⚠ HAND BACK THE ID THIS LAYER'S ENRICHMENT IS KEYED ON (user ruling 2026-09-21: "protein's key
  # is gene symbol"). The screen writes the omics table's own row id in `Feature` -- UniProt for
  # protein, entrez for nanostring -- and the gene symbol beside it in `Symbol`. protein/nanostring/
  # pbrna_* are keyed on `symbol` in `.kgEnrichLayer`, so those layers take the symbol; rnaseq
  # (accession) and the metabolite layers (inchikey) are already spelled the way they are keyed and
  # are read exactly as before.
  ids <- as.character(d$Feature)
  if(identical(.kgEnrichLayer(layer_key)$id, "symbol") && "Symbol" %in% names(d)){
    sym <- as.character(d$Symbol)
    keep <- !is.na(sym) & nzchar(sym) & sym != "NA"
    ids[keep] <- sym[keep]
  }
  # ⚠ THE SCREEN'S ID -> THE LAYER'S KEY (2026-10-28, item 27). A metabolite screen writes `compound` (the table's row id), the
  # layer is keyed on `inchikey`: each compound is translated through the SAME table's row (by id, never by matching names
  # across sources). An id that is already a key is kept; one with no key is dropped (it could not be enriched anyway).
  lk <- .kgEnrichLayer(layer_key)
  if(!is.null(lk$screen_id) && !identical(lk$screen_id, lk$id)){
    .kgSetPaths()
    con <- try(DBI::dbConnect(RSQLite::SQLite(), paste0(sqlite.path, "HI_omics_v2.sqlite"), flags = RSQLite::SQLITE_RO),
               silent = TRUE)
    if(inherits(con, "try-error")) return(NULL)
    mp <- try(DBI::dbGetQuery(con, sprintf('SELECT "%s" AS s, "%s" AS k FROM "%s"', lk$screen_id, lk$id, lk$tbl)), silent = TRUE)
    try(DBI::dbDisconnect(con), silent = TRUE)
    if(inherits(mp, "try-error") || is.null(mp) || nrow(mp) == 0) return(NULL)
    mp <- mp[!is.na(mp$k) & nzchar(mp$k) & mp$k != "NA" & !duplicated(mp$s), , drop = FALSE]
    to.key <- stats::setNames(as.character(mp$k), as.character(mp$s))
    ids <- ifelse(ids %in% mp$k, ids, unname(to.key[ids]))
  }
  out <- data.frame(FeatureId = ids,
             Effect    = suppressWarnings(as.numeric(d$Effect)),
             # the screen's limma t-statistic (kg_assoc.R writes it as `Statistic`), the GSEA ranking since 2026-11-27
             T_statistic = if("Statistic" %in% names(d)) suppressWarnings(as.numeric(d$Statistic)) else NA_real_,
             P_value   = suppressWarnings(as.numeric(d$P_value)),
             Adjusted_p_value = suppressWarnings(as.numeric(adj)),
             stringsAsFactors = FALSE)
  out <- out[!is.na(out$FeatureId) & nzchar(out$FeatureId), , drop = FALSE]
  if(nrow(out) == 0) return(NULL)
  out
}

# ---- source 2: the PRECOMPUTE (omics_outcomes) --------------------------------
# Anchored on Metadata_ID_col (index ix_meta) -- an indexed range scan, never a table scan.
.kgEnrichFromPrecompute <- function(phenotype, omics_id, contrast){
  .kgSetPaths()
  db <- paste0(sqlite.path, "HI_precomputed_v2.sqlite")
  if(!file.exists(db)) return(NULL)
  con <- try(DBI::dbConnect(RSQLite::SQLite(), db), silent = TRUE)
  if(inherits(con, "try-error")) return(NULL)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
  # sqlite stores '' for a continuous contrast (neo4j uses 'NA' -- the two stores encode
  # this differently, so normalise here rather than at the caller).
  ct <- if(identical(contrast, "anova")) "anova" else contrast
  q  <- paste('SELECT ID AS FeatureId, Coefficient AS Effect, Test_statistic AS T_statistic,',   # t: the GSEA ranking since 2026-11-27
              'P__value AS P_value, Adjusted_p__value AS Adjusted_p_value',
              'FROM omics_outcomes',
              'WHERE Metadata_ID_col = ? AND Omics_ID = ? AND COALESCE(Contrast, "") = ?')
  d <- try(DBI::dbGetQuery(con, q, params = list(phenotype, omics_id, ct)), silent = TRUE)
  if(inherits(d, "try-error") || nrow(d) == 0) return(NULL)
  d$FeatureId <- as.character(d$FeatureId)
  d
}

# ---- the differential for ONE phenotype key, from the source `input` names ---------------------
# Returns list(de, src), a refusal string (RES-NO-UNIVERSE), or NULL when neither source holds it.
# ⚠ ONE RULE FOR BOTH PATHS: the single-phenotype call and the feature-list call read a phenotype's
# differential through this function -- the body is the one `.kgEnrichmentImpl` always ran, moved here.
.kgEnrichDE <- function(phenotype, contrast, omics_layer, lp, covariates, input){
  # the covariate SET this question implies (matching key only -- nothing is fitted here)
  cov.expected <- if(covariates %in% c("none", "NA", "")) character(0)
                  else if(identical(covariates, "default")) .kgEnrichDefaultCovs[.kgEnrichDefaultCovs != phenotype]
                  else { cv <- trimws(strsplit(covariates, "[,;]")[[1]]); cv[nzchar(cv) & cv != phenotype] }

  # ---- get the differential; NEVER compute one ----
  de <- NULL; src <- NA_character_
  if(input %in% c("auto", "userfolder")){
    # a small-sample layer asked for "default" holds what kgAssoc fitted for it: no covariates (`.kgEnrichSmallNEntities`)
    cov.uf <- if(identical(covariates, "default") && isTRUE(lp$entity %in% .kgEnrichSmallNEntities)) character(0)
              else cov.expected
    uf <- .kgEnrichFromUserFolder(phenotype, omics_layer, contrast, cov.uf)
    if(is.character(uf)) return(uf)                 # RES-NO-UNIVERSE
    if(!is.null(uf)){ de <- uf; src <- "userfolder" }
  }
  if(is.null(de) && input %in% c("auto", "precompute")){
    # ⚠ THE PRECOMPUTE IS ONLY VALID FOR THE DEFAULT COVARIATE SET.
    # It is fitted with the standard covariates (minus the tested variable). Serving it for a
    # question that asked for a CUSTOM set -- or for none -- would answer with numbers adjusted
    # differently from what was requested, and nothing downstream could tell: the enrichment
    # would look complete and be wrong. So a custom set falls through to RES-NO-DIFFERENTIAL and
    # the CALLER runs kgAssoc with those covariates first. This holds even when `precompute` was
    # forced, because a covariate mismatch is a correctness problem, not a preference.
    cov.is.default <- .kgCovSetEq(paste(cov.expected, collapse = ","),
                                  .kgEnrichDefaultCovs[.kgEnrichDefaultCovs != phenotype])
    if(cov.is.default){
      pc <- .kgEnrichFromPrecompute(phenotype, lp$omics_id, contrast)
      if(!is.null(pc)){ de <- pc; src <- "precompute" }
    }
  }
  if(is.null(de) || nrow(de) == 0) return(NULL)
  list(de = de, src = src)
}

# ---- ORA of a GIVEN list against the LIBRARY'S OWN universe (user ruling 2026-09-22) ---------------
# REACHED WHEN `features` IS GIVEN AND `phenotype` IS EMPTY -- there is no cohort differential to
# form a universe from, because the cohort holds no data on the subject at all. The background is
# then the library's own gene universe, and the result is a statement about PUBLIC KNOWLEDGE that
# implies no cohort link.
#
# ⚠ WHY NOT THE MEASURED UNIVERSE. The background in an ORA is the set a gene COULD have been drawn
# from, and these genes were drawn by literature curation over all human genes -- not by anything we
# measured. Using the measured set would quietly reimport the cohort into an answer that has no
# cohort basis, and would read as "of the genes we measure...", as if our data had been consulted
# about this disease. MEASURED 2026-09-22 over the 9 diseases that carry KG genes: 157 genes given,
# 102 survive the measured background and 117 survive KEGG's -- pancreatitis alone goes 23 -> 40,
# the difference being exocrine enzyme genes that islet RNA-seq does not carry.
#
# ⚠ THE LIST MUST ALREADY BE IN THE LIBRARY'S KEY SPACE (entrez for the gene libraries). The only
# symbol -> entrez map on this machine is the omics annotation, which covers MEASURED features only,
# so translating here would silently reimpose the measured background on the very test that exists
# not to use it. The caller resolves the ids -- the graph carries `entrez_id` on every Gene node
# (VERIFIED 2026-09-22: 149 of 149 distinct KG disease genes have one).
#
# ⚠ THE OVERLAP IS COMPUTED HERE, AS PART OF THE TEST, NEVER UPSTREAM (user ruling 2026-09-22: "the
# overlap is test when doing the analysis, not you precompute anything"). A caller that pre-filtered
# its own list could not report `Features_given` honestly, and the floor below would then be applied
# to a number that had already been trimmed.
.kgEnrichMinOverlap <- 5   # user ruling 2026-09-22: "don't run it under 5 genes"

.kgEnrichListLibrary <- function(feats, library, fdr.n){
  lib <- .kgLoadLibrary(library); if(is.null(lib)) return("RES-NO-LIBRARY")
  uni <- unique(as.character(unlist(lib$sets)))
  if(!length(uni)) return("RES-NO-UNIVERSE")
  given <- unique(as.character(feats))
  qa <- given[given %in% uni]
  if(!length(qa)) return("RES-NO-FEATURES")
  # too few to mean anything: ORA on a handful returns confident-looking numbers from noise, so it
  # is REFUSED with its own code carrying both counts, never run and then explained away.
  if(length(qa) < .kgEnrichMinOverlap)
    return(paste0("RES-TOO-FEW-GENES;", length(qa), ";", length(given)))

  er <- .kgOra(qa, uni, library, fdr.n)
  if(is.null(er) || nrow(er) == 0) return("RES-NO-ENRICH")
  er$Library    <- library
  er$Source     <- "knowledge_graph"      # NOT a cohort result -- the answer must be able to say so
  er$Background <- "library"
  er$Features_given   <- length(given)
  er$Features_matched <- length(qa)
  er$Query_n    <- length(qa)
  er$Universe_n <- length(uni)
  er <- er[order(er$Adjusted_p_value), , drop = FALSE]
  n.sig <- sum(er$Adjusted_p_value < fdr.n, na.rm = TRUE)

  ts <- format(Sys.time(), "%Y%m%d_%H%M%S"); safe <- function(s) gsub("[^A-Za-z0-9]", "_", s)
  utils::write.csv(er, paste0("kg_enrichment_kglist_", safe(library), "_", ts, ".csv"),
                   row.names = FALSE)
  utils::write.csv(er, "kg_enrichment.csv", row.names = FALSE)
  paste0("RES-OK;", n.sig)
}

# ---- GSEA of a GIVEN RANKING against the library (2026-11-18, user: "R change: GSEA ranked") -----------------------------------------
# `features` = "key:SYMBOL:score|key:SYMBOL:score|..." (key = the library's identifier, entrez for the gene libraries; SYMBOL = the name,
# for a readable leading edge), with NO phenotype: one gene's co-expression ranking ("which pathways correlate with TOLLIP?" - every gene
# ranked by its correlation with it across donors). The usual method for that question; an ORA on every gene past a p cut-off loses the
# direction and the strength. The test is the shared `.kgFgsea` (seed 42, the Omics View's set sizes, one worker), so it agrees with
# every other GSEA here. One score per key (the largest |score|). Fewer than 10 ranked keys -> `.kgFgsea` returns nothing -> RES-NO-ENRICH.
.kgEnrichRankedLibrary <- function(feats, library, fdr.n, only = NULL){
  # "key:SYMBOL:score" or "key:score": first part = key, last = score, anything between = the symbol
  kv  <- strsplit(as.character(feats), ":", fixed = TRUE)
  key <- trimws(vapply(kv, function(x) if(length(x) >= 1) x[1] else "", character(1)))
  sc  <- suppressWarnings(as.numeric(vapply(kv, function(x) if(length(x) >= 2) x[length(x)] else NA_character_, character(1))))
  sy  <- trimws(vapply(kv, function(x) if(length(x) >= 3) paste(x[2:(length(x) - 1)], collapse = ":") else x[1], character(1)))
  ok  <- nzchar(key) & !is.na(sc) & is.finite(sc)
  key <- key[ok]; sc <- sc[ok]; sy <- sy[ok]
  if(!length(key)) return("RES-NO-FEATURES")
  o <- order(-abs(sc)); key <- key[o]; sc <- sc[o]; sy <- sy[o]
  d <- !duplicated(key); key <- key[d]; sc <- sc[d]; sy <- sy[d]
  er <- .kgFgsea(setNames(sc, key), library, fdr.n, sym = setNames(sy, key), only = only)
  if(is.null(er) || nrow(er) == 0) return("RES-NO-ENRICH")
  er$Library    <- library
  er$Source     <- "ranked_list"          # the caller's own ranking (one gene's correlations across our donors)
  er$Background <- "ranked list"
  er$Features_given  <- length(feats)
  er$Features_ranked <- length(key)
  er <- er[order(er$Adjusted_p_value), , drop = FALSE]
  n.sig <- sum(er$Adjusted_p_value < fdr.n, na.rm = TRUE)
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S"); safe <- function(s) gsub("[^A-Za-z0-9]", "_", s)
  utils::write.csv(er, paste0("kg_enrichment_ranked_", safe(library), "_", ts, ".csv"), row.names = FALSE)
  utils::write.csv(er, "kg_enrichment.csv", row.names = FALSE)
  paste0("RES-OK;", n.sig)
}

# ---- ORA of a GIVEN feature list (user ruling 2026-09-19) -------------------------------------------
# See `features` in the header. The universe is formed from the phenotypes' own differentials (never
# a whole library), so a list is tested only against features that were actually measured and tested.
.kgEnrichFeatureList <- function(feats, phenotype, contrast, omics_layer, lp, kp, library,
                                 covariates, input, fdr.n){
  groups <- trimws(strsplit(as.character(phenotype), "|", fixed = TRUE)[[1]])
  groups <- groups[nzchar(groups)]
  if(!length(groups)) return("RES-NO-DIFFERENTIAL")
  cts <- if(grepl("|", contrast, fixed = TRUE)) trimws(strsplit(contrast, "|", fixed = TRUE)[[1]]) else NULL
  uni <- NULL; srcs <- character(0); used <- character(0)
  for(i in seq_along(groups)){
    ct.i <- if(!is.null(cts) && length(cts) == length(groups)) cts[i] else contrast
    members <- trimws(strsplit(groups[i], ",", fixed = TRUE)[[1]]); members <- members[nzchar(members)]
    ids.i <- character(0); src.i <- character(0); key.i <- character(0)
    for(m in members){
      for(alt in trimws(strsplit(m, ":", fixed = TRUE)[[1]])){
        if(!nzchar(alt)) next
        got <- .kgEnrichDE(alt, ct.i, omics_layer, lp, covariates, input)
        if(is.character(got)) return(got)
        if(!is.null(got)){
          ids.i <- union(ids.i, as.character(got$de$FeatureId))
          src.i <- c(src.i, got$src); key.i <- c(key.i, alt)
          break                                   # the first spelling that holds a differential
        }
      }
    }
    # a named phenotype with no differential: the shared universe cannot be formed
    if(!length(ids.i)) return("RES-NO-DIFFERENTIAL")
    uni  <- if(is.null(uni)) ids.i else intersect(uni, ids.i)
    srcs <- c(srcs, paste(unique(src.i), collapse = ","))
    used <- c(used, paste(key.i, collapse = ","))
  }

  con <- dbConnect(SQLite(), paste0(sqlite.path, "HI_omics_v2.sqlite"))
  ann <- .kgEnrichAnnot(con, lp$tbl, lp$id, kp$col)
  dbDisconnect(con)
  if(is.null(ann)) return("RES-NO-KEY")
  ua <- ann[ann$FeatureId %in% uni & !is.na(ann$Key) & ann$Key != "" & ann$Key != "NA", , drop = FALSE]
  if(nrow(ua) == 0) return("RES-NO-KEY")
  fk <- unique(tolower(feats))
  hit <- tolower(ua$FeatureId) %in% fk | tolower(ua$Symbol) %in% fk | tolower(ua$Key) %in% fk
  qa <- ua[hit, , drop = FALSE]
  if(nrow(qa) == 0) return("RES-NO-FEATURES")

  er <- .kgOra(qa$Key, ua$Key, library, fdr.n)
  if(is.null(er) || nrow(er) == 0) return("RES-NO-ENRICH")
  er$Library <- library
  er$Source  <- paste(srcs, collapse = "|")
  er$Features_given   <- length(fk)
  er$Features_matched <- sum(fk %in% unique(c(tolower(ua$FeatureId), tolower(ua$Symbol), tolower(ua$Key))))
  er$Query_n    <- length(unique(qa$Key))
  er$Universe_n <- length(unique(ua$Key))
  er <- er[order(er$Adjusted_p_value), , drop = FALSE]
  n.sig <- sum(er$Adjusted_p_value < fdr.n, na.rm = TRUE)

  ts <- format(Sys.time(), "%Y%m%d_%H%M%S"); safe <- function(s) gsub("[^A-Za-z0-9]", "_", s)
  utils::write.csv(er, .kgFitName(paste0("kg_enrichment_", safe(paste(used, collapse = "_"))),
                                  paste0("_list_", safe(library), "_", ts, ".csv")), row.names = FALSE)
  utils::write.csv(er, "kg_enrichment.csv", row.names = FALSE)
  paste0("RES-OK;", n.sig)
}

.kgEnrichmentImpl <- function(phenotype, contrast = "", ref = "",
                         omics_layer = "rnaseq", library = "kegg",
                         analysisType = "gsea", covariates = "default",
                         fdr = "0.05", input = "auto", mode = "tool", features = "", sets = ""){
  library(RSQLite); library(DBI)
  .kgSetPaths()
  fdr.n <- suppressWarnings(as.numeric(fdr)); if(is.na(fdr.n)) fdr.n <- 0.05
  input <- tolower(trimws(ifelse(is.null(input) || !nzchar(input), "auto", input)))

  lp <- .kgEnrichLayer(omics_layer); if(is.null(lp)) return("RES-NO-OMICS")
  kp <- .kgEnrichKey(library)

  # a gene library on a metabolite layer (or the reverse) can only produce nonsense
  if(!identical(kp$entity, lp$entity)) return("RES-NO-LIBRARY")

  # normalise the contrast the same way the stored results do
  # !! THE OMNIBUS IS DETECTED CASE-INSENSITIVELY, because the store spells it 'ANOVA'.
  # MEASURED 2026-09-09 on HI_precomputed_v2.omics_outcomes, Metadata_ID_col='diagnosis_computed',
  # Omics_ID='proc_rnaseq':  Contrast='ANOVA' -> 16,716 rows ;  Contrast='anova' -> 0 rows.
  # So the literal comparisons below could never both hold: passing 'anova' selected ORA correctly
  # and then found NOTHING (RES-NO-DIFFERENTIAL), while passing the stored 'ANOVA' found the rows
  # and left analysisType at 'gsea' -- running a RANKED test on an omnibus, which is exactly what
  # the next comment forbids. Verified live: F7 "what changes with Multi-omics cluster" reached
  # final_cluster/ANOVA and ran as GSEA.
  # !! THE LOOKUP STILL USES THE CALLER'S OWN SPELLING. `.kgEnrichFromPrecompute` matches
  # COALESCE(Contrast,'') EXACTLY, and the caller copies the contrast verbatim off the retrieved
  # differential's own rows, so nothing here re-spells a stored value.
  anova.q <- identical(tolower(trimws(contrast)), "anova")
  if(nzchar(contrast) && !anova.q){
    pp <- trimws(strsplit(contrast, "-", fixed = TRUE)[[1]])
    if(length(pp) != 2 && nzchar(ref)) contrast <- paste0(contrast, "-", ref)
  }
  # an omnibus has no signed effect -- nothing to rank, so ORA is the only valid test
  if(anova.q) analysisType <- "ora"

  # ---- a GIVEN feature list: ORA against the phenotypes' tested universe (see `features`) ----
  feats <- if(is.null(features) || is.na(features)) character(0)
           else trimws(strsplit(as.character(features), "|", fixed = TRUE)[[1]])
  feats <- feats[nzchar(feats)]
  if(length(feats)){
    # ⚠ NO PHENOTYPE MEANS NO COHORT UNIVERSE, AND THAT IS A DIFFERENT TEST -- not a failure.
    # See `.kgEnrichListLibrary`. This combination could only ever return RES-NO-DIFFERENTIAL
    # before (the first line of `.kgEnrichFeatureList`), so nothing that works today moves.
    if(!nzchar(trimws(ifelse(is.null(phenotype) || is.na(phenotype), "", as.character(phenotype))))){
      # ⚠ A RANKED LIST ("key:SYMBOL:score" on every entry: three parts, the last a number) IS A GSEA, not an ORA (2026-11-18,
      # `.kgEnrichRankedLibrary`). ":" because the servlet allows only [a-zA-Z0-9.-_ ()+/:|,[]] in `features` (KgEnrichment.java
      # isValidPermissive). Three parts, so a plain list of ids such as "GO:0006915" or "CHEBI:15377" never reads as ranked.
      # `sets` (2026-11-21): "|"-separated set ids -> the ranked GSEA on those sets only (a pathway-topic question's GO ids)
      .only <- trimws(strsplit(as.character(if(is.null(sets) || is.na(sets)) "" else sets), "|", fixed = TRUE)[[1]]); .only <- .only[nzchar(.only)]
      if(all(grepl("^[^:|]+:[^:|]+:[-+]?[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$", feats))) return(.kgEnrichRankedLibrary(feats, library, fdr.n, only = .only))
      return(.kgEnrichListLibrary(feats, library, fdr.n))
    }
    return(.kgEnrichFeatureList(feats, phenotype, contrast, omics_layer, lp, kp, library,
                                covariates, input, fdr.n))
  }

  # ---- get the differential; NEVER compute one (the rule lives in `.kgEnrichDE`) ----
  got <- .kgEnrichDE(phenotype, contrast, omics_layer, lp, covariates, input)
  if(is.character(got)) return(got)                # RES-NO-UNIVERSE
  if(is.null(got)) return("RES-NO-DIFFERENTIAL")
  de <- got$de; src <- got$src

  # DNA methylation: CpGs reach genes through the collaborator's CpG map, not a proc_* annotation (`.kgMethylEnrich`).
  # An omnibus (ORA) on CpGs is not built.
  if(isTRUE(lp$methyl)){
    if(tolower(analysisType) == "ora") return("RES-NO-ENRICH")
    er <- .kgMethylEnrich(de, library, fdr.n)
  } else {

  # ---- attach the library's identifier from the layer's annotation columns ----
  con <- dbConnect(SQLite(), paste0(sqlite.path, "HI_omics_v2.sqlite"))
  ann <- .kgEnrichAnnot(con, lp$tbl, lp$id, kp$col)
  dbDisconnect(con)
  if(is.null(ann)) return("RES-NO-KEY")

  de <- merge(de, ann, by = "FeatureId", all.x = TRUE)
  de <- de[!is.na(de$Key) & de$Key != "" & de$Key != "NA", , drop = FALSE]
  if(nrow(de) == 0) return("RES-NO-KEY")

  # ---- enrichment ----
  if(tolower(analysisType) == "ora"){
    sig <- de$Key[!is.na(de$Adjusted_p_value) & de$Adjusted_p_value < fdr.n]
    er  <- .kgOra(sig, de$Key, library, fdr.n)
  } else {
    # ⚠ RANKED BY THE LIMMA t-STATISTIC (2026-11-27, see RANKING in the header): a differential without one (no column, or
    # no finite value) ranks by Effect, as before
    use.t <- "T_statistic" %in% names(de) && any(is.finite(suppressWarnings(as.numeric(de$T_statistic))))
    de$.rank <- if(use.t) suppressWarnings(as.numeric(de$T_statistic)) else de$Effect
    d2 <- de[is.finite(de$.rank), , drop = FALSE]
    # one row per identifier, keeping the largest |ranking value|
    d2 <- d2[order(-abs(d2$.rank)), , drop = FALSE]
    d2 <- d2[!duplicated(d2$Key), , drop = FALSE]
    ranks <- setNames(as.numeric(d2$.rank), d2$Key)
    # the Key -> Symbol map the annotation join already produced, so the leading edge comes back
    # as gene symbols rather than the library's internal ids
    .sym <- setNames(as.character(d2$Symbol), as.character(d2$Key))
    er <- .kgFgsea(ranks, library, fdr.n, sym = .sym)
  }
  }   # (the non-methylation path)
  if(is.null(er) || nrow(er) == 0) return("RES-NO-ENRICH")

  # §P: the result must NAME its library, and it carries where the differential came from
  er$Library <- library
  er$Source  <- src
  er <- er[order(er$Adjusted_p_value), , drop = FALSE]
  n.sig <- sum(er$Adjusted_p_value < fdr.n, na.rm = TRUE)

  ts <- format(Sys.time(), "%Y%m%d_%H%M%S"); safe <- function(s) gsub("[^A-Za-z0-9]", "_", s)
  utils::write.csv(er, .kgFitName(paste0("kg_enrichment_", safe(phenotype)),
                                  paste0("_", safe(library), "_", ts, ".csv")), row.names = FALSE)
  utils::write.csv(er, "kg_enrichment.csv", row.names = FALSE)
  paste0("RES-OK;", n.sig)
}

# ---- crash guard (.kgGuard, kg_common.R) -------------------------------------
# The servlet calls the PUBLIC name; the body now lives in the .*Impl above. A thrown
# R error comes back as "RES-ERR;<fn>;<message>" instead of a null -> empty HTTP body.
# Every RES-OK / RES-NO* / RES-TOO-* RETURN passes through untouched: tryCatch sees
# conditions, not return values, so "no data" and "crashed" stay distinct answers.
kgEnrichment <- function(...) .kgGuard("kgEnrichment", .kgEnrichmentImpl, ...)
