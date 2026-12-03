# ==============================================================================
# kg_functions/kg_layercorr.R  --  kgLayerCorr: are two omics LAYERS correlated across donors?
# ------------------------------------------------------------------------------
# 2026-11-21 (user: "the question is two layer if they correlated, so how we answer this?" -> "what is the most common way? ... any
# types of layer correlation, if flux will have any difference, then we do some difference for it" -> the plan -> "Yes, draft it").
# One call answers ONE layer pair, in two levels:
#   LEVEL 1 (every pair) - do the two layers vary together across the donors measured in both?
#     * the modified RV coefficient (RV2, Smilde et al. 2009: the RV of the donor x donor similarity matrices with their diagonals
#       removed - the plain RV runs high when features far outnumber donors), with a P value from donor permutations
#     * the top principal components of each layer (% of that layer's variation) and their correlation grid (BH over the grid)
#   LEVEL 2 - which features agree, by how the two layers' features map:
#     * "same"   the same feature in both (gene layers by symbol; metabolomics / contaminant / flux layers by their own id):
#                each feature against itself
#     * "mapped" flux reaction <-> its own genes (the flux table's Human-GEM gene rule, `genes`; "or" / "and" each gene)
#     * "none"   no feature map (e.g. contaminants vs genes): the features that weigh most on the best-linked component pair,
#                each against each
#     "same" and "mapped" carry a RANDOM-PAIR CONTROL: as many random (A, B) feature pairs, the same statistic.
# Data steps (as the website's integration code, humanislets_integration.R `impute_median` / `npn_transform`): donors in both
# layers (and with every covariate when adjusting); features missing in more than half of them dropped; the rest filled with the
# feature's median; normal scores of the ranks (nonparanormal); covariates removed from both layers (`.kgResidMatrix`, kg_corr.R);
# each feature standardised. A correlation here is Pearson on those values - a rank-based, covariate-adjusted correlation.
# FLUX: reactions whose donor values are identical (coupled reactions, e.g. GART's three) are grouped, so one result is counted once
# (Group_size_A / Group_A carry the group).
# layer keys: rnaseq protein nanostring pbrna_alpha pbrna_beta metabolite_hg metabolite_lg metabolite_ratio contaminant_adipose
#             contaminant_pancreas flux_hg flux_lg flux_ratio
# covariates "default" (the 4: donorage, donorsex, bodymassindex, predistributionculturetime) | "none" | a list
# Writes kg_layer_corr.csv (one table, `Part` = summary | pc | pair | loading); returns "RES-OK;<level-2 pairs>" |
# "RES-NO-LAYER;<key>" | "RES-NO-DONORS;<shared donors>;<minN>" | "RES-NO-DB" | "RES-NO-META".
# ==============================================================================

.kgLcLayers <- list(
  rnaseq = c("Bulk gene expression (RNA-seq)", "gene"), protein = c("Bulk protein expression", "gene"),
  nanostring = c("Bulk gene expression (Nanostring)", "gene"),
  pbrna_alpha = c("Pseudobulk gene expression (alpha cells)", "gene"), pbrna_beta = c("Pseudobulk gene expression (beta cells)", "gene"),
  metabolite_hg = c("Metabolomics (high glucose)", "metabolite"), metabolite_lg = c("Metabolomics (low glucose)", "metabolite"),
  metabolite_ratio = c("Metabolomics (HG/LG ratio)", "metabolite"),
  contaminant_adipose = c("Environmental contaminants (adipose)", "contaminant"),
  contaminant_pancreas = c("Environmental contaminants (pancreas)", "contaminant"),
  flux_hg = c("Metabolic flux (high glucose)", "reaction"), flux_lg = c("Metabolic flux (low glucose)", "reaction"),
  flux_ratio = c("Metabolic flux (HG/LG ratio)", "reaction"))

# one layer -> list(mat = features x donors, sym, id, table, id_col) or NULL
.kgLcLoad <- function(con, key){
  lk <- sub("^contaminant_(adipose|pancreas)$", "contaminant", key)
  lp <- .kgScreenLayer(lk); if(is.null(lp)) return(NULL)
  rf <- if(identical(key, "contaminant_adipose")) list(Tissue = "Adipose", LOG_corrected = "true")
        else if(identical(key, "contaminant_pancreas")) list(Tissue = "Pancreas", LOG_corrected = "true") else NULL
  L <- .kgLoadLayerMatrix(con, lp[1], lp[2], rf); if(is.null(L)) return(NULL)
  list(mat = L$mat, sym = setNames(as.character(L$info$Symbol), L$info$FeatureId), table = lp[1], id_col = lp[2])
}

# features x donors -> the same, on `don`: mostly-missing features dropped, median-filled, normal scores of ranks, constant dropped
.kgLcPrep <- function(M, don, maxMissing = 0.5){
  M <- M[, intersect(don, colnames(M)), drop = FALSE]
  M <- M[rowMeans(is.na(M)) <= maxMissing, , drop = FALSE]
  if(!nrow(M)) return(NULL)
  if(anyNA(M)){
    med <- apply(M, 1, stats::median, na.rm = TRUE)
    ix <- which(is.na(M), arr.ind = TRUE); M[ix] <- med[ix[, 1]]
  }
  v <- apply(M, 1, stats::var); M <- M[is.finite(v) & v > 0, , drop = FALSE]
  if(!nrow(M)) return(NULL)
  n <- ncol(M)
  Z <- t(apply(M, 1, function(x) stats::qnorm(rank(x) / (n + 1))))
  dimnames(Z) <- dimnames(M)
  Z
}

# donors x features, each feature centred and scaled
.kgLcStd <- function(M){ X <- t(M); X <- scale(X); X[, colSums(is.finite(X)) == nrow(X), drop = FALSE] }

# the modified RV (RV2) of two donors x features matrices (same donor order) + a permutation P
.kgLcRV2 <- function(X, Y, nperm = 999L, seed = 1L){
  A <- tcrossprod(X); B <- tcrossprod(Y); diag(A) <- 0; diag(B) <- 0
  na <- sqrt(sum(A * A)); nb <- sqrt(sum(B * B))
  obs <- sum(A * B) / (na * nb)
  set.seed(seed)
  pm <- vapply(seq_len(nperm), function(i){ o <- sample.int(nrow(B)); sum(A * B[o, o]) / (na * nb) }, numeric(1))
  list(rv = obs, p = (1 + sum(pm >= obs)) / (nperm + 1), null_mean = mean(pm), null_q95 = unname(stats::quantile(pm, 0.95)), null = pm)
}

# the top k principal components of a donors x features matrix: scores, % variation, loadings
.kgLcPCA <- function(X, k){
  k <- min(k, nrow(X) - 1, ncol(X))
  p <- if(ncol(X) > 3 * k && requireNamespace("irlba", quietly = TRUE))
         irlba::prcomp_irlba(X, n = k, center = FALSE, scale. = FALSE) else stats::prcomp(X, center = FALSE, scale. = FALSE, rank. = k)
  tot <- sum(X^2) / (nrow(X) - 1)
  list(x = p$x[, seq_len(k), drop = FALSE], var = 100 * (p$sdev[seq_len(k)]^2) / tot, rot = p$rotation[, seq_len(k), drop = FALSE])
}

# correlation of column pairs (ia, ib) of two standardised donors x features matrices, with its t-test P
.kgLcPairR <- function(X, Y, ia, ib){
  n <- nrow(X); r <- colSums(X[, ia, drop = FALSE] * Y[, ib, drop = FALSE]) / (n - 1)
  r <- pmin(pmax(r, -1), 1)
  t <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12)); p <- 2 * stats::pt(-abs(t), n - 2)
  list(r = unname(r), p = unname(p))
}

# r5 (2026-11-21, user: "use PLS on top 5000 by MAD"): a layer's top `k` features by MAD of its RAW values on the shared donors (the
# project's MOFA rule, mofa_pipeline.R filter_features_mat), among the features op18 kept
.kgLcTopMad <- function(R, ids, don, k = 5000L){
  R <- R[intersect(rownames(R), ids), intersect(don, colnames(R)), drop = FALSE]
  m <- apply(R, 1, stats::mad, na.rm = TRUE); m[!is.finite(m)] <- -Inf
  names(sort(m, decreasing = TRUE))[seq_len(min(k, length(m)))]
}
# a 1-component PLS (canonical): unit weights a, b with a = X'(Y b), b = Y'(X a), alternated to convergence on centred data - the
# same answer as mixOmics::pls(ncomp = 1, mode = "canonical", scale = FALSE), without forming the features x features table
.kgLcPls1 <- function(X, Y, it = 500L, tol = 1e-12){
  nrm <- function(v){ s <- sqrt(sum(v * v)); if(s > 0) v / s else v }
  X <- sweep(X, 2, colMeans(X)); Y <- sweep(Y, 2, colMeans(Y)); b <- nrm(drop(crossprod(Y, X[, 1]))); a <- NULL
  for(j in seq_len(it)){ a <- nrm(drop(crossprod(X, Y %*% b))); b2 <- nrm(drop(crossprod(Y, X %*% a))); d <- sum((b2 - b)^2); b <- b2
                         if(d < tol) break }
  list(a = setNames(a, colnames(X)), b = setNames(b, colnames(Y)), t = drop(X %*% a), u = drop(Y %*% b), Xc = X, Yc = Y)
}
# the fit, its share of the cross-layer covariance (squared singular value / sum of all, as PLS correlation reports it), and with
# `folds` >= 2 each donor scored by a fit made without it (sign matched to the full fit) -> the held-out r + its cor.test P
.kgLcPls <- function(XA, XB, folds = 5L, seed = 1L){
  F <- .kgLcPls1(XA, XB)
  tot <- sum(tcrossprod(F$Xc) * tcrossprod(F$Yc)); s1 <- sum(F$t * F$u)
  out <- list(a = F$a, b = F$b, t = F$t, u = F$u, r_in = stats::cor(F$t, F$u), share = if(tot > 0) s1^2 / tot else NA_real_,
              held = FALSE, r_cv = NA_real_, p_cv = NA_real_, folds = 0L, fold_r = numeric(0))
  if(folds >= 2 && nrow(XA) >= 2 * folds){
    set.seed(seed); fd <- sample(rep(seq_len(folds), length.out = nrow(XA))); t <- u <- numeric(nrow(XA)); fr <- numeric(folds)
    for(k in seq_len(folds)){
      tr <- fd != k; te <- !tr; m <- .kgLcPls1(XA[tr, , drop = FALSE], XB[tr, , drop = FALSE]); s <- if(sum(m$a * F$a) < 0) -1 else 1
      t[te] <- s * drop(sweep(XA[te, , drop = FALSE], 2, colMeans(XA[tr, , drop = FALSE])) %*% m$a)
      u[te] <- s * drop(sweep(XB[te, , drop = FALSE], 2, colMeans(XB[tr, , drop = FALSE])) %*% m$b)
      fr[k] <- suppressWarnings(stats::cor(t[te], u[te]))
    }
    ct <- stats::cor.test(t, u)
    out[c("t", "u", "held", "r_cv", "p_cv", "folds", "fold_r")] <- list(t, u, TRUE, unname(ct$estimate), ct$p.value, as.integer(folds), fr)
  }
  out
}

.kgLayerCorrImpl <- function(layer_a, layer_b, covariates = "default", n_pc = "5", n_perm = "999", minN = "20",
                             maxMissing = "0.5", topLoad = "10", seed = "1", mode = "tool", minDistinct = "11"){
  library(RSQLite); library(DBI)
  .kgSetPaths()
  ka <- tolower(trimws(layer_a)); kb <- tolower(trimws(layer_b))
  if(is.null(.kgLcLayers[[ka]])) return(paste0("RES-NO-LAYER;", ka))
  if(is.null(.kgLcLayers[[kb]])) return(paste0("RES-NO-LAYER;", kb))
  minN <- suppressWarnings(as.integer(minN)); if(is.na(minN)) minN <- 20L
  n_pc <- max(1L, suppressWarnings(as.integer(n_pc))); n_perm <- max(99L, suppressWarnings(as.integer(n_perm)))
  maxMissing <- suppressWarnings(as.numeric(maxMissing)); if(is.na(maxMissing)) maxMissing <- 0.5
  minDistinct <- suppressWarnings(as.integer(minDistinct)); if(is.na(minDistinct)) minDistinct <- 11L
  topLoad <- max(1L, suppressWarnings(as.integer(topLoad))); seed <- suppressWarnings(as.integer(seed)); if(is.na(seed)) seed <- 1L
  db.path <- paste0(sqlite.path, "HI_omics_v2.sqlite"); if(!file.exists(db.path)) return("RES-NO-DB")
  con <- dbConnect(SQLite(), db.path); on.exit(dbDisconnect(con), add = TRUE)
  LA <- .kgLcLoad(con, ka); if(is.null(LA)) return(paste0("RES-NO-LAYER;", ka))
  LB <- .kgLcLoad(con, kb); if(is.null(LB)) return(paste0("RES-NO-LAYER;", kb))
  kindA <- .kgLcLayers[[ka]][2]; kindB <- .kgLcLayers[[kb]][2]

  # ---- flux: reactions with identical donor values are ONE group (the first id stands for it) ----
  grp <- function(L, kind){
    ids <- rownames(L$mat)
    if(!identical(kind, "reaction")) return(list(L = L, size = setNames(rep(1L, length(ids)), ids), members = NULL, rep = setNames(ids, ids),
                                                 dropped = 0L))
    # ⚠ A NEAR-CONSTANT REACTION IS DROPPED (2026-11-21, r3): 1,946 of the 2,765 HG/LG ratio reactions take <= 10 distinct values over
    # 371 donors (MAR00121: 4 values, 1.9-2.21); a correlation on such a variable is driven by a few donors, and "identical" vectors
    # of them lumped unrelated reactions into one group (cholesterol esters, folate, inositol phosphate in MAR00121's)
    nd <- apply(L$mat, 1, function(x) length(unique(signif(x[!is.na(x)], 6))))   # 6 digits: floating noise is not a distinct value
    dropped <- sum(nd < minDistinct)
    L$mat <- L$mat[nd >= minDistinct, , drop = FALSE]; ids <- rownames(L$mat)
    if(!length(ids)) return(list(L = L, size = integer(0), members = NULL, rep = character(0), dropped = dropped))
    key <- apply(L$mat, 1, function(x) paste(signif(x, 8), collapse = "|"))
    first <- !duplicated(key); size <- as.integer(table(key)[key[first]])
    mem <- tapply(ids, key, function(v) paste(v, collapse = ";"))[key[first]]
    repid <- setNames(ids[first][match(key, key[first])], ids)          # every reaction -> its group's first id
    L$mat <- L$mat[first, , drop = FALSE]
    list(L = L, size = setNames(size, rownames(L$mat)), members = setNames(as.character(mem), rownames(L$mat)), rep = repid,
         dropped = dropped)
  }
  rawA <- nrow(LA$mat); rawB <- nrow(LB$mat)
  GA <- grp(LA, kindA); GB <- grp(LB, kindB); LA <- GA$L; LB <- GB$L

  # ---- donors: in both layers (and complete covariates when adjusting) ----
  don <- intersect(colnames(LA$mat), colnames(LB$mat))
  cov_note <- "none"; cd <- NULL
  if(!(tolower(covariates) %in% c("none", "na", ""))){
    m <- .kgLoadMetaFrame(); if(is.null(m)) return("RES-NO-META")
    cvn <- if(identical(tolower(covariates), "default")) .kgCorrDefaultCovs else trimws(strsplit(covariates, "[,;]")[[1]])
    cvn <- unique(cvn[nzchar(cvn) & cvn %in% names(m)])
    if(length(cvn)){
      cd <- .kgCoerce(m, cvn); rownames(cd) <- as.character(m[["record_id"]])
      cd <- cd[intersect(don, rownames(cd)), , drop = FALSE]
      don <- rownames(cd)[stats::complete.cases(cd)]
      cd <- cd[don, , drop = FALSE]
      cvn <- .kgVaryingCovs(cd, cvn); cd <- cd[, cvn, drop = FALSE]
      cov_note <- if(length(cvn)) paste(cvn, collapse = ",") else "none"
    }
  }
  if(length(don) < minN) return(paste0("RES-NO-DONORS;", length(don), ";", minN))
  MA <- .kgLcPrep(LA$mat, don, maxMissing); MB <- .kgLcPrep(LB$mat, don, maxMissing)
  if(is.null(MA)) return(paste0("RES-NO-LAYER;", ka)); if(is.null(MB)) return(paste0("RES-NO-LAYER;", kb))
  if(!is.null(cd) && ncol(cd)){
    MA <- .kgResidMatrix(MA, cd, minN); MB <- .kgResidMatrix(MB, cd, minN)
    if(is.null(MA) || is.null(MB)) return(paste0("RES-NO-DONORS;", length(don), ";", minN))
  }
  XA <- .kgLcStd(MA); XB <- .kgLcStd(MB)
  XB <- XB[rownames(XA), , drop = FALSE]
  n <- nrow(XA)

  # ---- LEVEL 1: RV2 + the principal-component grid ----
  rv <- .kgLcRV2(XA, XB, n_perm, seed)
  PA <- .kgLcPCA(XA, n_pc); PB <- .kgLcPCA(XB, n_pc)
  G <- stats::cor(PA$x, PB$x)
  Gt <- G * sqrt((n - 2) / pmax(1 - G^2, 1e-12)); Gp <- 2 * stats::pt(-abs(Gt), n - 2)
  Gq <- matrix(stats::p.adjust(as.vector(Gp), "BH"), nrow(G))
  # the best-linked pattern pair (plot 2: the donors on it; the drivers below)
  best <- which.max(abs(G)); pa <- ((best - 1) %% nrow(G)) + 1; pb <- ((best - 1) %/% nrow(G)) + 1
  pcs <- data.frame(Part = "pc", PC_A = rep(seq_len(nrow(G)), times = ncol(G)), Var_A = rep(signif(PA$var, 3), times = ncol(G)),
                    PC_B = rep(seq_len(ncol(G)), each = nrow(G)), Var_B = rep(signif(PB$var, 3), each = nrow(G)),
                    r = signif(as.vector(G), 3), P = signif(as.vector(Gp), 3), Padj = signif(as.vector(Gq), 3), stringsAsFactors = FALSE)

  # ---- LEVEL 1b (r5, 2026-11-21, user: "use PLS on top 5000 by MAD"): the pattern the two layers SHARE, by PLS on each layer's
  # top 5,000 features by MAD; held-out check with >= 40 donors (fewer: in-sample, flagged) ----
  plsA <- .kgLcTopMad(LA$mat, colnames(XA), rownames(XA)); plsB <- .kgLcTopMad(LB$mat, colnames(XB), rownames(XA))
  pl <- if(length(plsA) >= 2 && length(plsB) >= 2) tryCatch(.kgLcPls(XA[, plsA, drop = FALSE], XB[, plsB, drop = FALSE],
                                                                   folds = if(n >= 40) 5L else 0L, seed = seed), error = function(e) NULL) else NULL

  # ---- LEVEL 2: which features agree ----
  same <- identical(kindA, kindB)
  mapped <- !same && (("reaction" %in% c(kindA, kindB)) && ("gene" %in% c(kindA, kindB)))
  mapping <- if(same) "same" else if(mapped) "mapped" else "none"
  symA <- toupper(LA$sym[colnames(XA)]); symB <- toupper(LB$sym[colnames(XB)])
  ia <- integer(0); ib <- integer(0); subA <- descA <- NULL; memF <- NULL
  if(same){
    keyA <- if(identical(kindA, "gene")) symA else toupper(colnames(XA)); keyB <- if(identical(kindB, "gene")) symB else toupper(colnames(XB))
    keep <- !is.na(keyA) & nzchar(keyA) & !duplicated(keyA); kb2 <- !is.na(keyB) & nzchar(keyB) & !duplicated(keyB)
    common <- intersect(keyA[keep], keyB[kb2])
    ia <- match(common, ifelse(keep, keyA, NA)); ib <- match(common, ifelse(kb2, keyB, NA))
  } else if(mapped){
    fluxA <- identical(kindA, "reaction"); Lf <- if(fluxA) LA else LB; Xf <- if(fluxA) XA else XB; sg <- if(fluxA) symB else symA
    Gf <- if(fluxA) GA else GB
    ft <- DBI::dbGetQuery(con, paste0("SELECT ", Lf$id_col, " AS rxn, genes, subsystem, description FROM ", Lf$table))
    # ⚠ A GENE IS PAIRED WITH THE MEMBER REACTION WHOSE OWN RULE HOLDS IT (2026-11-21, r3): the group's values are read once (its first
    # id's column), but the pair is named by the member - r2 named it by the group's first id, so 45% of the shown pairs put a gene
    # beside a reaction that does not hold it ("GART <-> MAR04038", MAR04038's rule = ATIC)
    ft$member <- as.character(ft$rxn)
    ft$rxn <- unname(Gf$rep[as.character(ft$rxn)])
    ft <- ft[!is.na(ft$rxn) & ft$rxn %in% colnames(Xf), , drop = FALSE]
    gl <- lapply(as.character(ft$genes), function(g){ w <- strsplit(ifelse(is.na(g), "", g), "[[:space:]()]+")[[1]]
                                                      unique(toupper(w[nzchar(w) & !(tolower(w) %in% c("or", "and"))])) })
    om <- data.frame(rxn = rep(as.character(ft$rxn), lengths(gl)), member = rep(ft$member, lengths(gl)), gene = unlist(gl),
                     sub = rep(as.character(ft$subsystem), lengths(gl)), desc = rep(as.character(ft$description), lengths(gl)),
                     stringsAsFactors = FALSE)
    om <- om[!duplicated(paste(om$rxn, om$gene)), , drop = FALSE]      # one pair per (group, gene)
    gi <- match(om$gene, ifelse(!duplicated(sg), sg, NA)); om <- om[!is.na(gi), , drop = FALSE]; gi <- gi[!is.na(gi)]
    fi <- match(om$rxn, colnames(Xf))
    if(fluxA){ ia <- fi; ib <- gi } else { ia <- gi; ib <- fi }
    subA <- om$sub; descA <- om$desc; memF <- om$member
  } else {
    # r5: the features with the largest PLS weights (the PC loadings when PLS did not run)
    if(!is.null(pl)){ ta <- match(names(pl$a)[order(-abs(pl$a))][seq_len(min(topLoad, length(pl$a)))], colnames(XA))
                      tb <- match(names(pl$b)[order(-abs(pl$b))][seq_len(min(topLoad, length(pl$b)))], colnames(XB)) }
    else { ta <- order(-abs(PA$rot[, pa]))[seq_len(min(topLoad, nrow(PA$rot)))]; tb <- order(-abs(PB$rot[, pb]))[seq_len(min(topLoad, nrow(PB$rot)))] }
    ia <- rep(ta, times = length(tb)); ib <- rep(tb, each = length(ta))
  }
  pairs <- NULL; rnd <- list(r = numeric(0))
  if(length(ia)){
    pr <- .kgLcPairR(XA, XB, ia, ib); q <- stats::p.adjust(pr$p, "BH")
    pairs <- data.frame(Part = "pair", Feature_A = colnames(XA)[ia], Symbol_A = LA$sym[colnames(XA)[ia]],
                        Feature_B = colnames(XB)[ib], Symbol_B = LB$sym[colnames(XB)[ib]], N = n,
                        r = signif(pr$r, 3), P = signif(pr$p, 3), Padj = signif(q, 3),
                        Group_size_A = GA$size[colnames(XA)[ia]], Group_size_B = GB$size[colnames(XB)[ib]], stringsAsFactors = FALSE)
    if(!is.null(subA)){ if(identical(kindA, "reaction")){ pairs$Subsystem_A <- subA; pairs$Description_A <- descA }
                        else { pairs$Subsystem_B <- subA; pairs$Description_B <- descA } }
    if(!is.null(memF)){ if(identical(kindA, "reaction")){ pairs$Feature_A <- memF; pairs$Symbol_A <- memF }
                        else { pairs$Feature_B <- memF; pairs$Symbol_B <- memF } }
    nmOf <- function(kind, sym, sub, desc) if(identical(kind, "reaction") && length(desc) == length(sym)){
        d <- ifelse(is.na(desc) | !nzchar(desc), ifelse(is.na(sub) | !nzchar(sub), sym, sub), desc); d } else sym
    pairs$Name_A <- nmOf(kindA, pairs$Symbol_A, if(identical(kindA, "reaction")) subA else NA, if(identical(kindA, "reaction")) descA else NA)
    pairs$Name_B <- nmOf(kindB, pairs$Symbol_B, if(identical(kindB, "reaction")) subA else NA, if(identical(kindB, "reaction")) descA else NA)
    if(!is.null(GA$members)) pairs$Group_A <- GA$members[colnames(XA)[ia]]
    if(!is.null(GB$members)) pairs$Group_B <- GB$members[colnames(XB)[ib]]
    if(identical(mapping, "none")){
      # ⚠ PICKED ON THIS DATA, NOT TESTED: these features were chosen because they weigh most on the best-linked component pair, so
      # a P for them would be circular (test run: "100 of 100 significant"). They carry r only, ordered by |r|.
      pairs$P <- NA_real_; pairs$Padj <- NA_real_; pairs$Selected <- TRUE
      pairs <- pairs[order(-abs(pairs$r)), , drop = FALSE]
    } else pairs <- pairs[order(pairs$P), , drop = FALSE]
    if(mapping != "none"){
      set.seed(seed); k <- min(length(ia), 5000L)
      ra <- sample.int(ncol(XA), k, replace = TRUE); rb <- sample.int(ncol(XB), k, replace = TRUE)
      real <- paste(ia, ib); keepr <- !(paste(ra, rb) %in% real)
      rnd <- .kgLcPairR(XA, XB, ra[keepr], rb[keepr])
    }
  }
  # the features that weigh most on each of the two best-linked patterns (every run; plot 2's caption), named for a reader
  finfo <- function(L, kind){
    if(!identical(kind, "reaction")) return(NULL)
    f <- try(DBI::dbGetQuery(con, paste0("SELECT ", L$id_col, " AS rxn, subsystem, description FROM ", L$table)), silent = TRUE)
    if(inherits(f, "try-error")) NULL else f
  }
  ldOf <- function(side, P, pc, X, L, kind){
    k <- order(-abs(P$rot[, pc]))[seq_len(min(topLoad, nrow(P$rot)))]; ids <- colnames(X)[k]; sym <- L$sym[ids]
    fi <- finfo(L, kind); sub <- desc <- rep(NA_character_, length(ids))
    if(!is.null(fi)){ m <- match(ids, fi$rxn); sub <- fi$subsystem[m]; desc <- fi$description[m] }
    nm <- if(identical(kind, "reaction")) ifelse(is.na(desc) | !nzchar(desc), ifelse(is.na(sub) | !nzchar(sub), ids, sub), desc) else sym
    data.frame(Part = "loading", Side = side, PC = pc, Feature = ids, Symbol = sym, Name = nm, Subsystem = sub,
               Loading = signif(P$rot[k, pc], 3), stringsAsFactors = FALSE)
  }
  load <- rbind(ldOf("A", PA, pa, XA, LA, kindA), ldOf("B", PB, pb, XB, LB, kindB))
  scores <- data.frame(Part = "score", Donor = rownames(XA), Score_A = signif(PA$x[, pa], 4), Score_B = signif(PB$x[, pb], 4),
                       stringsAsFactors = FALSE)
  # r5: the PLS donor scores (held out when checked) and the 15 largest weights a side, named for a reader
  plOf <- function(side, w, L, kind){
    w <- w[order(-abs(w))][seq_len(min(15L, length(w)))]; ids <- names(w); sym <- L$sym[ids]
    fi <- finfo(L, kind); sub <- desc <- rep(NA_character_, length(ids))
    if(!is.null(fi)){ m <- match(ids, fi$rxn); sub <- fi$subsystem[m]; desc <- fi$description[m] }
    # r5b (2026-11-21, user: "see the labels not correct"): a gene with no symbol is named by its id (the table said "NA")
    nm <- if(identical(kind, "reaction")) ifelse(is.na(desc) | !nzchar(desc), ifelse(is.na(sub) | !nzchar(sub), ids, sub), desc)
          else ifelse(is.na(sym) | !nzchar(sym) | sym == "NA", ids, sym)
    data.frame(Part = "pls_load", Side = side, Feature = ids, Symbol = unname(sym), Name = unname(nm), Subsystem = sub,
               Loading = signif(unname(w), 3), Rank = seq_along(w), stringsAsFactors = FALSE)
  }
  plsL <- if(is.null(pl)) NULL else rbind(plOf("A", pl$a, LA, kindA), plOf("B", pl$b, LB, kindB))
  plsS <- if(is.null(pl)) NULL else data.frame(Part = "pls_score", Donor = rownames(XA), Pls_A = signif(unname(pl$t), 4),
                                               Pls_B = signif(unname(pl$u), 4), Held_out = pl$held, stringsAsFactors = FALSE)
  sig <- if(is.null(pairs) || identical(mapping, "none")) NA_integer_ else sum(pairs$Padj < 0.05, na.rm = TRUE)
  # the control on the same footing: BH within the random pairs, the share below 0.05
  rnd_sig <- if(length(rnd$r)) mean(stats::p.adjust(rnd$p, "BH") < 0.05) else NA_real_
  summ <- data.frame(Part = "summary", Layer_A = ka, Layer_B = kb, Name_A = .kgLcLayers[[ka]][1], Name_B = .kgLcLayers[[kb]][1],
                     N_donors = n, Small_n = n < 40, Raw_features_A = rawA, Raw_features_B = rawB,
                     Features_A = ncol(XA), Features_B = ncol(XB), Covariates = cov_note,
                     Grouped_A = sum(GA$size > 1), Grouped_B = sum(GB$size > 1),
                     RV2 = signif(rv$rv, 3), RV2_P = signif(rv$p, 3), RV2_null_mean = signif(rv$null_mean, 3), N_perm = n_perm,
                     Mapping = mapping, Pairs = if(is.null(pairs)) 0L else nrow(pairs), Pairs_sig = sig,
                     Pairs_sig_pos = if(is.null(pairs) || identical(mapping, "none")) NA_integer_ else sum(pairs$Padj < 0.05 & pairs$r > 0, na.rm = TRUE),
                     Pairs_sig_share = if(is.null(pairs) || identical(mapping, "none")) NA_real_ else signif(sig / nrow(pairs), 3),
                     Median_r = if(is.null(pairs)) NA else signif(stats::median(pairs$r), 3),
                     Median_abs_r = if(is.null(pairs)) NA else signif(stats::median(abs(pairs$r)), 3),
                     Random_pairs = length(rnd$r), Random_median_r = if(length(rnd$r)) signif(stats::median(rnd$r), 3) else NA,
                     Random_median_abs_r = if(length(rnd$r)) signif(stats::median(abs(rnd$r)), 3) else NA,
                     Random_sig_share = if(is.finite(rnd_sig)) signif(rnd_sig, 3) else NA,
                     RV2_null_q95 = signif(rv$null_q95, 3), Best_PC_A = pa, Best_PC_B = pb, Best_var_A = signif(PA$var[pa], 3),
                     Best_var_B = signif(PB$var[pb], 3), Best_r = signif(G[pa, pb], 3), Best_Padj = signif(Gq[pa, pb], 3),
                     Near_constant_A = GA$dropped, Near_constant_B = GB$dropped, Min_distinct = minDistinct,
                     Pls_features_A = if(is.null(pl)) NA else length(plsA), Pls_features_B = if(is.null(pl)) NA else length(plsB),
                     Pls_r_in = if(is.null(pl)) NA else signif(pl$r_in, 3), Pls_r_cv = if(is.null(pl)) NA else signif(pl$r_cv, 3),
                     Pls_P_cv = if(is.null(pl)) NA else signif(pl$p_cv, 3), Pls_folds = if(is.null(pl)) NA else pl$folds,
                     Pls_fold_r = if(is.null(pl) || !length(pl$fold_r)) NA else paste(signif(pl$fold_r, 3), collapse = ";"),
                     Pls_share = if(is.null(pl)) NA else signif(pl$share, 3), stringsAsFactors = FALSE)
  # r4 (2026-11-21, user: "what to show what to analysis should follow common prectice"): the shuffled link scores (the permutation
  # null, drawn as a histogram with the real score marked) and the random pairs' r (drawn beside the matching pairs' r)
  nullp <- data.frame(Part = "null", Value = signif(rv$null, 4), stringsAsFactors = FALSE)
  rndp <- if(length(rnd$r)) data.frame(Part = "random", r = signif(rnd$r, 3), stringsAsFactors = FALSE) else NULL
  parts <- Filter(Negate(is.null), list(summ, pcs, pairs, load, scores, nullp, rndp, plsS, plsL))
  cols <- unique(unlist(lapply(parts, names)))
  out <- do.call(rbind, lapply(parts, function(d){ for(cn in setdiff(cols, names(d))) d[[cn]] <- NA; d[, cols] }))
  utils::write.csv(out, "kg_layer_corr.csv", row.names = FALSE)
  paste0("RES-OK;", if(is.null(pairs)) 0L else nrow(pairs))
}

# ---- crash guard (.kgGuard, kg_common.R): a thrown R error comes back as "RES-ERR;<fn>;<message>" ----
kgLayerCorr <- function(...) .kgGuard("kgLayerCorr", .kgLayerCorrImpl, ...)
