# BIOPOLE H2 | Run once from the RStudio project root with
# source("scripts/H2_organic_matter_processing.R")
# Requires R >= 4.1 and here. The Quarto section never sources this script.
# Inputs under data/annotations: enzyme_annotations.tsv, St{1,2,3}_merops.tsv
# (15-column DIAMOND format), St{1,2,3}_dbCAN_annotations.tsv.
# Inputs under data/normalised: St{1,2,3}_normalised.rds (all genes, CPM).
# Existing outputs are backed up before replacement. Raw files stay unchanged.

local({
ann <- here::here("data", "annotations")
out <- here::here("data", "H2")
stations <- data.frame(station = c("NB","SC","NC"), assembly = c("St1","St3","St2"),
                       prefix = c("St1_S4","St3_S14","St2_S13"))
tsv <- function(path) read.delim(path, quote = "", comment.char = "", fill = FALSE,
                                 colClasses = "character", na.strings = c("NA","","-"))
flag <- function(x) x %in% c("1","TRUE","True","1.0")
a <- tsv(file.path(ann, "enzyme_annotations.tsv"))
stopifnot(all(c("assembly","gene_callers_id","gene_id","MEROPS","dbCAN",
                "MEROPS_first_hit","SignalP_prediction","superkingdom","class") %in% names(a)),
          !anyDuplicated(a$gene_id), all(a$assembly %in% stations$assembly),
          all(a$gene_id == paste(a$assembly, a$gene_callers_id, sep = "_")))
a$superkingdom[is.na(a$superkingdom)] <- "Unclassified"
a$sp <- a$SignalP_prediction %in% "SP"
diatoms <- c("Bacillariophyceae","Coscinodiscophyceae","Fragilariophyceae","Mediophyceae")
exclude_gh <- c("GH23","GH24","GH73","GH103","GH171")
exclude_pep <- c("M41","S14","S16","PBP2")
gh_show <- c("GH16","GH18","GH27","GH13","GH7","GH3")
pep_show <- c("C01A","S01A","S08A","M41")

# Keep the selected first reference hit. Read whole lines so an embedded tab
# in the last field of a MEROPS description cannot shift the alignment columns.
merops <- function(st, meta) {
  lines <- readLines(file.path(ann, paste0(st, "_merops.tsv")), warn = FALSE)
  keys <- sub("^([^\t]+\t[^\t]+)\t.*$", "\\1", lines, perl = TRUE)
  wanted <- paste(meta$gene_callers_id, meta$MEROPS_first_hit, sep = "\t")
  idx <- match(wanted, keys)
  if (anyNA(idx)) stop(st, " missing first-hit records: ", sum(is.na(idx)))
  title <- sub("^(?:[^\t]*\t){14}", "", lines[idx], perl = TRUE)
  fam <- sub("^[^#]*#([A-Z][0-9]+[A-Z]?).*$", "\\1", title, perl = TRUE)
  fam[fam == title] <- NA_character_
  fam[is.na(fam) & grepl("penicillin-binding protein 2", title, fixed = TRUE)] <- "PBP2"
  if (anyNA(fam)) stop(st, " unresolved MEROPS labels. Inspect ", title[which(is.na(fam))[1]])
  data.frame(gene_id = meta$gene_id, family = fam, weight = 1,
             keep = !fam %in% exclude_pep, group = "Peptidases")
}

cazy <- function(st, meta) {
  d <- tsv(file.path(ann, paste0(st, "_dbCAN_annotations.tsv")))
  d <- unique(d[which(as.numeric(d$n_methods) >= 2),
                c("gene_id","CAZy_family","CAZy_class","HMM_name")])
  stopifnot(!anyDuplicated(d[c("gene_id","CAZy_family")]),
            setequal(d$gene_id, meta$gene_id), !anyNA(d$CAZy_family))
  # Divide across ALL supported families before restricting the classes.
  d$weight <- 1 / ave(rep(1, nrow(d)), d$gene_id, FUN = length)
  d <- d[d$CAZy_class %in% c("GH","CE","PL"), ]
  cl <- meta$class[match(d$gene_id, meta$gene_id)]
  storage <- cl %in% diatoms & grepl("(^|;)GH16_2(;|$)", d$HMM_name)
  data.frame(gene_id = d$gene_id, family = d$CAZy_family, weight = d$weight,
             keep = !(storage | d$CAZy_family %in% exclude_gh), group = "CAZymes")
}

# Rank-window randomisation. Each target retains its combined M+B coverage.
# Draw independently with replacement from 200 neighbouring abundance ranks.
matched <- function(tg, bg, n = 200L, iterations = 1000L) {
  tg <- tg[tg$M + tg$B > 0, ]
  w <- tg$M + tg$B
  stopifnot(length(w) > 0, nrow(bg) >= n, sum(tg$M) > 0)
  pos <- findInterval(w / 2, bg$mean_CPM)
  start <- pmax(1, pmin(pos - floor(n/2) + 1, nrow(bg) - n + 1))
  draws <- replicate(iterations, {
    share <- bg$bottom_share[start + sample.int(n, length(w), replace = TRUE) - 1]
    sum(w * share) / sum(w * (1 - share))
  })
  obs <- sum(tg$B) / sum(tg$M)
  data.frame(observed_FC = obs, expected_FC = median(draws),
             lower_95 = unname(quantile(draws, .025)), upper_95 = unname(quantile(draws, .975)),
             percentile = 100 * mean(draws <= obs), enrichment = obs / median(draws))
}

set.seed(123)
sens <- null <- domains <- audit <- list()
for (i in seq_len(nrow(stations))) {
  st <- stations$assembly[i]
  site <- stations$station[i]
  message("Processing ", site)
  m <- a[a$assembly == st, ]
  x <- readRDS(here::here("data","normalised", paste0(st, "_normalised.rds")))
  mid <- x[[paste0(stations$prefix[i], "M")]]
  bot <- x[[paste0(stations$prefix[i], "B")]]
  id <- x$gene_callers_id
  stopifnot(length(mid) == nrow(x), length(bot) == nrow(x), !anyDuplicated(id),
            all(is.finite(mid)), all(is.finite(bot)), all(mid >= 0), all(bot >= 0),
            abs(sum(mid)-1e6) < 10, abs(sum(bot)-1e6) < 10)
  j <- match(m$gene_callers_id, id)
  stopifnot(!anyNA(j))
  use <- mid + bot > 0
  use[j] <- FALSE
  bg <- data.frame(mean_CPM = (mid[use]+bot[use])/2,
                   bottom_share = bot[use]/(mid[use]+bot[use]))
  bg <- bg[order(bg$mean_CPM), ]
  m$M <- mid[j]
  m$B <- bot[j]
  rm(x, mid, bot, id, use)
  z <- rbind(cazy(st, m[flag(m$dbCAN), ]), merops(st, m[flag(m$MEROPS), ]))
  k <- match(z$gene_id, m$gene_id)
  z$superkingdom <- m$superkingdom[k]
  z$sp <- m$sp[k]
  z$M <- m$M[k] * z$weight
  z$B <- m$B[k] * z$weight
  stopifnot(!anyNA(k), !anyNA(z$keep))
  for (g in c("CAZymes","Peptidases")) {
    key <- paste(site, g)
    f <- z[z$group == g, ]
    sets <- list(Broad = f, SP = f[f$sp, ], Conservative = f[f$sp & f$keep, ])
    for (s in names(sets)) {
      d <- sets[[s]]
      M <- sum(d$M)
      B <- sum(d$B)
      stopifnot(M > 0, B > 0)
      sens[[paste(key,s)]] <- data.frame(enzyme_group = g, dataset = s, station = site,
        B = B, M = M, delta_CPM = B-M, FC = B/M, log2FC = log2(B/M))
    }
    tg <- aggregate(cbind(M,B) ~ gene_id, sets$Conservative, sum)
    tg <- tg[order(tg$gene_id), ]
    null[[key]] <- data.frame(station = site, enzyme_group = g, matched(tg,bg))
    # Figure 2 uses the SP subset before conservative exclusions.
    show <- if (g == "CAZymes") gh_show else pep_show
    p <- sets$SP[sets$SP$family %in% show, ]
    q <- aggregate(cbind(M,B) ~ family + superkingdom, p, sum)
    domains[[key]] <- data.frame(station = site, enzyme_group = g, q, delta_CPM = q$B-q$M)
    # Retain underlying gene contributions for checking dominant assignments.
    audit[[key]] <- data.frame(station = site, p,
      class = m$class[match(p$gene_id, m$gene_id)],
      genus = m$genus[match(p$gene_id, m$gene_id)])
  }
  rm(bg)
  invisible(gc())
}

combine <- function(x) do.call(rbind, unname(x))
sensitivity <- combine(sens)
background <- combine(null)
dom <- combine(domains)
domain_table <- function(g, field) {
  d <- dom[dom$enzyme_group == g, c("station","family","superkingdom","M","B","delta_CPM")]
  names(d)[2] <- field
  d
}
stopifnot(isTRUE(all.equal(sensitivity$FC[sensitivity$dataset == "Conservative"],
                          background$observed_FC, tolerance = 1e-8)))
outputs <- list(sensitivity_results = sensitivity, background_results = background,
                gh_domain_change = domain_table("CAZymes","CAZy_family"),
                merops_domain_change = domain_table("Peptidases","MEROPS_family"),
                h2_gene_audit = combine(audit))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
paths <- file.path(out, paste0(names(outputs), ".rds"))
old <- paths[file.exists(paths)]
if (length(old)) {
  backup <- tempfile("backup_", tmpdir = out)
  stopifnot(dir.create(backup), all(file.copy(old, backup)))
  message("Previous files saved in ", backup)
}
for (i in seq_along(paths)) saveRDS(outputs[[i]], paths[i])
writeLines(capture.output(sessionInfo()), file.path(out, "H2_sessionInfo.txt"))
print(background, digits = 4, row.names = FALSE)
message("Saved H2 results to ", out)
})
