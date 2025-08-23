# project_closeness.R
# ------------------------------------------------------------
# Computes percentage closeness of keywords when orthogonally
# projected onto many lemma pairs (A↔B) from a TSV.
#
# Output: tidy data frame + optional CSV on disk.
################################################################################ 

library(dplyr)
library(readr)
library(stringi)
library(purrr)
library(tidyr)
library(tibble)


################################################################################
# CUSTOM FUNCTIONS
################################################################################

###
# Strip gloss
##
strip_gloss <- function(x) 
{
    # Turn "κρίσις (judging; judgment)" -> "κρίσις"
    sub(" \\(.*$", "", x)
}

###
# Safe, diacritic-robust lookup in the embedding rownames
##
make_vocab_index <- function(vocab) 
{
    # Normalize both NFC and NFD views for robust matching
    nfd <- stringi::stri_trans_nfd(vocab)
    nfc <- stringi::stri_trans_nfc(vocab)
    
    # Maps normalized forms to the *original* name
    list(
        nfd_map = setNames(vocab, nfd),
        nfc_map = setNames(vocab, nfc),
        raw_set = unique(vocab)
    )
}

###
# Resolve lemma
##
resolve_lemma_name <- function(term, vocab_index) 
{
    # try exact first
    if (term %in% vocab_index$raw_set) return(term)
    
    # try NFD and NFC
    t_nfd <- stringi::stri_trans_nfd(term)
    t_nfc <- stringi::stri_trans_nfc(term)
    
    if (!is.na(vocab_index$nfd_map[t_nfd])) {
        return(unname(vocab_index$nfd_map[t_nfd]))
    }
    if (!is.na(vocab_index$nfc_map[t_nfc])) {
        return(unname(vocab_index$nfc_map[t_nfc]))
    }
    
    # give up -> NA
    NA_character_
}

###
# Orthogonal projection of vK onto line through vA->vB
# Parameter t: 0 at A, 1 at B, linear along the line AB
##
t_param_on_AB <- function(vK, vA, vB) 
{
    d <- as.numeric(vB - vA)
    num <- sum((vK - vA) * d)
    den <- sum(d * d)
    if (den == 0) return(NA_real_)  # degenerate pair
    num / den
}

###
# Percentage closeness
##
percent_closeness <- function(t, clamp = TRUE) 
{
    if (is.na(t)) return(list(A_pct = NA_real_, B_pct = NA_real_, t = NA_real_, t_clamped = NA_real_, within = NA))
    
    t_clamped <- if (clamp) pmin(pmax(t, 0), 1) else t
    within    <- isTRUE(t >= 0 & t <= 1)
    
    list(
        A_pct     = 100 * (1 - t_clamped),
        B_pct     = 100 * t_clamped,
        t         = t,
        t_clamped = t_clamped,
        within    = within
    )
}

###
# Compute projections
##
compute_for_pair <- function(K_name, A_name, B_name, clamp = TRUE) 
{
    if (is.na(K_name) || is.na(A_name) || is.na(B_name)) {
        return(tibble(
            t_raw = NA_real_, t_clamped = NA_real_,
            A_pct = NA_real_, B_pct = NA_real_, within_segment = NA
        ))
    }
    
    vK <- embedding[K_name, , drop = TRUE]
    vA <- embedding[A_name, , drop = TRUE]
    vB <- embedding[B_name, , drop = TRUE]
    
    t <- t_param_on_AB(vK, vA, vB)
    res <- percent_closeness(t, clamp = clamp)
    
    tibble(
        t_raw        = res$t,
        t_clamped    = res$t_clamped,
        A_pct        = res$A_pct,
        B_pct        = res$B_pct,
        within_segment = res$within
    )
}


################################################################################
# END FUNCTIONS
################################################################################

# output dir
outdir <- 'out.00.subspace'
dir.create( outdir, showWarnings = FALSE )

# input
model_rdata <- "model/model.RData"          # path to your RData with 'embedding'
pairs_tsv   <- "misc/merged_table.tsv"      # your TSV (can be "merged_table.tsv" if that's your path)

# keywords to project
keywords_raw <- c(
    "παρρησία",
    "γράμμα",
    "πνεῦμα",
    "διαθήκη",
    "δόξα",
    "κατάκρισις",
    "δικαιοσύνη",
    "κάλυμμα",
    "τέλος"
)

# Should we clamp percentages to [0, 100]?
CLAMP_TO_SEGMENT <- TRUE

# Load model
load(model_rdata)  # must define 'embedding'

# checks
if (!exists("embedding")) stop("The RData file must contain an object named 'embedding'.")
if (is.null(rownames(embedding))) stop("The 'embedding' matrix must have rownames with lemmas.")

# Load data
pairs_df <- readr::read_tsv(pairs_tsv, show_col_types = FALSE)

# Expect columns: subspace, label, labeln  (others are fine but ignored)
needed_cols <- c("subspace", "label", "labeln")
if (!all(needed_cols %in% names(pairs_df))) {
    stop("TSV must contain columns: subspace, label, labeln.")
}

# pairs
pairs_df <- pairs_df %>%
    mutate(
        lemma_left  = strip_gloss(label),
        lemma_right = strip_gloss(labeln)
    )

# Build robust vocab index over the embedding rownames
vocab_index <- make_vocab_index(rownames(embedding))

# Resolve lemma strings to actual embedding rownames
pairs_df <- pairs_df %>%
    mutate(
        A_name = map_chr(lemma_left,  ~ resolve_lemma_name(.x, vocab_index)),
        B_name = map_chr(lemma_right, ~ resolve_lemma_name(.x, vocab_index)),
        A_found = !is.na(A_name),
        B_found = !is.na(B_name)
    )

if (any(!pairs_df$A_found | !pairs_df$B_found)) {
    message("Warning: Some A or B lemmas from the TSV were not found in the embedding. They will be skipped.")
}

# Normalize/resolve keywords against vocab too (but we keep original form for reporting)
keywords_tbl <- tibble(
    keyword_raw = keywords_raw,
    K_name = map_chr(keywords_raw, ~ resolve_lemma_name(.x, vocab_index)),
    K_found = !is.na(K_name)
)

if (any(!keywords_tbl$K_found)) {
    message("Warning: Some keywords were not found in the embedding. They will be reported with NA results.")
}

# compute pairs
results <- pairs_df %>%
    filter(A_found, B_found) %>%
    select(subspace, lemma_left, lemma_right, A_name, B_name) %>%
    crossing(keywords_tbl %>% select(keyword = keyword_raw, K_name, K_found)) %>%
    mutate(
        proj = pmap(
            list(K_name, A_name, B_name),
            ~ compute_for_pair(..1, ..2, ..3, clamp = CLAMP_TO_SEGMENT)
        )
    ) %>%
    unnest(proj) %>%
    mutate(
        # Sanity: percentages sum to ~100 when not NA
        pct_sum = ifelse(is.na(A_pct) | is.na(B_pct), NA_real_, A_pct + B_pct)
    ) %>%
    select(
        keyword, subspace,
        A = lemma_left, B = lemma_right,
        A_name, B_name, K_name,
        A_pct, B_pct, pct_sum,
        t_raw, t_clamped, within_segment
    )

# Include rows for keywords not found, paired with each subspace (still useful to see misses)
if (any(!keywords_tbl$K_found)) {
    missing_kw <- keywords_tbl %>% filter(!K_found) %>% pull(keyword_raw)
    if (length(missing_kw) > 0) {
        miss_rows <- pairs_df %>%
            select(subspace, lemma_left, lemma_right, A_name, B_name) %>%
            crossing(keyword = missing_kw) %>%
            mutate(
                K_name = NA_character_,
                A_pct = NA_real_, B_pct = NA_real_, pct_sum = NA_real_,
                t_raw = NA_real_, t_clamped = NA_real_, within_segment = NA
            ) %>%
            rename(A = lemma_left, B = lemma_right)
        results <- bind_rows(results, miss_rows)
    }
}

# get cleaned output, with removed self-projection
out <- results |> select( subspace, A_name, B_name, K_name, A_pct, B_pct ) |>
    filter( abs( A_pct - B_pct ) < 100 )

# helper: format to exactly one decimal, fixing tiny -0.0 cases
fmt1 <- function(x) {
    x[abs(x) < 1e-12] <- 0
    sprintf("%.1f", x)   # returns character like "70.0"
}

# format A_pct / B_pct as strings with one decimal
out_fmt <- out |>
    dplyr::mutate(
        A_pct = fmt1(A_pct),
        B_pct = fmt1(B_pct)
    )

print( out_fmt, n = 100 )

# write to disk
readr::write_tsv( out_fmt, file = file.path( outdir, 'subspace_projections.tsv' ), quote = 'all' )


#sel1 <- out |> filter( K_name == 'γράμμα'| K_name == 'πνεῦμα' )

#print( sel1, n = 100 )


summ <- out %>%
            group_by(subspace, K_name) %>%
            summarize(
                mean_A_pct = mean( A_pct, na.rm = TRUE),
                mean_B_pct = mean( B_pct, na.rm = TRUE),
                count = n()
            ) %>%
            ungroup() 

print( summ, n = 24 )

# write to disk (tsv/csv)
readr::write_tsv( summ, file = file.path( outdir, 'subspace_projections_summarized.tsv' ), quote = 'all' )
readr::write_csv( summ, file = file.path( outdir, 'subspace_projections_summarized.csv' ), quote = 'all' )

