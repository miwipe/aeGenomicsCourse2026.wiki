```R
suppressPackageStartupMessages({
  library(readr)    # read_tsv()
  library(dplyr)    # filter(), mutate(), arrange()
  library(tidyr)    # pivot_longer()
  library(ggplot2)  # all plotting
  library(scales)   # comma() -- nicer number formatting on axes
})

# -----------------------------------------------------------------------------
# House style: muted, distinguishable palette + theme_bw everywhere, plus a
# dedicated green/red pair for "good" vs "bad" so that colour always means
# the same thing throughout this whole course, not just this one script.
# -----------------------------------------------------------------------------
course_palette    <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B2", "#937860")
HIGHLIGHT_COLOURS <- c(good = "#55A868", bad = "#C44E52")
course_theme      <- theme_bw(base_size = 12)

# =============================================================================
# 1. LOAD THE DATA
# =============================================================================
refstats_path <- "PRI-TJPGK-CATN-26-28.refstats"
taxstats_path <- "PRI-TJPGK-CATN-26-28.genus.taxstats"

# Fail fast with a clear message rather than a confusing error later, if
# either input file isn't where we expect.
if (!file.exists(refstats_path)) stop("Can't find '", refstats_path, "' — run unicorn refstats first.")
if (!file.exists(taxstats_path)) stop("Can't find '", taxstats_path, "' — run unicorn taxstats --rank genus first.")

refstats <- read_tsv(refstats_path, show_col_types = FALSE)
taxstats_genus <- read_tsv(taxstats_path, show_col_types = FALSE)
names(taxstats_genus) <- sub("^#?[0-9]+:", "", names(taxstats_genus))

message("Loaded ", nrow(refstats), " references from refstats and ",
        nrow(taxstats_genus), " genera from taxstats.")

# =============================================================================
# =============================================================================
# PART A -- EXPLORE FIRST, NO HIGHLIGHTING
#
# Just look at these. For each plot, ask yourself: does anything stand
# out as obviously trustworthy (lots of reads, high breadth, high ANI,
# even coverage) or obviously shaky (the opposite)? Note down a genus
# name and a reference Id for each before moving on to Part B below.
# =============================================================================
# =============================================================================

# -----------------------------------------------------------------------------
# A1. Read-count distribution across genera
#
# Each point is one genus. The small vertical jitter only prevents points with
# similar read counts from completely overlapping; the y-position has no
# biological meaning.
# -----------------------------------------------------------------------------
p_genus_reads <- ggplot(taxstats_genus, aes(x = num_reads, y = 0)) +
  geom_jitter(colour = course_palette[1], alpha = 0.6, size = 2,
              width = 0, height = 0.08) +
  scale_x_log10(labels = comma) +
  scale_y_continuous(NULL, breaks = NULL) +
  labs(title = "Read-count distribution across genera",
       x = "Reads assigned to genus (log scale)") +
  course_theme

print(p_genus_reads)
ggsave("A_genus_reads_scatter.png", p_genus_reads, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A2. Reads vs. breadth of coverage across genera
# -----------------------------------------------------------------------------
p_genus_breadth <- ggplot(taxstats_genus, aes(x = num_reads, y = breath_cov)) +
  geom_point(colour = course_palette[3], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. breadth of coverage, per genus",
       x = "Reads assigned to genus (log scale)", y = "Breadth of coverage") +
  course_theme

print(p_genus_breadth)
ggsave("A_genus_breadth_scatter.png", p_genus_breadth, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A3. Reads vs. mean ANI across genera
# -----------------------------------------------------------------------------
p_genus_ani <- ggplot(taxstats_genus, aes(x = num_reads, y = mean_alnani)) +
  geom_point(colour = course_palette[5], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. mean alignment identity (ANI), per genus",
       x = "Reads assigned to genus (log scale)", y = "Mean ANI (%)") +
  course_theme

print(p_genus_ani)
ggsave("A_genus_ani_scatter.png", p_genus_ani, width = 7, height = 5, dpi = 300)

message("Part A, genus plots done. Look them over before continuing.")

# -----------------------------------------------------------------------------
# A4. Read-count distribution across references
#
# Each point is one reference. As above, the vertical jitter only makes
# overlapping points visible.
# -----------------------------------------------------------------------------
p_ref_n_reads <- ggplot(refstats, aes(x = n_reads, y = 0)) +
  geom_jitter(colour = course_palette[1], alpha = 0.6, size = 2,
              width = 0, height = 0.08) +
  scale_x_log10(labels = comma) +
  scale_y_continuous(NULL, breaks = NULL) +
  labs(title = "Read-count distribution across references",
       x = "Reads aligned to reference (log scale)") +
  course_theme

print(p_ref_n_reads)
ggsave("A_ref_n_reads_scatter.png", p_ref_n_reads, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A5. Reads vs. breadth of coverage across references
# -----------------------------------------------------------------------------
p_ref_breadth <- ggplot(refstats, aes(x = n_reads, y = breath_cov)) +
  geom_point(colour = course_palette[3], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. breadth of coverage, per reference",
       x = "Reads aligned to reference (log scale)", y = "Breadth of coverage") +
  course_theme

print(p_ref_breadth)
ggsave("A_ref_breadth_scatter.png", p_ref_breadth, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A6. Reads vs. m_cov: mean depth across the whole reference
# -----------------------------------------------------------------------------
p_ref_m_cov <- ggplot(refstats, aes(x = n_reads, y = m_cov)) +
  geom_point(colour = course_palette[4], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  labs(title = "Reads vs. mean coverage, per reference",
       x = "Reads aligned to reference (log scale)", y = "Mean coverage, m_cov (log scale)") +
  course_theme

print(p_ref_m_cov)
ggsave("A_ref_m_cov_scatter.png", p_ref_m_cov, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A7. Reads vs. m_alnani: mean alignment identity to this reference
# -----------------------------------------------------------------------------
p_ref_m_alnani <- ggplot(refstats, aes(x = n_reads, y = m_alnani)) +
  geom_point(colour = course_palette[5], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. mean alignment identity, per reference",
       x = "Reads aligned to reference (log scale)", y = "Mean ANI, m_alnani (%)") +
  course_theme

print(p_ref_m_alnani)
ggsave("A_ref_m_alnani_scatter.png", p_ref_m_alnani, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A8. Reads vs. gini: how evenly coverage is spread across the reference.
# Low Gini =
# even coverage (good). High Gini = a few positions dominate the depth
# (suspicious -- often a repeat region or artifact).
# -----------------------------------------------------------------------------
p_ref_gini <- ggplot(refstats, aes(x = n_reads, y = gini)) +
  geom_point(colour = course_palette[6], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. coverage evenness, per reference",
       x = "Reads aligned to reference (log scale)", y = "Gini (low = even coverage)") +
  course_theme

print(p_ref_gini)
ggsave("A_ref_gini_scatter.png", p_ref_gini, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# A9. Reads vs. tad80: end-bias toward the reference's ends
# -----------------------------------------------------------------------------
p_ref_tad80 <- ggplot(refstats, aes(x = n_reads, y = tad80)) +
  geom_point(colour = course_palette[2], alpha = 0.6, size = 2) +
  scale_x_log10(labels = comma) +
  labs(title = "Reads vs. end bias, per reference",
       x = "Reads aligned to reference (log scale)", y = "tad80") +
  course_theme

print(p_ref_tad80)
ggsave("A_ref_tad80_scatter.png", p_ref_tad80, width = 7, height = 5, dpi = 300)

message("Part A done -- 9 plots written (A_*.png). Go pick a good and a ",
        "bad genus name (from taxstats_genus$name) and a good and a bad ",
        "reference Id (from refstats$Id), then fill them in below.")
```