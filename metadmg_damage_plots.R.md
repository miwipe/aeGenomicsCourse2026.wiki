```R
# =============================================================================
# metadmg_damage_plots.R
#
# Course script -- Day 2, Part D.
#
# Plots the C->T damage decay curve (5' end only) and fragment
# length distribution for a LIST of genera you name up front, from
# metaDMG's aggregate output, for the Day 1 sample PRI-TJPGK-CATN-26-28.
# Any number of genera works -- one, two, or a dozen.
#
# Meant to be opened and run in RStudio, in the same folder as its inputs:
#   PRI-TJPGK-CATN-26-28.sort.alnfilt.agg.stat.gz   (metaDMG aggregate output)
#   <name>.fraglen.txt                          (per-genus fragment lengths --
#                                                 see Section 3 below for the
#                                                 samtools/awk commands that
#                                                 build these files)
# =============================================================================

suppressPackageStartupMessages({
  library(readr)    # read_tsv()
  library(dplyr)    # filter(), mutate(), select()
  library(tidyr)    # pivot_longer() / pivot_wider()
  library(ggplot2)  # all plotting
  library(scales)   # percent_format() -- axis labels like "12%" instead of "0.12"
})

# -----------------------------------------------------------------------------
# LIST YOUR GENERA HERE.
#
# Every entry must match a value in the aggregate table's `name` column
# exactly (case-sensitive), AND match the genus name used to build
# <name>.fraglen.txt (Section 3 below shows the exact commands for that).
# As many or as few as you like -- the rest of the script doesn't care.
# -----------------------------------------------------------------------------
GENERA_TO_PLOT <- c("g__Ursus")

# -----------------------------------------------------------------------------
# House style: muted, distinguishable palette + theme_bw, same as the rest
# of this course. rep_len() recycles the 6-colour palette if you list more
# than 6 genera, rather than erroring.
# -----------------------------------------------------------------------------
course_palette <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B2", "#937860")
course_theme   <- theme_bw(base_size = 12)

if (length(GENERA_TO_PLOT) == 0) {
  stop("Add at least one genus name to GENERA_TO_PLOT near the top of this script.")
}

GENUS_COLOURS <- setNames(rep_len(course_palette, length(GENERA_TO_PLOT)), GENERA_TO_PLOT)

# =============================================================================
# 1. LOAD THE AGGREGATE TABLE AND PULL OUT THE CHOSEN GENERA
#
# metaDMG's own columns (real header) -- this script only reads THIS file,
# so only these columns are available here. In particular, there is no
# `mean_alnani` or `duplicity` in metaDMG's own output -- those live in
# Unicorn's taxstats instead. If you want a "looks ancient" check that
# combines both tools' evidence, that's exactly what the Day 2, Part E
# merge + explore_filters.R (Part F) are for.
#
#   taxid  name  rank  nalign  nreads  mean_rlen  var_rlen  mean_gc
#   var_gc  mean_dust  var_dust  mean_nspec  var_nspec  lca  taxa_path
#   A  q  c  phi  llh  ncall  sigmaD_old  Zfit_old  sigmaD_new  Zfit_new
#   A_b  q_b  c_b  phi_b  A_CI_l  A_CI_h  q_CI_l  q_CI_h  c_CI_l  c_CI_h
#   phi_CI_l  phi_CI_h
#   fwK0..fwK14, fwN0..fwN14, fwf0..fwf14, fwdx0..fwdx14, fwdxConf0..fwdxConf14
#     (forward strand / 5' end, one block of 5 columns per position, 0-14)
#   bwK0..bwK14, bwN0..bwN14, bwf0..bwf14, bwdx0..bwdx14, bwdxConf0..bwdxConf14
#     (backward strand / 3' end, same layout)
#
# `Zfit_new` is the current fit-confidence column (there's also an older
# `Zfit_old`, kept for comparison/back-compatibility in metaDMG's output).
# =============================================================================
agg_path <- "PRI-TJPGK-CATN-26-28.sort.alnfilt.agg.stat.gz"

if (!file.exists(agg_path)) {
  stop("Can't find '", agg_path, "' -- run metaDMG-cpp aggregate first (Day 2, Part D).")
}

md <- read_tsv(agg_path, show_col_types = FALSE)

# Keep only the rows whose `name` matches one of the genera we listed.
target_rows <- md |> filter(name %in% GENERA_TO_PLOT)

# If a genus name was typed wrong (or just isn't in this sample), tell the
# user exactly what IS available, rather than a silent empty plot later.
missing <- setdiff(GENERA_TO_PLOT, target_rows$name)
if (length(missing) > 0) {
  available <- md |> distinct(name) |> pull(name) |> head(20)
  warning(
    "No row matched: ", paste(missing, collapse = ", "), ".\n",
    "First 20 genera actually present:\n  ", paste(available, collapse = ", ")
  )
}

if (nrow(target_rows) == 0) stop("None of GENERA_TO_PLOT were found in '", agg_path, "'.")

# =============================================================================
# 2. DAMAGE DECAY CURVES -- 5' END ONLY, EVERY LISTED GENUS
#
# The aggregate table stores the 5' damage-decay curve "wide": one column
# per position -- fwdx0, fwdx1, ... fwdx14 (observed C->T frequency;
# position 0 is the very first base) and fwf0, fwf1, ... (the model's
# fitted frequency). The backward-strand bw* columns describing the 3' end
# are intentionally ignored. To plot the 5' curve with ggplot, we first
# reshape the forward columns into long format.
# =============================================================================
damage_long <- target_rows |>
  # Keep only the identifying column and the forward-strand fwdx*/fwf*
  # columns. No backward-strand (3' end) columns are selected.
  select(name, matches("^fwdx[0-9]+$"), matches("^fwf[0-9]+$")) |>
  pivot_longer(cols = matches("^fw(dx|f)[0-9]+$"),
               names_to = "col", values_to = "value") |>
  mutate(
    # Pull the trailing number off column names like "fwdx7" or "fwf7" --
    # gsub("\\D", "", ...) deletes every non-digit character, leaving just
    # "7", then as.integer() converts that text to a number. Position 0 is
    # the base right at the fragment end.
    x    = as.integer(gsub("\\D", "", col)),
    # Which of the observed/fitted column families this row came from.
    type = ifelse(grepl("dx", col), "observed", "fitted")
  ) |>
  # This course's metaDMG run used --how_many 15, giving positions 0
  # through 14 (15 positions total) -- keep the plot focused on the window
  # that was actually modelled.
  filter(x <= 14) |>
  select(-col) |>
  # Now pivot back the OTHER way: instead of one row per (position, type),
  # we want one row per position with separate `observed` and `fitted`
  # columns, so geom_line()/geom_point() below can reference them
  # directly.
  pivot_wider(names_from = type, values_from = value)

p_damage <- ggplot(damage_long, aes(x = x, colour = name)) +
  geom_line(aes(y = fitted), linewidth = 1.1) +       # the smooth model curve
  geom_point(aes(y = observed), size = 2.2, alpha = 0.85) +  # the raw observed points
  scale_colour_manual(values = GENUS_COLOURS, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "5\u2032 C\u2192T damage decay",
    x = "Position from 5\u2032 fragment end", y = "C\u2192T frequency"
  ) +
  course_theme

print(p_damage)
ggsave("damage_decay_by_genus.png", p_damage, width = 7, height = 5, dpi = 300)
message("Wrote damage_decay_by_genus.png")

# -----------------------------------------------------------------------------
# Console "does this look ancient?" summary for every listed genus, using
# ONLY what metaDMG's own output actually provides (nreads, A, Zfit_new).
# For a fuller check that also weighs in Unicorn's mean_alnani and
# duplicity, use explore_filters.R (Day 2, Part F) on the merged table
# instead -- this quick version is meant for a fast first look at just the
# damage evidence.
#
# These threshold values are illustrative only -- a reasonable starting
# point for discussion, not a rule handed down from anywhere official.
# Tune them to your own data or your supervisor's conventions.
# -----------------------------------------------------------------------------
summary_tbl <- target_rows |>
  mutate(
    looks_ancient =
      nreads   >= 500  &  # enough reads to trust the estimate
      A        >= 0.10 &  # damage signal strong enough to see
      Zfit_new >= 2        # the decay curve fit the data well
  ) |>
  select(name, nreads, A, Zfit_new, looks_ancient)

cat("\nGenus summary (damage evidence only -- see note above):\n\n")
# as.data.frame() + row.names = FALSE just gives a cleaner console print
# than the default tibble output, for a table this small.
print(as.data.frame(summary_tbl), row.names = FALSE)
cat("\n")

# =============================================================================
# 3. FRAGMENT LENGTH DISTRIBUTIONS, EVERY LISTED GENUS OVERLAID
#
# Unlike the damage curve, fragment length isn't in the aggregate table --
# it has to be pulled from the reads themselves. Build one file per genus
# FIRST, from the shell (not in R), before running this section:
#
#   GENUS=<a GENERA_TO_PLOT value, e.g. Vulpes>
#
#   # 1. Find every read ID that metaDMG's LCA step assigned to this genus
#   zcat PRI-TJPGK-CATN-26-28.sort.alnfilt.lca.gz | grep "$GENUS" | cut -f1 -d: \
#     > ${GENUS}.read_ids.txt
#
#   # 2. Look those read IDs up in the BAM and print just their lengths
#   samtools view PRI-TJPGK-CATN-26-28.alnfilt.bam \
#     | awk 'NR==FNR{ids[$1]; next} $1 in ids {print length($10)}' \
#         ${GENUS}.read_ids.txt - \
#     > ${GENUS}.fraglen.txt
#
# Repeat for every genus in GENERA_TO_PLOT, then run this section.
# =============================================================================

# Build the expected filename for each listed genus, then keep only the
# ones that actually exist on disk (so this section degrades gracefully
# if you've only built some of the files so far).
fraglen_files <- setNames(paste0(GENERA_TO_PLOT, ".fraglen.txt"), GENERA_TO_PLOT)
fraglen_files <- fraglen_files[file.exists(fraglen_files)]

if (length(fraglen_files) > 0) {
  
  # Read each available fraglen file, tag it with which genus it belongs
  # to, and stack them all into one long table with bind_rows().
  fraglen_all <- bind_rows(lapply(names(fraglen_files), function(nm) {
    # Each fraglen.txt is just one number (a read length) per line, with
    # no header -- col_names = "length" names that single column for us.
    read_tsv(fraglen_files[[nm]], col_names = "length", show_col_types = FALSE) |>
      mutate(name = nm)
  }))
  
  p_frag <- ggplot(fraglen_all, aes(x = length, fill = name)) +
    # position = "identity" draws every genus's histogram in the same
    # space (rather than stacking them); alpha < 1 makes them
    # semi-transparent so overlapping regions are still visible.
    geom_histogram(binwidth = 1, position = "identity", alpha = 0.5, colour = NA) +
    scale_fill_manual(values = GENUS_COLOURS, name = NULL) +
    scale_x_continuous(limits = c(30, 150)) +
    labs(
      title = "Fragment length distribution by genus",
      x = "Fragment length (bp)", y = "Count"
    ) +
    course_theme
  
  print(p_frag)
  ggsave("fragment_length_by_genus.png", p_frag, width = 7, height = 5, dpi = 300)
  message("Wrote fragment_length_by_genus.png")
  
} else {
  
  message(
    "No fraglen.txt files found for ", paste(GENERA_TO_PLOT, collapse = ", "), " -- ",
    "build them with the samtools/awk commands in the comment above this ",
    "section, then rerun this script."
  )
  
}

message("Done.")
```