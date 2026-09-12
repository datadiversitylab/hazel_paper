# Build the operating-range guide table (tabS1): a distilled where-does-it-
# work summary from the single-shift and multi-shift power results, so a
# user can tell at a glance whether their tree is in range.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "tabS1"

single <- readRDS(manifest_paths("fig2", "inputs"))$power
multi <- readRDS(manifest_paths("fig3", "inputs"))

# for the strongest magnitude, the tree size where single-shift detection
# first reaches 0.8
strong <- single[single$lambda_ratio == max(single$lambda_ratio), ]
strong <- strong[order(strong$n), ]
size_for_power <- strong$n[which(strong$detection_rate >= 0.8)[1]]

out_tab <- data.frame(
  scenario = c("single strong shift", paste(sort(unique(multi$k)), "simultaneous shifts")),
  guidance = c(
    if (is.na(size_for_power)) "not reliably detected in tested range"
    else sprintf("reliable at >= %d tips", size_for_power),
    sapply(sort(unique(multi$k)), function(k) {
      sub <- multi[multi$k == k, ]; sub <- sub[order(sub$n), ]
      s <- sub$n[which(sub$all_recovered_rate >= 0.8)[1]]
      if (is.na(s)) "needs larger trees than tested" else sprintf("reliable at >= %d tips", s)
    })
  ), stringsAsFactors = FALSE)

utils::write.csv(out_tab, manifest_paths(ID, "output"), row.names = FALSE)
print(out_tab, row.names = FALSE)
manifest_mark_done(ID)
cat("tabS1 generated.\n")
