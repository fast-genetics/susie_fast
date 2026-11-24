# A stage-1 chunk that was stopped (time limit or memory of the job) leaves its finished regions
# in a checkpoint, stock_<chunk>.rds.part. This turns every such checkpoint into a chunk file
# holding the regions that were finished, so that stage 2 can compare them. Regions the chunk
# never finished are not part of the campaign. Run it only when no stage-1 job is running.
#
# Usage: Rscript 03b_finalise_partial.R <stock_dir>
stock_dir <- commandArgs(trailingOnly = TRUE)[1]
parts <- list.files(stock_dir, "^stock_[0-9]+\\.rds\\.part$", full.names = TRUE)
parts <- parts[!file.exists(sub("\\.part$", "", parts))]
n <- vapply(parts, function(f) {
    res <- unname(readRDS(f))
    out <- sub("\\.part$", "", f)
    saveRDS(res, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)
    length(res)
}, 0L)
cat(sprintf("%d partial chunks finalised, %d regions\n", length(parts), sum(n)))
