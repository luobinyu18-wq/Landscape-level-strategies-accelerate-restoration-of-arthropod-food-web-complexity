

suppressPackageStartupMessages({library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
root <- normalizePath(args[1],mustWork=TRUE)
src <- normalizePath(args[2],mustWork=TRUE)
before <- tools::md5sum(src)
raw <- read.csv(src,stringsAsFactors=FALSE)
stopifnot(identical(names(raw),c("plot_id","longitude","latitude","elevation_m")))
stopifnot(!anyDuplicated(raw$plot_id))
ids <- paste0("AG-",1:50)
e <- raw[raw$plot_id %in% ids,c("plot_id","elevation_m")]
stopifnot(nrow(e)==50L,setequal(e$plot_id,ids),!anyDuplicated(e$plot_id),
          is.numeric(e$elevation_m),all(is.finite(e$elevation_m)))
e <- e[match(ids,e$plot_id),]
stopifnot(all(e$elevation_m > 0))
dest <- file.path(root,"inputs/elevation_source.csv")
if(normalizePath(src,mustWork=TRUE)!=normalizePath(dest,mustWork=FALSE)) {
  stopifnot(file.copy(src,dest,overwrite=TRUE))
}
write.csv(e,file.path(root,"inputs/elevation.csv"),row.names=FALSE)
summary <- list(source_file=basename(src),source_md5=unname(before),source_format="CSV",
  source_range="70 records",elevation_column="elevation_m",source_rows=nrow(raw),
  selected_restored_plots=nrow(e),unmatched=0,duplicates=0,missing_elevation=0,
  excluded_reference_plots=nrow(raw)-nrow(e),elevation_range_m=range(e$elevation_m),
  coordinates_imported=FALSE,source_unchanged=identical(before,tools::md5sum(src)))
stopifnot(summary$source_unchanged)
cat(toJSON(summary,pretty=TRUE,auto_unbox=TRUE),"\n")
