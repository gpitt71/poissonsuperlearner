args <- commandArgs(trailingOnly = TRUE)
request <- readRDS(args[[2L]])
.libPaths(request$lib_paths)
source(args[[1L]])
result <- tryCatch(
  list(value = do.call(request$operation, request$arguments)),
  error = function(error) list(error = conditionMessage(error))
)
saveRDS(result, args[[3L]])
