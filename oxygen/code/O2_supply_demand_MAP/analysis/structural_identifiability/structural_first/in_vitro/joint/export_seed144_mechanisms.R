args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
fit <- readRDS(args[[1]])
registry <- read.delim(args[[2]], stringsAsFactors = FALSE)
mechanisms <- registry$parameter[registry$role == "Mechanism"]
stopifnot(length(mechanisms) == 14L, !anyDuplicated(mechanisms))
values <- vapply(fit$best_params[mechanisms], identity, numeric(1))
stopifnot(all(is.finite(values)), identical(names(values), mechanisms))
table <- data.frame(parameter = mechanisms, natural = sprintf("%.17g", values),
                    hexadecimal = sprintf("%a", values))
write.table(table, args[[3]], row.names = FALSE, sep = "\t", quote = FALSE)
