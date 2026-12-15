## Installs the dependencies of the workshop (Suggests included) in the
## Bioconductor 3.24 container. Used by the Dockerfile.
install.packages("remotes")

## BiocParallel 1.48 does not compile with BH >= 1.90 (Boost headers):
## pin BH to the version it was written for.
remotes::install_version("BH", "1.87.0-1", upgrade = "never")

deps <- remotes::local_package_deps(".", dependencies = TRUE)
deps <- setdiff(deps, rownames(installed.packages(priority = "base")))
## BiocManager uses the binaries of the Bioconductor container when it can.
BiocManager::install(deps, ask = FALSE, update = FALSE)

missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))
