FROM bioconductor/bioconductor_docker:RELEASE_3_24

WORKDIR /home/rstudio

COPY --chown=rstudio:rstudio . /home/rstudio/

# Dependencies from the Bioconductor 3.24 repositories (Suggests included, so
# the vignette can run). BiocParallel 1.48 does not compile with BH >= 1.90
# (Boost headers), so BH is pinned first to the version it was written for;
# BiocManager then uses the binaries of the Bioconductor container when it can.
RUN Rscript -e "install.packages('remotes')" && \
    Rscript -e "remotes::install_version('BH', '1.87.0-1', upgrade = 'never')" && \
    Rscript -e "BiocManager::install(remotes::local_package_deps('.', dependencies = TRUE), ask = FALSE, update = FALSE)" && \
    Rscript -e "stopifnot(all(vapply(remotes::local_package_deps('.', dependencies = TRUE), requireNamespace, logical(1), quietly = TRUE)))"

# Build the package with its vignette (downloads the workshop data) and install it.
RUN R CMD build . && R CMD INSTALL SpatialSplicingWorkshop_*.tar.gz && rm SpatialSplicingWorkshop_*.tar.gz
