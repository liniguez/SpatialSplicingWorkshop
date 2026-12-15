FROM bioconductor/bioconductor_docker:RELEASE_3_24

WORKDIR /home/rstudio

COPY --chown=rstudio:rstudio . /home/rstudio/

# Dependencies from the Bioconductor 3.24 repositories (Suggests included, so
# the vignette can run). BiocParallel 1.48 does not compile with BH >= 1.90
# (Boost headers), so BH is pinned first to the version it was written for;
# BiocManager then uses the binaries of the Bioconductor container when it can.
COPY --chown=rstudio:rstudio inst/scripts/install_deps.R /tmp/install_deps.R
RUN Rscript /tmp/install_deps.R

# Build the package with its vignette (downloads the workshop data) and install it.
RUN R CMD build . && R CMD INSTALL SpatialSplicingWorkshop_*.tar.gz && rm SpatialSplicingWorkshop_*.tar.gz
