FROM bioconductor/bioconductor_docker:RELEASE_3_24

WORKDIR /home/rstudio

COPY --chown=rstudio:rstudio . /home/rstudio/

# Dependencies from the Bioconductor 3.24 repositories (Suggests included, so
# the vignette can run), the same way as the CI check.
RUN Rscript -e "install.packages('remotes')" && \
    Rscript -e "remotes::install_deps('.', dependencies = TRUE, upgrade = 'never', repos = BiocManager::repositories())"

# Build the package with its vignette (downloads the workshop data) and install it.
RUN R CMD build . && R CMD INSTALL SpatialSplicingWorkshop_*.tar.gz && rm SpatialSplicingWorkshop_*.tar.gz
