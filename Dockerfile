FROM bioconductor/bioconductor_docker:RELEASE_3_24

WORKDIR /home/rstudio

COPY --chown=rstudio:rstudio . /home/rstudio/

# Install the workshop package with all its dependencies (Suggests included,
# so the vignette can run) and build the vignette.
RUN Rscript -e "options(repos = c(CRAN = 'https://cran.r-project.org')); BiocManager::install(ask = FALSE)"
RUN Rscript -e "options(repos = c(CRAN = 'https://cran.r-project.org')); devtools::install('.', dependencies = TRUE, build_vignettes = TRUE, repos = BiocManager::repositories())"
