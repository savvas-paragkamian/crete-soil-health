# On Linux, that is on the cluster's conda R, renv installs packages from source:
# Posit's prebuilt Linux binaries are built against a stock R with libRlapack.so,
# which the conda R (external LAPACK) does not have, so they fail to load.
if (Sys.info()[["sysname"]] == "Linux") options(renv.config.ppm.enabled = FALSE)
source("renv/activate.R")
