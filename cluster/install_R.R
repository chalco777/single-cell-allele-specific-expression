options(timeout=1200, repos=c(CRAN="https://cloud.r-project.org"))
lib<-Sys.getenv("R_LIBS_USER")
.libPaths(c(lib,.libPaths()))
install.packages(c("BiocManager","remotes"),lib=lib)
BiocManager::install(version="3.23",ask=FALSE,update=FALSE)
BiocManager::install("airpart",ask=FALSE,update=FALSE,lib=lib)
remotes::install_local("methods/baselines/vendor/DAESC",lib=lib,upgrade="never",dependencies=NA)
stopifnot(as.character(packageVersion("airpart"))=="1.20.0",
          as.character(packageVersion("DAESC"))=="0.1.0")
