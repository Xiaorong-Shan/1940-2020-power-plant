#!/usr/bin/env Rscript
# Figure 2. R >= 4.1 with Cairo support, no add-on packages.
# From a shell use Rscript run.R. In RStudio, open the extracted folder and source run.R.
args <- commandArgs(trailingOnly = FALSE)
here <- grep("^--file=",args,value=TRUE)
if(length(here)) setwd(dirname(normalizePath(sub("^--file=","",here[1]))))
options(stringsAsFactors=FALSE, digits=15, scipen=12)
dir.create("output",showWarnings=FALSE)
read_data <- function(stem) read.csv(file.path("data",paste0(stem,".csv")),
    check.names=FALSE,na.strings=c("", "NA"),fileEncoding="UTF-8")
save_data <- function(x,stem) write.csv(x,file.path("output",paste0(stem,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
years <- seq(1940L,1990L,by=10L)
fuels <- c("Coal","Gas","Oil")
source("benchmarks.R", encoding="UTF-8")
source("coal.R", encoding="UTF-8")
source("gas_oil.R",encoding="UTF-8")
source("combine.R",encoding="UTF-8")
source("plot.R",encoding="UTF-8")
message("Figure 2 complete. See output/ for graphics, plotted data, and checks.")
