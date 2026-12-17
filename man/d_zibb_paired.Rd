\name{d_zibb_dgu_paired}
\alias{d_zibb_dgu_paired}
\docType{data}
\title{Simulated Ig gene usage data}

\description{
A small example of paired-sample IRRs with these features:

  \itemize{
    \item 3 conditions
    \item 6 individuals with one IRRs per condition
    \item 9 Ig genes
  }
This dataset was simulated from zero-inflated beta-binomial (ZIBB) 
distribution. Simulation code is available in inst/scripts/d_zibb_dgu_paired.R
}

\usage{
data("d_zibb_dgu_paired", package = "IgGeneUsage")
}

\format{
A data frame with columns:  
\itemize{
  \item "individual_id"
  \item "condition"
  \item "gene_name"
  \item "gene_name_count"
}
This format is accepted by IgGeneUsage.
}
\source{
Simulation code is provided in inst/scripts/d_zibb_dgu_paired.R
}
\examples{
data("d_zibb_dgu_paired", package = "IgGeneUsage")
head(d_zibb_dgu_paired)
}
\keyword{d_zibb_dgu_paired}