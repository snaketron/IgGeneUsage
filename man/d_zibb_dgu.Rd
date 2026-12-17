\name{d_zibb_dgu}
\alias{d_zibb_dgu}
\docType{data}
\title{Simulated Ig gene usage data}

\description{
A small example dataset that has the following features:

  \itemize{
    \item 3 conditions
    \item 5 samples per condition
    \item 8 Ig genes
  }
This dataset was simulated from zero-inflated beta-binomial (ZIBB) 
distribution. Simulation code is available in inst/scripts/d_zibb_dgu.R
}

\usage{
data("d_zibb_dgu", package = "IgGeneUsage")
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
Simulation code is provided in inst/scripts/d_zibb_dgu.R
}
\examples{
data("d_zibb_dgu", package = "IgGeneUsage")
head(d_zibb_dgu)
}
\keyword{d_zibb_dgu}
