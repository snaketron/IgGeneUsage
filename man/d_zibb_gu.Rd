\name{d_zibb_gu}
\alias{d_zibb_gu}
\docType{data}
\title{Simulated Ig gene usage data}

\description{
A small example dataset that has the following features:

  \itemize{
    \item 1 conditions
    \item 5 individuals (samples)
    \item 15 Ig genes
  }
This dataset was simulated from zero-inflated beta-binomial (ZIBB) 
distribution. Simulation code is available in inst/scripts/d_zibb_gu.R
}

\usage{
data("d_zibb_gu", package = "IgGeneUsage")
}

\format{
A data frame with 4 columns:  
\itemize{
  \item "individual_id"
  \item "condition"
  \item "gene_name"
  \item "gene_name_count"
}
This format is accepted by IgGeneUsage.
}
\source{
Simulation code is provided in inst/scripts/d_zibb_gu.R
}
\examples{
data("d_zibb_gu", package = "IgGeneUsage")
head(d_zibb_gu)
}
\keyword{d_zibb_gu}
