\name{seqUnitCreate}
\alias{seqUnitCreate}
\alias{seqUnitSubset}
\alias{seqUnitMerge}
\alias{seqUnitSetDiff}
\title{Subset and merge the units}
\description{
    Subset, merge and set-diff the variant unit(s).
}
\usage{
seqUnitCreate(idx, desp=NULL)
seqUnitSubset(units, i)
seqUnitMerge(...)
seqUnitSetDiff(ut1, ut2, drop=TRUE)
}
\arguments{
    \item{idx}{a list of numeric indexing vectors for specifying variants}
    \item{desp}{a \code{data.frame} for annotating the variant sets}
    \item{units}{a list of units of selected variants, with S3 class
        \code{SeqUnitListClass}}
    \item{...}{\code{SeqUnitListClass} objects to be merged}
    \item{i}{a numeric or logical vector for indices specifying elements}
    \item{ut1}{a \code{SeqUnitListClass} object}
    \item{ut2}{a \code{SeqUnitListClass} object, whose variant indices will
        be removed from \code{ut1}, see details}
    \item{drop}{if \code{TRUE}, remove units that become empty after the
        set difference operation}
}
\details{
    \code{seqUnitSetDiff()}: if the units in both \code{ut1} and \code{ut2}
have names (i.e., \code{names(ut1$index)} and \code{names(ut2$index)}, e.g.,
gene names), the variants of a unit in \code{ut1} are removed if they are in
any unit of \code{ut2} with the same name; otherwise, the variants in any unit
of \code{ut2} are removed. The units from \code{\link{seqUnitSlidingWindows}}
are named by chromosomes (e.g., "chr1"), so if both \code{ut1} and \code{ut2}
are from \code{seqUnitSlidingWindows()}, all variants in \code{ut2} are removed
from \code{ut1}; but if \code{ut1} is from \code{seqUnitSlidingWindows()} and
\code{ut2} is named by genes, no variant is removed since no name is shared.
}
\value{
    The variant unit of \code{SeqUnitListClass}.
}

\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqUnitSlidingWindows}}, \code{\link{seqUnitFilterCond}}
}

\examples{
# open the GDS file
gdsfile <- seqOpen(seqExampleFileName("gds"))

# variant units via sliding windows
units <- seqUnitSlidingWindows(gdsfile)

(u1 <- seqUnitSubset(units, 1:10))
(u2 <- seqUnitSubset(units, 30:39))

seqUnitMerge(u1, u2)

seqUnitCreate(list(1:10, 20:30), data.frame(gene=c("g1", "g2")))

# set difference: remove variants in u2 from u1
seqUnitSetDiff(u1, u2)

# close the GDS file
seqClose(gdsfile)
}

\keyword{gds}
\keyword{sequencing}
\keyword{genetics}
