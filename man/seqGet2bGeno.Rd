\name{seqGet2bGeno}
\alias{seqGet2bGeno}
\title{Get packed genotypes}
\description{
    Gets a RAW matrix of genotypes in a packed 2-bit format.
}
\usage{
seqGet2bGeno(gdsfile, samp_by_var=TRUE, ext_nbyte=0L, parallel=FALSE,
    verbose=FALSE, nthread=1L)
}
\arguments{
    \item{gdsfile}{a \code{\link{SeqVarGDSClass}} object or a GDS file name}
    \item{samp_by_var}{if \code{TRUE}, return a sample-by-variant matrix;
        otherwise, return a variant-by-sample matrix}
    \item{ext_nbyte}{additional \code{ext_nbyte} row(s) with missing genotypes}
    \item{parallel}{\code{FALSE} (serial processing), \code{TRUE} (multicore
        processing), numeric value or other value; \code{parallel} is passed
        to the argument \code{cl} in \code{\link{seqParallel}}, see
        \code{\link{seqParallel}} for more details.}
    \item{verbose}{if \code{TRUE}, show progress information; no progress is
        shown if \code{nthread > 1}}
    \item{nthread}{the number of threads in the current R process, \code{1L}
        by default; it should be 1 if \code{parallel} is used. Compared with
        \code{parallel}, no other R process is needed and the output matrix is
        filled directly. See \code{\link{seqGetData}} for when only one thread
        is used}
}
\value{
    Return a RAW matrix.
}
\details{
    If \code{samp_by_var=TRUE}, the function returns a sample-by-variant RAW
matrix (nrow = \code{ceiling(# of samples / 4)}); otherwise, it returns a
variant-by-sample RAW matrix (nrow = \code{ceiling(# of variants / 4)}). The
RAW matrix consists of a 2-bit array, with 0, 1 and 2 for dosage, and 3 for
missing genotype.
}

\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqGetData}}
}

\examples{
# open a GDS file
f <- seqOpen(seqExampleFileName("gds"))

str(seqGet2bGeno(f))

str(seqGet2bGeno(f, samp_by_var=FALSE))

# close the GDS file
seqClose(f)
}

\keyword{gds}
\keyword{sequencing}
\keyword{genetics}
