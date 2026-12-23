\name{seqUnloadNode}
\alias{seqUnloadNode}
\title{Unload GDS Nodes from Memory}
\description{
    Unloads the GDS nodes of variables from memory, and clears the indexing
of the variables cached by \code{\link{seqGetData}}.
}

\usage{
seqUnloadNode(gdsfile, node)
}
\arguments{
    \item{gdsfile}{a \code{\link{SeqVarGDSClass}} object}
    \item{node}{a character vector of variable names (e.g.,
        \code{"annotation/info/AA"}), a \code{\link[gdsfmt]{gdsn.class}}
        object, or a list of \code{gdsn.class} objects in \code{gdsfile}}
}
\value{
    None.
}
\details{
    The first time \code{\link{seqGetData}} reads a variable with an index
(e.g., \code{"annotation/info/@AA"} for \code{"annotation/info/AA"}), the
index is loaded and kept in memory until the file is closed, and so is the GDS
node of the variable once it has been read. When many variables are read once
each (e.g., all annotation variables for a large number of variants), calling
\code{seqUnloadNode()} after reading each variable releases this memory.

    A variable is unloaded together with its index (e.g., \code{"@AA"} for
\code{"AA"}). For a folder with \code{"data"} (e.g., \code{"genotype"},
\code{"phase"} or \code{"annotation/format/DP"}), \code{"data"} and
\code{"@data"} are unloaded; a folder without \code{"data"} cannot be unloaded.

    An unloaded node is loaded again when it is used (e.g., by
\code{\link{seqGetData}} or \code{\link[gdsfmt]{index.gdsn}}), but a
\code{gdsn.class} object obtained before unloading is no longer valid.
}

\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqGetData}}, \code{\link[gdsfmt]{unload.gdsn}}
}

\examples{
# the GDS file
(f <- seqOpen(seqExampleFileName("gds")))

x <- seqGetData(f, "annotation/info/AA")
seqUnloadNode(f, "annotation/info/AA")
# loaded again when it is used
identical(seqGetData(f, "annotation/info/AA"), x)

# a gdsn.class object, and a folder with "data"
seqUnloadNode(f, index.gdsn(f, "annotation/info/HM2"))
seqUnloadNode(f, "genotype")

# close the GDS file
seqClose(f)
}

\keyword{gds}
\keyword{sequencing}
\keyword{genetics}
