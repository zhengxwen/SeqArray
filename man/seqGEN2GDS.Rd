\name{seqGEN2GDS}
\alias{seqGEN2GDS}
\title{Convert Oxford GEN Format to SeqArray Format}
\description{
    Converts Oxford GEN files (e.g., the output of IMPUTE2) to a SeqArray GDS
file, with genotype calls, dosages and genotype probabilities.
}
\usage{
seqGEN2GDS(gen.fn, sample.fn, out.fn, chr.code=NULL,
    import=c("GT", "DS", "GP"), call.threshold=0.9, storage.option="LZMA_RA",
    optimize=TRUE, digest=TRUE, verbose=TRUE)
}
\arguments{
    \item{gen.fn}{the file name(s) of GEN format, or gzip-compressed files
        (e.g., \code{.gen.gz}); all files should have the same samples}
    \item{sample.fn}{the file name of the sample file; if \code{NULL}, the
        sample IDs are 1, 2, ..., and the number of samples is determined from
        the first line of \code{gen.fn[1]}}
    \item{out.fn}{the file name, output a file of SeqArray format}
    \item{chr.code}{\code{NULL} or a vector of chromosome codes with the same
        length as \code{gen.fn}, used as the chromosome of all variants in
        each file; \code{NA} or \code{NULL} to use the chromosome in the GEN
        file, see details}
    \item{import}{the variables to be imported: \code{"GT"} for genotype
        calls, \code{"DS"} for dosages and \code{"GP"} for genotype
        probabilities; any one of them alone (e.g., \code{import="DS"}) or
        any combination (e.g., \code{import=c("GT", "DS")}) can be used, and
        all of them are imported by default}
    \item{call.threshold}{applicable when \code{"GT"} is imported, the
        genotype with the largest probability is called if the probability
        is greater than or equal to the threshold, otherwise it is missing}
    \item{storage.option}{specify the storage and compression options,
        \code{"LZMA_RA"} to use LZMA compression algorithm with higher
        compression ratio compared to \code{"ZIP_RA"}; if it is a character,
        DS and GP are stored as \code{"packedreal16"} with a precision of
        0.0001}
    \item{optimize}{if \code{TRUE}, optimize the access efficiency by calling
        \code{\link[gdsfmt]{cleanup.gds}}}
    \item{digest}{a logical value (TRUE/FALSE) or a character ("md5", "sha1",
        "sha256", "sha384" or "sha512"); add hash codes to the GDS file if TRUE
        or a digest algorithm is specified}
    \item{verbose}{if \code{TRUE}, show information}
}
\details{
    Each line of a GEN file is a biallelic variant with 5 leading columns,
SNP ID, rsID, position, allele A and allele B, followed by three
probabilities P(AA), P(AB) and P(BB) for each sample. Allele A is used as the
reference allele. A GEN file with an additional chromosome column at the
beginning (6 leading columns) is detected according to the number of samples.
Columns can be separated by spaces or tabs.

    The chromosome is \code{chr.code[i]} if it is not \code{NA}; otherwise,
it is from the first column of a GEN file with 6 leading columns, or it is
the text before \code{":"} in the SNP ID (e.g., \code{CHROM:POS_REF_ALT} used
by bcftools) if there are 5 leading columns.

    The sample file has a header line (e.g., \code{ID_1 ID_2 missing}), and
an optional second line of variable types (e.g., \code{0 0 0 D}) since SNPTEST
v2. The sample IDs are \code{ID_2} (or \code{ID_1-ID_2} if \code{ID_2} is not
unique), and the other columns are stored in \code{sample.annotation}.

    If the three probabilities of a sample are all zero, the genotype, dosage
and probabilities of the sample are missing. The dosage of allele B is
P(AB) + 2*P(BB) in \code{annotation/format/DS}, the probabilities are stored
in \code{annotation/format/GP}, and the SNP ID is stored in
\code{annotation/info/SNPID}.
}
\value{
    Return the file name of SeqArray file with an absolute path.
}

\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqVCF2GDS}}, \code{\link{seqBED2GDS}},
    \code{\link{seqSNP2GDS}}
}

\examples{
# a GEN file with 2 variants and 3 samples
gen.fn <- tempfile(fileext=".gen")
writeLines(c(
    "--- rs1 100 A G 0.95 0.05 0 0 0 0 0.1 0.2 0.7",
    "snp2 rs2 200 C T 0 0.02 0.98 0.3 0.6 0.1 0.9 0.1 0"), gen.fn)
samp.fn <- tempfile(fileext=".sample")
writeLines(c("ID_1 ID_2 missing", "0 0 0", "s1 s1 0", "s2 s2 0", "s3 s3 0"),
    samp.fn)

seqGEN2GDS(gen.fn, samp.fn, "tmp.gds", chr.code=1)

f <- seqOpen("tmp.gds")
seqGetData(f, "$dosage_alt")
seqGetData(f, "annotation/format/DS")
seqClose(f)

# import dosages only
seqGEN2GDS(gen.fn, samp.fn, "tmp_ds.gds", chr.code=1, import="DS",
    verbose=FALSE)
f <- seqOpen("tmp_ds.gds")
seqGetData(f, "annotation/format/DS")
seqClose(f)

# import genotype calls only, with a lower call threshold
seqGEN2GDS(gen.fn, samp.fn, "tmp_gt.gds", chr.code=1, import="GT",
    call.threshold=0.6, verbose=FALSE)
f <- seqOpen("tmp_gt.gds")
seqGetData(f, "$dosage_alt")
seqClose(f)

# remove the temporary files
unlink(c(gen.fn, samp.fn, "tmp.gds", "tmp_ds.gds", "tmp_gt.gds"), force=TRUE)
}

\keyword{gds}
\keyword{sequencing}
\keyword{genetics}
