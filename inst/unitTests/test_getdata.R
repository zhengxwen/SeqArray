###########################################################################
#
# Test seqGetData() with multiple threads
#

library(SeqArray)
library(RUnit)


# the number of variants, so a "bit1" index has several compressed blocks
.gd_n <- 400000L

# the values of 'm' data points for each storage type
.gd_values <- function(m)
{
    i <- sample(-100:100, m, TRUE)
    zero <- i
    zero[sample.int(m, m %/% 2L)] <- 0L
    r <- round(rnorm(m), 2L)
    r[sample.int(m, 100L)] <- NA
    s <- sample(c("", "NA", "abc", "\u00e9t\u00e9", strrep("xyz", 20L)), m, TRUE)
    list(
        int8 = list(i, "int8"), int32 = list(i, "int32"),
        int64 = list(i*1e9, "int64"), uint32 = list((i + 100L)*2e7, "uint32"),
        vl_int = list(i, "vl_int"), bit1 = list(abs(i) %% 2L, "bit1"),
        bit3 = list(abs(i) %% 8L, "bit3"), sp_int = list(zero, "sp.int32"),
        sp_real = list(as.double(zero), "sp.real32"),
        float32 = list(r, "float32"), float64 = list(r, "float64"),
        packed = list(r, "packedreal16"), string = list(s, "string"),
        cstring = list(s, "cstring"),
        logical = list(sample(c(TRUE, FALSE, NA), m, TRUE), "logical"),
        factor = list(factor(sample(c("a", "b", NA), m, TRUE)), "int32")
    )
}

# create a GDS file with many compressed blocks; if 'damage' is the name of a
#   variable, the data of the variable are damaged
.gd_create <- function(fn, type=NULL, damage=NULL)
{
    set.seed(1000L)
    n <- .gd_n
    rng <- NULL
    f <- createfn.gds(fn)
    on.exit(closefn.gds(f))
    put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(f$root, "FileVersion", "v1.0")
    add <- function(node, name, val, storage=storage.mode(val),
        compress="ZIP_RA:16K", ...)
    {
        sync.gds(f)
        st <- file.size(fn)
        suppressWarnings(add.gdsn(node, name, val, storage=storage,
            compress=compress, closezip=TRUE, ...))
        sync.gds(f)
        if (identical(name, damage)) rng <<- c(st, file.size(fn))
    }
    addfolder.gdsn(f, "description")
    addfolder.gdsn(f, "genotype")
    add.gdsn(f, "sample.id", c("S1", "S2"))
    add(f, "variant.id", seq_len(n))
    add(f, "position", seq_len(n))
    add(f, "chromosome", rep("1", n))
    add(f, "allele", sample(c("A,C", "G,T", "AC,GTT"), n, TRUE))
    nd <- addfolder.gdsn(f, "annotation")
    add(nd, "id", paste0("rs", sample.int(n)))
    add(nd, "qual", runif(n), "float32")
    add(nd, "filter", factor(sample(c("PASS", "q10"), n, TRUE)), "int32")
    info <- addfolder.gdsn(nd, "info")

    # without an index, with the index of 0 and 1, and with any index
    p <- if (is.null(damage)) 0.5 else 0.3  # not compressible if 0.5
    idx <- list(no=rep(1L, n), bit=rbinom(n, 1L, p),
        int=sample(c(0L, 1L, 3L), n, TRUE))
    for (nm in names(idx))
    {
        v <- .gd_values(sum(idx[[nm]]))
        if (!is.null(type)) v <- v[type]
        for (s in names(v))
        {
            add(info, paste0(nm, "_", s), v[[s]][[1L]], v[[s]][[2L]])
            if (nm != "no")
            {
                add(info, paste0("@", nm, "_", s), idx[[nm]],
                    if (nm == "bit") "bit1" else "int32", visible=FALSE)
            }
        }
    }
    if (is.null(type))
    {
        # matrices, and the data which should be read with one thread
        v <- idx$int
        add(info, "no_mat", matrix(seq_len(2L*n), nrow=2L))
        add(info, "int_mat", matrix(seq_len(2L*sum(v)), nrow=2L))
        add(info, "@int_mat", v, visible=FALSE)
        add(info, "no_zip", v, compress="ZIP")
        add(info, "no_one_block", v, compress="ZIP_RA:8M")
        add(info, "no_raw", v, compress="")
    }
    on.exit()
    closefn.gds(f)

    if (!is.null(damage))
    {
        # damage the blocks which are not the first ones read by the main
        #   thread; try another place if the structure of the file is damaged
        b <- readBin(fn, "raw", file.size(fn))
        for (w in c(0.3, 0.1, 0.05, 0.02, 0.01))
        {
            i <- round(rng[1L] + diff(rng) * c(0.6, 0.6 + w))
            b2 <- b
            b2[i[1L]:i[2L]] <- as.raw(0xFF)
            writeBin(b2, fn)
            f <- tryCatch(openfn.gds(fn), error=function(e) NULL)
            if (!is.null(f)) break
        }
        closefn.gds(f)
    }
    invisible()
}

# the number of files opened by the process, NA if it is not available; the
#   files opened by the additional threads are not listed in showfile.gds()
.gd_num_file <- function()
{
    if (dir.exists("/dev/fd")) length(dir("/dev/fd")) else NA_integer_
}


test_getdata_nthread <- function()
{
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    .gd_create(fn)
    n <- .gd_n
    # no warning when one thread is used
    old <- options(warn=2L)
    on.exit(options(old), add=TRUE)

    f <- openfn.gds(fn)
    nm <- ls.gdsn(index.gdsn(f, "annotation/info"))
    closefn.gds(f)
    nm <- c("variant.id", "allele", "annotation/id", "annotation/qual",
        "annotation/filter", "position", "chromosome", "$ref", "$alt",
        "$num_allele", paste0("annotation/info/", nm),
        "annotation/info/@bit_int8", "annotation/info/@int_int8")
    set.seed(100L)
    sel <- list(all=seq_len(n), none=integer(), run=100001:160000,
        sparse=sort(sample.int(n, 20L)), one=n)
    # .useraw, .padNA, .tolist
    opt <- list(list(FALSE, TRUE, FALSE), list(FALSE, FALSE, FALSE),
        list(FALSE, FALSE, NA), list(TRUE, TRUE, FALSE), list(NA, TRUE, NA),
        list(TRUE, FALSE, TRUE))

    # open the file each time, so the indices are loaded again
    run <- function(nthread, k)
    {
        # to save time, all variants are only used in the first two, and no list
        #   for each of many variants
        if (!isFALSE(k[[1L]]) || !isFALSE(k[[3L]])) sel$all <- NULL
        if (isTRUE(k[[3L]])) sel$run <- NULL
        f <- seqOpen(fn)
        on.exit(seqClose(f))
        lapply(sel, function(i)
        {
            seqSetFilter(f, variant.sel=i, verbose=FALSE)
            sapply(nm, function(v) seqGetData(f, v, .useraw=k[[1L]],
                .padNA=k[[2L]], .tolist=k[[3L]], nthread=nthread),
                simplify=FALSE)
        })
    }
    num_file <- .gd_num_file()
    for (k in opt)
    {
        v1 <- run(1L, k)
        for (nt in c(2L, 3L, 8L))
        {
            v <- run(nt, k)
            for (s in names(v1))
            {
                for (i in names(v1[[s]]))
                {
                    checkIdentical(v1[[s]][[i]], v[[s]][[i]],
                        paste("nthread:", nt, s, i, paste(k, collapse=",")))
                }
            }
        }
    }
    checkIdentical(.gd_num_file(), num_file, "nthread: no file is open")

    # check the values with the original data
    f <- seqOpen(fn)
    on.exit(seqClose(f), add=TRUE)
    checkIdentical(seqGetData(f, "variant.id", nthread=8L), seq_len(n))
    s <- seqGetData(f, "allele", nthread=8L)
    checkIdentical(s, read.gdsn(index.gdsn(f, "allele")))
    checkIdentical(seqGetData(fn, "allele", nthread=2L), s,
        "nthread: the input is a file name")
    # multiple variables
    v <- c(a="annotation/info/bit_int32", b="annotation/info/no_string")
    checkIdentical(seqGetData(f, v), seqGetData(f, v, nthread=3L))

    # invalid arguments
    for (nt in list(0L, NA, "2", 1:2, Inf, NULL))
    {
        checkException(seqGetData(f, "variant.id", nthread=nt), silent=TRUE)
    }

    invisible()
}


test_getdata_nthread_not_readonly <- function()
{
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    .gd_create(fn, c("int32", "string"))
    old <- options(warn=2L)
    on.exit(options(old), add=TRUE)

    nm <- c("variant.id", "annotation/info/bit_int32",
        "annotation/info/no_string")
    v <- seqGetData(fn, nm)
    f <- seqOpen(fn, readonly=FALSE)
    on.exit(seqClose(f), add=TRUE, after=FALSE)
    checkIdentical(seqGetData(f, nm, nthread=8L), v,
        "nthread: file not read-only")

    invisible()
}


test_getdata_nthread_damaged <- function()
{
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    # numeric data, strings, a factor and an index
    for (nm in c("bit_float64", "no_string", "no_factor", "@bit_int32"))
    {
        .gd_create(fn, c("int32", "float64", "string", "factor"), damage=nm)
        v <- paste0("annotation/info/", sub("@", "", nm, fixed=TRUE))
        for (nt in c(1L, 8L))
        {
            num_file <- .gd_num_file()
            f <- seqOpen(fn)
            num_file2 <- .gd_num_file()
            for (i in 1:3)
            {
                checkException(seqGetData(f, v, nthread=nt), silent=TRUE,
                    paste("nthread: damaged", nm, nt))
            }
            checkIdentical(.gd_num_file(), num_file2,
                paste("nthread: files closed after an error,", nm, nt))
            # the others can still be read
            checkIdentical(seqGetData(f, "variant.id", nthread=nt),
                seq_len(.gd_n), paste("nthread: after an error,", nm, nt))
            seqClose(f)
            checkIdentical(.gd_num_file(), num_file,
                paste("nthread: no file is open,", nm, nt))
        }
        unlink(fn)
    }

    invisible()
}
