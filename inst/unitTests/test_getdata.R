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


# create a GDS file of genotypes with many compressed blocks, including the
#   variants which use none or more than one 2-bit entries for each allele
.gd_create_geno <- function(fn, ploidy, n=8000L, nsamp=150L)
{
    set.seed(1000L)
    f <- createfn.gds(fn)
    on.exit(closefn.gds(f))
    put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(f$root, "FileVersion", "v1.0")
    addfolder.gdsn(f, "description")
    add.gdsn(f, "sample.id", seq_len(nsamp))
    add.gdsn(f, "variant.id", seq_len(n))
    add.gdsn(f, "position", seq_len(n))
    add.gdsn(f, "chromosome", rep("1", n))
    add.gdsn(f, "allele", rep("A,C", n))
    num <- sample(0:3, n, TRUE, prob=c(0.05, 0.8, 0.1, 0.05))
    num[c(10L, n %/% 2L, n - 10L)] <- 5L
    # genotypes, 3 for missing if there is only one 2-bit entry
    g <- sample(0:3, ploidy*nsamp*sum(num), TRUE, prob=c(0.6, 0.2, 0.1, 0.1))
    nd <- addfolder.gdsn(f, "genotype")
    add.gdsn(nd, "data", array(g, c(ploidy, nsamp, sum(num))), storage="bit2",
        compress="ZIP_RA:16K", closezip=TRUE)
    add.gdsn(nd, "@data", num, storage="uint8", compress="ZIP_RA",
        closezip=TRUE, visible=FALSE)
    invisible()
}


test_genotype_nthread <- function()
{
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    num_file <- .gd_num_file()

    for (ploidy in 1:3)
    {
        .gd_create_geno(fn, ploidy)
        f <- seqOpen(fn)
        n <- 8000L
        vsel <- list(all=seq_len(n), none=integer(), run=3001:5003,
            sparse=sort(sample.int(n, 15L)), last=n)
        ssel <- list(all=1:150, some=sort(sample.int(150L, 45L)), one=7L)
        for (s in names(ssel))
        {
            for (v in names(vsel))
            {
                seqSetFilter(f, sample.sel=ssel[[s]], variant.sel=vsel[[v]],
                    verbose=FALSE)
                run <- function(nt)
                {
                    a <- list()
                    for (nm in c("genotype", "$dosage", "$dosage_alt",
                        "$dosage_alt2"))
                    {
                        for (u in c(FALSE, TRUE, NA))
                        {
                            # a warning if RAW is not sufficient
                            a[[paste(nm, u)]] <- suppressWarnings(seqGetData(f,
                                nm, .useraw=u, nthread=nt))
                        }
                    }
                    for (nm in c("$dosage_sp", "$dosage_sp2"))
                        a[[nm]] <- seqGetData(f, nm, nthread=nt)
                    a$sxv <- seqGet2bGeno(f, nthread=nt)
                    a$vxs <- seqGet2bGeno(f, samp_by_var=FALSE, ext_nbyte=1L,
                        nthread=nt)
                    a
                }
                v1 <- run(1L)
                for (nt in c(2L, 3L, 8L))
                {
                    v2 <- run(nt)
                    for (i in names(v1))
                    {
                        checkIdentical(v1[[i]], v2[[i]],
                            paste("nthread:", ploidy, s, v, i, nt))
                    }
                }
            }
        }

        # the warning when RAW is not sufficient
        seqResetFilter(f, verbose=FALSE)
        for (nt in c(1L, 8L))
        {
            w <- NULL
            withCallingHandlers(seqGetData(f, "genotype", .useraw=TRUE,
                nthread=nt), warning=function(e)
                {
                    w <<- c(w, conditionMessage(e))
                    invokeRestart("muffleWarning")
                })
            checkIdentical(unique(w),
                "RAW type may not be sufficient to store genotypes.",
                paste("nthread: a warning for RAW", nt))
        }

        # invalid arguments
        checkException(seqGet2bGeno(f, nthread=0L), silent=TRUE)
        for (p in list(0L, NA_integer_, 1:2))
            checkException(seqGet2bGeno(f, parallel=p), silent=TRUE)
        checkException(seqGet2bGeno(f, parallel=2L, nthread=2L), silent=TRUE)
        checkException(seqGet2bGeno(f, parallel=TRUE, nthread=2L), silent=TRUE)
        seqClose(f)
        unlink(fn)
    }

    # the example file
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f), add=TRUE)
    for (nm in c("genotype", "$dosage", "$dosage_alt", "$dosage_alt2",
        "$dosage_sp", "$dosage_sp2", "phase", "annotation/format/DP"))
    {
        checkIdentical(seqGetData(f, nm), seqGetData(f, nm, nthread=4L),
            paste("nthread: example,", nm))
    }
    checkIdentical(seqGet2bGeno(f), seqGet2bGeno(f, nthread=4L))
    # a number in 'parallel' is the number of threads
    for (p in list(1L, 2, 4L))
        checkIdentical(seqGet2bGeno(f), seqGet2bGeno(f, parallel=p))
    # sparse and dense matrices
    m1 <- seqGetData(f, "$dosage_alt", nthread=4L)
    m2 <- as.matrix(seqGetData(f, "$dosage_sp", nthread=4L))
    checkEquals(as.vector(m1), as.vector(m2), "nthread: sparse dosages")
    seqClose(f)
    on.exit(unlink(fn))
    checkIdentical(.gd_num_file(), num_file, "nthread: no file is open")

    invisible()
}


test_genotype_nthread_damaged <- function()
{
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    .gd_create_geno(fn, 2L)
    # damage the middle of the file, i.e., the genotypes
    b <- readBin(fn, "raw", file.size(fn))
    i <- round(length(b) * c(0.6, 0.7))
    b[i[1L]:i[2L]] <- as.raw(0xFF)
    writeBin(b, fn)

    f <- seqOpen(fn)
    on.exit(seqClose(f), add=TRUE, after=FALSE)
    num_file <- .gd_num_file()
    for (nt in c(1L, 8L))
    {
        for (nm in c("genotype", "$dosage", "$dosage_alt", "$dosage_sp"))
        {
            checkException(seqGetData(f, nm, nthread=nt), silent=TRUE,
                paste("nthread: damaged", nm, nt))
        }
        checkException(seqGet2bGeno(f, nthread=nt), silent=TRUE,
            paste("nthread: damaged seqGet2bGeno()", nt))
        checkIdentical(.gd_num_file(), num_file,
            paste("nthread: files closed after an error", nt))
    }
    # the genotypes which are not damaged
    seqSetFilter(f, variant.sel=1:100, verbose=FALSE)
    checkIdentical(seqGetData(f, "$dosage"), seqGetData(f, "$dosage",
        nthread=8L), "nthread: after an error")

    invisible()
}


test_phase_format_nthread <- function()
{
    set.seed(1000L)
    n <- 4000L
    nsamp <- 40L
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    num_file <- .gd_num_file()

    # create a GDS file with many compressed blocks
    f <- createfn.gds(fn)
    on.exit(closefn.gds(f), add=TRUE, after=FALSE)
    add <- function(node, name, val, storage, ...)
    {
        suppressWarnings(add.gdsn(node, name, val, storage=storage,
            compress="ZIP_RA:16K", closezip=TRUE, ...))
    }
    put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(f$root, "FileVersion", "v1.0")
    addfolder.gdsn(f, "description")
    add.gdsn(f, "sample.id", seq_len(nsamp))
    add.gdsn(f, "variant.id", seq_len(n))
    add.gdsn(f, "position", seq_len(n))
    add.gdsn(f, "chromosome", rep("1", n))
    add.gdsn(f, "allele", rep("A,C", n))
    nd <- addfolder.gdsn(f, "genotype")
    add(nd, "data", array(0L, c(3L, nsamp, n)), "bit2")
    add(nd, "@data", rep(1L, n), "uint8", visible=FALSE)
    nd <- addfolder.gdsn(f, "phase")
    add(nd, "data", array(rbinom(2L*nsamp*n, 1L, 0.5), c(2L, nsamp, n)), "bit1")
    nd <- addfolder.gdsn(f, "annotation")
    addfolder.gdsn(nd, "info")
    nd <- addfolder.gdsn(nd, "format")
    # one value for each variant, or a variable length
    idx <- list(one=rep(1L, n), bit=rbinom(n, 1L, 0.7),
        int=sample(0:3, n, TRUE))
    for (nm in names(idx))
    {
        m <- nsamp * sum(idx[[nm]])
        i <- sample(-90:90, m, TRUE)
        zero <- i
        zero[runif(m) < 0.8] <- 0L
        v <- list(vl_int=i*50L, uint8=abs(i), packedreal16=round(rnorm(m), 2L),
            string=sample(c("", "a", "bcd"), m, TRUE), sp.int32=zero,
            logical=sample(c(TRUE, FALSE, NA), m, TRUE))
        for (s in names(v))
        {
            d <- addfolder.gdsn(nd, paste0(nm, "_", s))
            add(d, "data", matrix(v[[s]], nrow=nsamp), s)
            add(d, "@data", idx[[nm]], if (nm=="int") "int32" else "bit1",
                visible=FALSE)
        }
    }
    vars <- c("phase", paste0("annotation/format/", ls.gdsn(nd)),
        "annotation/format/@int_uint8")
    closefn.gds(f)
    on.exit(unlink(fn))

    f <- seqOpen(fn)
    on.exit(seqClose(f), add=TRUE, after=FALSE)
    vsel <- list(all=seq_len(n), none=integer(), run=1001:2003,
        sparse=sort(sample.int(n, 15L)), last=n)
    ssel <- list(all=seq_len(nsamp), some=sort(sample.int(nsamp, 11L)))
    # .useraw, .padNA, .tolist
    opt <- list(list(FALSE, TRUE, FALSE), list(TRUE, FALSE, FALSE),
        list(NA, TRUE, TRUE))
    for (s in names(ssel))
    {
        for (v in names(vsel))
        {
            seqSetFilter(f, sample.sel=ssel[[s]], variant.sel=vsel[[v]],
                verbose=FALSE)
            for (nm in vars)
            {
                for (k in opt)
                {
                    # it is slow to create a list for each of many variants
                    if (isTRUE(k[[3L]]) && length(vsel[[v]]) > 100L) next
                    run <- function(nt) seqGetData(f, nm, .useraw=k[[1L]],
                        .padNA=k[[2L]], .tolist=k[[3L]], nthread=nt)
                    v1 <- run(1L)
                    for (nt in c(2L, 8L))
                    {
                        checkIdentical(v1, run(nt), paste("nthread:", s, v, nm,
                            paste(k, collapse=","), nt))
                    }
                }
            }
        }
    }
    seqClose(f)
    on.exit(unlink(fn))
    checkIdentical(.gd_num_file(), num_file, "nthread: no file is open")

    invisible()
}


test_2bgeno_ds_nthread <- function()
{
    set.seed(1000L)
    n <- 5002L
    nsamp <- 61L
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    num_file <- .gd_num_file()

    # no genotype but annotation/format/DS; no data for some variants
    num <- rbinom(n, 1L, 0.9)
    ds <- round(runif(nsamp*sum(num), 0, 2), 2L)
    ds[sample.int(length(ds), 1000L)] <- NA
    val <- list(packedreal16=ds, float32=ds, sp.real32=ifelse(ds < 1, 0, ds),
        int32=as.integer(round(ds)), logical=(ds > 1))
    for (st in names(val))
    {
        f <- createfn.gds(fn)
        put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
        put.attr.gdsn(f$root, "FileVersion", "v1.0")
        addfolder.gdsn(f, "description")
        add.gdsn(f, "sample.id", seq_len(nsamp))
        add.gdsn(f, "variant.id", seq_len(n))
        add.gdsn(f, "position", seq_len(n))
        add.gdsn(f, "chromosome", rep("1", n))
        add.gdsn(f, "allele", rep("A,C", n))
        addfolder.gdsn(f, "genotype")
        nd <- addfolder.gdsn(f, "annotation")
        addfolder.gdsn(nd, "info")
        nd <- addfolder.gdsn(addfolder.gdsn(nd, "format"), "DS")
        suppressWarnings(add.gdsn(nd, "data", matrix(val[[st]], nrow=nsamp),
            storage=st, compress="ZIP_RA:16K", closezip=TRUE))
        add.gdsn(nd, "@data", num, storage="bit1", visible=FALSE)
        closefn.gds(f)

        f <- seqOpen(fn)
        if (st == "logical")
        {
            # not a valid type
            for (nt in c(1L, 4L))
                checkException(seqGet2bGeno(f, nthread=nt), silent=TRUE)
            seqClose(f)
            next
        }
        for (v in list(seq_len(n), 1001:3003, sort(sample.int(n, 9L)), n,
            integer()))
        {
            for (s in list(seq_len(nsamp), c(2L, 5:20, 60L)))
            {
                seqSetFilter(f, sample.sel=s, variant.sel=v, verbose=FALSE)
                for (b in c(TRUE, FALSE))
                {
                    g <- seqGet2bGeno(f, b, ext_nbyte=1L)
                    for (nt in c(2L, 8L))
                    {
                        checkIdentical(g, seqGet2bGeno(f, b, ext_nbyte=1L,
                            nthread=nt), paste("nthread: DS", st, nt))
                    }
                    checkIdentical(g, seqGet2bGeno(f, b, ext_nbyte=1L,
                        parallel=3L), paste("parallel: DS", st))
                }
            }
        }
        seqClose(f)
        checkIdentical(.gd_num_file(), num_file, "nthread: no file is open")
    }

    invisible()
}


test_position_allele_nthread <- function()
{
    set.seed(1000L)
    n <- 200000L
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    num_file <- .gd_num_file()

    pos <- rep(cumsum(sample(1:9, n/2L, TRUE)), each=2L)
    chr <- rep(c("1", "X"), c(150001L, 49999L))
    ref <- sample(c("A", "C", "GT", strrep("ACGT", 20L)), n, TRUE)
    alt <- sample(c("", "T", "G,TT", "<DEL>"), n, TRUE)
    allele <- ifelse(alt == "", ref, paste0(ref, ",", alt))
    f <- createfn.gds(fn)
    put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(f$root, "FileVersion", "v1.0")
    addfolder.gdsn(f, "description")
    addfolder.gdsn(f, "genotype")
    add.gdsn(f, "sample.id", 1:2)
    add.gdsn(f, "variant.id", seq_len(n))
    add.gdsn(f, "position", pos, compress="ZIP_RA:16K", closezip=TRUE)
    add.gdsn(f, "chromosome", chr, compress="ZIP_RA", closezip=TRUE)
    add.gdsn(f, "allele", allele, compress="ZIP_RA:16K", closezip=TRUE)
    closefn.gds(f)

    f <- seqOpen(fn)
    # including the variants far away from each other
    for (i in list(seq_len(n), integer(), 50001:120000, sort(sample.int(n, 7L)),
        c(1:3, 65539L, 65540L, n), n))
    {
        seqSetFilter(f, variant.sel=i, verbose=FALSE)
        for (nt in c(1L, 2L, 8L))
        {
            get <- function(nm) seqGetData(f, nm, nthread=nt)
            msg <- paste("nthread:", length(i), nt)
            checkIdentical(get("position"), pos[i], msg)
            checkIdentical(get("$ref"), ref[i], msg)
            checkIdentical(get("$alt"), alt[i], msg)
            checkIdentical(get("$num_allele"),
                lengths(strsplit(allele[i], ",", fixed=TRUE)), msg)
            s <- paste0(chr[i], ":", pos[i], recycle0=TRUE)
            checkIdentical(get("$chrom_pos"), s, msg)
            checkIdentical(get("$chrom_pos_allele"), paste0(s, "_",
                gsub(",", "_", allele[i], fixed=TRUE), recycle0=TRUE), msg)
            checkIdentical(get("$chrom_pos2"), seqGetData(f, "$chrom_pos2"),
                msg)
        }
    }
    seqClose(f)
    checkIdentical(.gd_num_file(), num_file, "nthread: no file is open")

    invisible()
}
