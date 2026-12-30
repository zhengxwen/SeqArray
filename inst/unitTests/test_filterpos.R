###########################################################################
#
# Unit tests for seqSetFilterPos
#

library(SeqArray)
library(RUnit)


test_filterpos_basic <- function()
{
    # open the GDS file
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    # get all positions and chromosomes
    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")
    vid <- seqGetData(f, "variant.id")

    # test 1: single chromosome, all positions
    chr1 <- chr[1L]
    idx <- which(chr == chr1)
    seqSetFilterPos(f, chr1, pos[idx], verbose=FALSE)
    v <- seqGetData(f, "variant.id")
    checkTrue(all(v %in% vid[idx]), "basic: single chr, all positions")

    # test 2: subset of positions
    sub_idx <- idx[1:5]
    seqSetFilterPos(f, chr1, pos[sub_idx], verbose=FALSE)
    v <- seqGetData(f, "variant.id")
    checkTrue(length(v) >= 1L, "basic: subset positions returns results")
    checkTrue(all(seqGetData(f, "position") %in% pos[sub_idx]),
        "basic: returned positions are in query")

    invisible()
}


test_filterpos_multi_chr <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")

    # pick positions from multiple chromosomes
    chr_lst <- unique(chr)
    if (length(chr_lst) >= 2L)
    {
        # take first 3 from each of first 2 chromosomes
        sel <- c(which(chr == chr_lst[1L])[1:3],
            which(chr == chr_lst[2L])[1:3])
        sel <- sel[!is.na(sel)]

        seqSetFilterPos(f, chr[sel], pos[sel], verbose=FALSE)
        v_pos <- seqGetData(f, "position")
        v_chr <- seqGetData(f, "chromosome")
        checkTrue(length(v_pos) >= 1L, "multi_chr: returns results")
    }

    invisible()
}


test_filterpos_ret_idx <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")

    # single chromosome
    chr1 <- unique(chr)[1L]
    idx <- which(chr == chr1)
    sub_idx <- idx[1:5]

    ri <- seqSetFilterPos(f, chr1, pos[sub_idx], ret.idx=TRUE, verbose=FALSE)
    checkEquals(length(ri), length(sub_idx),
        "ret.idx: length matches input length")
    # non-NA entries should be valid indices into current filter
    vi <- seqGetData(f, "$variant_index")
    checkTrue(all(ri[!is.na(ri)] %in% seq_along(vi)),
        "ret.idx: indices are valid")

    invisible()
}


test_filterpos_ref_alt <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")
    allele <- seqGetData(f, "allele")

    # parse ref and alt from allele strings
    sp <- strsplit(allele, ",")
    ref_all <- vapply(sp, `[`, character(1L), 1L)
    alt_all <- vapply(sp, `[`, character(1L), 2L)

    # test with correct ref/alt - should find matches
    chr1 <- unique(chr)[1L]
    idx <- which(chr == chr1)[1:5]
    idx <- idx[!is.na(idx)]

    seqSetFilterPos(f, chr1, pos[idx], ref=ref_all[idx], alt=alt_all[idx],
        verbose=FALSE)
    v_pos <- seqGetData(f, "position")
    checkTrue(length(v_pos) >= 1L, "ref_alt: correct alleles find matches")

    # test with wrong ref - should find fewer or no matches
    wrong_ref <- rep("ZZZ", length(idx))
    seqSetFilterPos(f, chr1, pos[idx], ref=wrong_ref, alt=alt_all[idx],
        verbose=FALSE)
    v_pos2 <- seqGetData(f, "position")
    checkTrue(length(v_pos2) <= length(v_pos),
        "ref_alt: wrong ref finds fewer matches")

    # test with NA ref (matches any ref)
    na_ref <- rep(NA_character_, length(idx))
    seqSetFilterPos(f, chr1, pos[idx], ref=na_ref, alt=alt_all[idx],
        verbose=FALSE)
    v_pos3 <- seqGetData(f, "position")
    checkTrue(length(v_pos3) >= length(v_pos),
        "ref_alt: NA ref matches at least as many")

    invisible()
}


test_filterpos_multi_pos_false <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")

    chr1 <- unique(chr)[1L]
    idx <- which(chr == chr1)

    # multi.pos=TRUE (default) may include duplicates
    seqSetFilterPos(f, chr1, pos[idx], multi.pos=TRUE, verbose=FALSE)
    n_true <- length(seqGetData(f, "variant.id"))

    # multi.pos=FALSE should give at most as many
    seqSetFilterPos(f, chr1, pos[idx], multi.pos=FALSE, verbose=FALSE)
    n_false <- length(seqGetData(f, "variant.id"))

    checkTrue(n_false <= n_true,
        "multi.pos=FALSE gives <= multi.pos=TRUE variants")

    invisible()
}


test_filterpos_intersect <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")
    vid_all <- seqGetData(f, "variant.id")

    chr1 <- unique(chr)[1L]
    idx <- which(chr == chr1)

    # set a partial filter first
    seqSetFilter(f, variant.sel=idx[1:min(10, length(idx))], verbose=FALSE)
    vid_before <- seqGetData(f, "variant.id")

    # intersect=TRUE should give subset of current filter
    seqSetFilterPos(f, chr1, pos[idx], intersect=TRUE, verbose=FALSE)
    vid_after <- seqGetData(f, "variant.id")
    checkTrue(all(vid_after %in% vid_before),
        "intersect: result is subset of previous filter")

    invisible()
}


test_filterpos_no_match <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")

    # query a position that doesn't exist
    chr1 <- unique(chr)[1L]
    seqSetFilterPos(f, chr1, 999999999L, verbose=FALSE)
    v <- seqGetData(f, "variant.id")
    checkEquals(length(v), 0L,
        "no_match: returns empty when no positions match")

    invisible()
}


test_filterpos_duplicated_input <- function()
{
    f <- seqOpen(seqExampleFileName("gds"))
    on.exit(seqClose(f))

    chr <- seqGetData(f, "chromosome")
    pos <- seqGetData(f, "position")

    # duplicate the same position in the query
    chr1 <- unique(chr)[1L]
    idx <- which(chr == chr1)[1:3]
    idx <- idx[!is.na(idx)]

    dup_pos <- rep(pos[idx], each=2L)
    seqSetFilterPos(f, chr1, dup_pos, verbose=FALSE)
    v_pos <- seqGetData(f, "position")
    checkTrue(length(v_pos) >= 1L,
        "duplicated_input: handles duplicate query positions")

    # with ret.idx
    ri <- seqSetFilterPos(f, chr1, dup_pos, ret.idx=TRUE, verbose=FALSE)
    checkEquals(length(ri), length(dup_pos),
        "duplicated_input: ret.idx length matches duplicated input")

    invisible()
}


# create a GDS file with enough variants and compressed blocks for multiple
#   threads
.create_thread_gds <- function(fn, chr, pos, allele)
{
    n <- length(pos)
    f <- createfn.gds(fn)
    on.exit(closefn.gds(f))
    put.attr.gdsn(f$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(f$root, "FileVersion", "v1.0")
    addfolder.gdsn(f, "description")
    addfolder.gdsn(f, "genotype")
    add.gdsn(f, "sample.id", c("S1", "S2"))
    add.gdsn(f, "variant.id", seq_len(n), compress="LZ4_RA", closezip=TRUE)
    add.gdsn(f, "position", pos, compress="ZIP_RA:16K", closezip=TRUE)
    add.gdsn(f, "chromosome", chr, compress="LZ4_RA", closezip=TRUE)
    add.gdsn(f, "allele", allele, compress="ZIP_RA:16K", closezip=TRUE)
    invisible()
}

test_filterpos_nthread <- function()
{
    set.seed(100)
    n <- 600000L
    chr <- rep(c("1", "2"), c(500000L, 100000L))
    # three variants at most positions
    pos <- c(rep(seq_len(200000L), each=3L)[seq_len(500000L)],
        rep(seq_len(50000L), each=2L))
    # positions not in ascending order
    i <- 300001:300100
    pos[i] <- rev(pos[i])
    allele <- paste0(c("A", "A", "AT"), ",", c("C", "G", "A"))
    allele <- sample(allele, n, replace=TRUE)
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    .create_thread_gds(fn, chr, pos, allele)

    # query: found or not found, duplicated, and missing ref/alt
    q <- sort(sample.int(n, 20000L))
    sp <- strsplit(allele[q], ",", fixed=TRUE)
    q_ref <- vapply(sp, `[`, "", 1L)
    q_alt <- vapply(sp, `[`, "", 2L)
    q_chr <- chr[q]
    q_pos <- pos[q]
    q_pos[seq(1L, 20000L, 7L)] <- 250000L
    q_ref[seq(3L, 20000L, 11L)] <- NA
    q_alt[seq(3L, 20000L, 13L)] <- NA
    w <- which(q_chr == "1")
    s <- sample.int(length(q))    # not in ascending order

    # each time in a new file handle, or in the same one with the information
    #   of positions cached before
    run <- function(nthread, reopen, ...)
    {
        f <- seqOpen(fn)
        on.exit(seqClose(f))
        if (!reopen)
            seqSetFilterPos(f, "1", 100L, nthread=nthread, verbose=FALSE)
        seqSetFilter(f, variant.sel=seq(1L, n, 2L), verbose=FALSE)
        i <- seqSetFilterPos(f, ..., ret.idx=TRUE, nthread=nthread,
            verbose=FALSE)
        list(i, seqGetData(f, "$variant_index"))
    }
    args <- list(
        sorted   = list("1", sort(q_pos[w])),
        allele   = list("1", q_pos[w], q_ref[w], q_alt[w]),
        shuffled = list(q_chr[s], q_pos[s], q_ref[s], q_alt[s]),
        first    = list(q_chr[s], q_pos[s], q_ref[s], q_alt[s],
            multi.pos=FALSE),
        intersect = list(q_chr, q_pos, q_ref, q_alt, intersect=TRUE),
        few      = list("1", c(5L, 90000L, 166000L), rep("A", 3L),
            c("C", "G", "T")),
        none     = list("1", 250000L, "A", "C"),
        no_chr   = list("3", 1L))
    for (nm in names(args))
    {
        for (reopen in c(TRUE, FALSE))
        {
            v1 <- do.call(run, c(list(1L, reopen), args[[nm]]))
            for (nt in c(2L, 3L, 100L))
            {
                v <- do.call(run, c(list(nt, reopen), args[[nm]]))
                checkIdentical(v1, v, paste("nthread:", nm, nt, reopen))
            }
        }
    }

    # the additional file handles should be closed
    checkEquals(nrow(showfile.gds(verbose=FALSE)), NULL,
        "nthread: no file is open")

    # one thread is used with a warning if the file is not read-only
    f <- seqOpen(fn, readonly=FALSE)
    get_warn <- function(...)
    {
        msg <- NULL
        i <- withCallingHandlers(seqSetFilterPos(f, "1", q_pos[w], q_ref[w],
            q_alt[w], ret.idx=TRUE, ..., verbose=FALSE), warning=function(e)
            {
                msg <<- c(msg, conditionMessage(e))
                invokeRestart("muffleWarning")
            })
        list(i, msg)
    }
    v <- get_warn(nthread=2L)
    i <- v[[1L]]
    checkIdentical(v[[2L]], paste("seqSetFilterPos() uses 1 thread,",
        "since the GDS file is not opened read-only."),
        "nthread: a warning for 1 thread")
    checkTrue(is.null(get_warn(nthread=1L)[[2L]]),
        "nthread: no warning if 1 thread is requested")
    seqClose(f)
    checkIdentical(i, do.call(run, c(list(1L, TRUE), args$allele))[[1L]],
        "nthread: file not read-only")

    # invalid arguments
    f <- seqOpen(fn)
    on.exit(seqClose(f), add=TRUE)
    for (nt in list(0L, NA, "2", 1:2))
    {
        checkException(seqSetFilterPos(f, "1", 1L, nthread=nt,
            verbose=FALSE), silent=TRUE)
    }

    invisible()
}


test_setfilter_nthread <- function()
{
    set.seed(100)
    n <- 600000L
    chr <- rep(c("1", "2", "1"), c(300000L, 100001L, 199999L))
    pos <- sort(sample.int(3000000L, n, replace=TRUE))
    # positions not in ascending order
    i <- 300001:400001
    pos[i] <- sample(pos[i])
    rsid <- paste0("rs", sample.int(400000L, n, replace=TRUE))
    rsid[sample.int(n, 1000L)] <- "."
    fn <- tempfile(fileext=".gds")
    on.exit(unlink(fn))
    .create_thread_gds(fn, chr, pos, rep("A,C", n))
    # the variant IDs are not in ascending order
    var_id <- sample.int(n)
    f <- openfn.gds(fn, readonly=FALSE)
    add.gdsn(f, "variant.id", var_id, compress="ZIP_RA:16K", closezip=TRUE,
        replace=TRUE)
    nd <- addfolder.gdsn(f, "annotation")
    add.gdsn(nd, "id", rsid, compress="ZIP_RA:16K", closezip=TRUE)
    addfolder.gdsn(nd, "info")
    closefn.gds(f)

    num_file <- function()
        if (dir.exists("/dev/fd")) length(dir("/dev/fd")) else NA_integer_
    n_file <- num_file()
    f <- seqOpen(fn)
    v <- c(sample(var_id, 50000L), -1L, NA, n + 1L)
    x <- c(sample(rsid, 20000L), ".", "", NA, "none")
    x_na <- x
    x_na[x %in% c(".", "")] <- NA
    from <- sort(sample.int(3000000L, 500L))
    gr <- GenomicRanges::GRanges(rep(c("chr1", "chr2"), 250L),
        IRanges::IRanges(from, width=100L))
    in_gr <- rep(FALSE, n)
    for (k in seq_along(from))
    {
        in_gr <- in_gr | (chr == c("2", "1")[k %% 2L + 1L] & pos >= from[k] &
            pos <= from[k] + 99L)
    }
    cur <- seq(1L, n, 3L)    # the current filter
    idx <- function() seqGetData(f, "$variant_index")

    for (nt in c(1L, 2L, 8L))
    {
        msg <- paste("nthread:", nt)
        for (s in c("set", "intersect"))
        {
            base <- if (s == "set") seq_len(n) else cur
            st <- function() seqSetFilter(f, variant.sel=cur, verbose=FALSE)
            # variant.id
            st()
            z <- seqSetFilter(f, variant.id=v, action=s, ret.idx=TRUE,
                verbose=FALSE, nthread=nt)
            i <- base[var_id[base] %in% v]
            checkIdentical(idx(), i, msg)
            checkIdentical(z$variant_idx, match(v, var_id[i]), msg)
            st()
            seqSetFilter(f, variant.id=as.double(v), action=s, verbose=FALSE,
                nthread=nt)
            checkIdentical(idx(), i, msg)
            # GRanges and a region
            st()
            seqSetFilter(f, gr, intersect=(s == "intersect"), verbose=FALSE,
                nthread=nt)
            checkIdentical(idx(), base[in_gr[base]], msg)
            st()
            seqSetFilterChrom(f, c("1", "2"), from.bp=c(1000000L, NA),
                to.bp=c(1200000L, 1600000L), intersect=(s == "intersect"),
                verbose=FALSE, nthread=nt)
            i <- (chr == "1" & pos >= 1000000L & pos <= 1200000L) |
                (chr == "2" & pos <= 1600000L)
            checkIdentical(idx(), base[i[base]], msg)
        }
        # annotation/id
        z <- seqSetFilterAnnotID(f, x, ret.idx=TRUE, verbose=FALSE, nthread=nt)
        i <- which(rsid %in% x_na[!is.na(x_na)])
        checkIdentical(idx(), i, msg)
        checkIdentical(z, match(x_na, rsid[i]), msg)
        # reset, so the information of positions is not cached
        seqClose(f)
        f <- seqOpen(fn)
    }
    checkException(seqSetFilter(f, variant.id=1L, nthread=0L), silent=TRUE)
    checkException(seqSetFilterChrom(f, "1", nthread=NA), silent=TRUE)
    checkException(seqSetFilterAnnotID(f, "rs1", nthread="2"), silent=TRUE)
    seqClose(f)
    checkIdentical(num_file(), n_file, "nthread: no file is open")

    # one thread is used with a warning if the file is not read-only
    f <- seqOpen(fn, readonly=FALSE)
    on.exit(seqClose(f), add=TRUE, after=FALSE)
    old <- options(warn=2L)
    on.exit(options(old), add=TRUE)
    checkException(seqSetFilterAnnotID(f, "rs1", verbose=FALSE, nthread=2L),
        silent=TRUE)
    checkException(seqSetFilter(f, variant.id=1L, verbose=FALSE, nthread=2L),
        silent=TRUE)
    seqSetFilter(f, variant.id=5L, verbose=FALSE)
    checkIdentical(idx(), which(var_id == 5L))

    invisible()
}
