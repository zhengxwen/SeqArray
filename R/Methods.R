#######################################################################
#
# Package Name: SeqArray
#
# Description: Methods
#


#######################################################################
# Open a SeqArray GDS file
#
seqOpen <- function(gds.fn, readonly=TRUE, allow.duplicate=FALSE)
{
    # check
    stopifnot(is.character(gds.fn), length(gds.fn)==1L)
    stopifnot(is.logical(readonly), length(readonly)==1L)
    stopifnot(is.logical(allow.duplicate), length(allow.duplicate)==1L)

    # open the file
    ans <- openfn.gds(gds.fn, readonly=readonly, allow.fork=TRUE,
        allow.duplicate=allow.duplicate)

    # FileFormat
    at <- get.attr.gdsn(ans$root)
    if (!is.null(at$FileFormat))
    {
        # it does not throw any warning or error if FileFormat does not exist,
        # but it is encouraged to add this attribute
        if (identical(at$FileFormat, "SNP_ARRAY"))
        {
            closefn.gds(ans)
            stop(sprintf(
                "'%s' is a SNP GDS file, please use SNPRelate::snpgdsOpen().",
                gds.fn), "\n",
                "Or use SeqArray::seqSNP2GDS() for converting SNP GDS to SeqArray GDS.")
        }
        if (identical(at$FileFormat, "SC_ARRAY"))
        {
            closefn.gds(ans)
            stop(sprintf(
                "'%s' is a SCArray GDS file, please use SCArray::scOpen().",
                gds.fn))
        }
        if (!identical(at$FileFormat, "SEQ_ARRAY"))
        {
            closefn.gds(ans)
            stop(sprintf("'%s' is not a SeqArray GDS file (%s).",
                gds.fn, "'FileFormat' should be 'SEQ_ARRAY'"))
        }
    }

    # FileVersion
    version <- at$FileVersion
    if (!is.null(version))
    {
        # it does not throw any warning or error if FileVersion does not exist,
        # but it is encouraged to add this attribute
        if (!identical(version, "v1.0"))
        {
            closefn.gds(ans)
            stop(sprintf(
                "Invalid FileVersion '%s' (should be v1.0).",
                as.character(version)))
        }
    }

    # check header
    n <- index.gdsn(ans, "description", silent=TRUE)
    if (is.null(n))
    {
        closefn.gds(ans)
        stop(sprintf("'%s' is not a SeqArray GDS file.", gds.fn))
    }

    .Call(SEQ_File_Init, ans)
    new("SeqVarGDSClass", ans)
}



#######################################################################
# Close a SeqArray GDS file
#
setMethod("seqClose", signature(object="gds.class"),
    function(object)
    {
        closefn.gds(object)
    }
)

setMethod("seqClose", signature(object="SeqVarGDSClass"),
    function(object)
    {
        .Call(SEQ_File_Done, object)
        closefn.gds(object)
        invisible()
    }
)



#######################################################################
# Set a working space with selected samples and variants
#

gds_set_filter_any <- function(object, variant.sel, sample.sel=NULL,
    variant.id=NULL, sample.id=NULL,
    action=c("set", "intersect", "push", "push+set", "push+intersect", "pop"),
    ret.idx=FALSE, warn=TRUE, nthread=1L, verbose=TRUE)
{
    # check
    if (missing(variant.sel)) variant.sel <- NULL
    action <- match.arg(action)
    stopifnot(is.logical(ret.idx), length(ret.idx)==1L)
    stopifnot(is.logical(warn), length(warn)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    nthread <- .check_nthread(object, nthread, "seqSetFilter")

    # action behavior
    setflag <- FALSE
    switch(action,
        "set" = NULL,
        "intersect" = { setflag <- TRUE },
        "push" = {
            if (!all(is.null(sample.id), is.null(variant.id),
                    is.null(sample.sel), is.null(variant.sel)))
            {
                stop("The arguments 'sample.id', 'variant.id', ",
                    "'sample.sel' and 'variant.sel' should be NULL.")
            }
            .Call(SEQ_FilterPushLast, object)
            return(invisible())
        },
        "push+set" = {
            .Call(SEQ_FilterPushLast, object)
        },
        "push+intersect" = {
            .Call(SEQ_FilterPushLast, object)
            setflag <- TRUE
        },
        "pop" = {
            if (!all(is.null(sample.id), is.null(variant.id),
                    is.null(sample.sel), is.null(variant.sel)))
            {
                stop("The arguments 'sample.id', 'variant.id', ",
                    "'sample.sel' and 'variant.sel' should be NULL.")
            }
            .Call(SEQ_FilterPop, object)
            return(invisible())
        }
    )

    # set sample filter
    ii_samp <- NULL
    if (!is.null(sample.id))
    {
        stopifnot(is.vector(sample.id))
        stopifnot(is.numeric(sample.id) | is.character(sample.id))
        .Call(SEQ_SetSpaceSample, object, sample.id, setflag, verbose)
        if (ret.idx)
            ii_samp <- match(sample.id, seqGetData(object, "sample.id"))
    } else if (!is.null(sample.sel))
    {
        stopifnot(is.vector(sample.sel))
        stopifnot(is.logical(sample.sel) | is.raw(sample.sel) |
            is.numeric(sample.sel))
        .Call(SEQ_SetSpaceSample2, object, sample.sel, setflag, warn,
            verbose)
        if (ret.idx)
        {
            ii_samp <- .Call(SEQ_GetSortedIndex, sample.sel,
                if (is.numeric(sample.sel)) order(sample.sel) else NULL)
        }
    }

    # set variant filter
    ii_var <- NULL
    if (!is.null(variant.id))
    {
        stopifnot(is.vector(variant.id))
        stopifnot(is.numeric(variant.id) | is.character(variant.id))
        .Call(SEQ_SetSpaceVariant, object, variant.id, setflag, verbose,
            nthread)
        if (ret.idx)
        {
            ii_var <- match(variant.id, seqGetData(object, "variant.id",
                nthread=nthread))
        }
    } else if (!is.null(variant.sel))
    {
        stopifnot(is.vector(variant.sel))
        stopifnot(is.logical(variant.sel) | is.raw(variant.sel) |
            is.numeric(variant.sel))
        .Call(SEQ_SetSpaceVariant2, object, variant.sel, setflag, warn,
            verbose)
        if (ret.idx)
        {
            ii_var <- .Call(SEQ_GetSortedIndex, variant.sel,
                if (is.numeric(variant.sel)) order(variant.sel) else NULL)
        }
    } else {
        if (is.null(sample.id) & is.null(sample.sel))
        {
            .Call(SEQ_SetSpaceSample, object, NULL, setflag, verbose)
            .Call(SEQ_SetSpaceVariant, object, NULL, setflag, verbose, 1L)
        }
    }

    # output
    if (ret.idx)
        list(sample_idx=ii_samp, variant_idx=ii_var)
    else
        invisible()
}

setMethod("seqSetFilter",
    signature(object="SeqVarGDSClass", variant.sel="ANY"),
    gds_set_filter_any)


gds_set_filter_granges <- function(object, variant.sel, rm.txt="chr",
    intersect=FALSE, nthread=1L, verbose=TRUE)
{
    z <- seqnames(variant.sel)
    levels(z) <- sub(rm.txt, "", levels(z))

    seqSetFilterChrom(object,
        include = as.character(z),
        from.bp = BiocGenerics::start(variant.sel),
        to.bp   = BiocGenerics::end(variant.sel),
        intersect = intersect,
        nthread = nthread, verbose = verbose)
    invisible()
}

setMethod("seqSetFilter",
    signature(object="SeqVarGDSClass", variant.sel="GRanges"),
    gds_set_filter_granges)


gds_set_filter_grangeslist <- function(object, variant.sel, rm.txt="chr",
    intersect=FALSE, nthread=1L, verbose=TRUE)
{
    seqSetFilter(object, unlist(variant.sel), rm.txt=rm.txt,
        intersect=intersect, nthread=nthread, verbose=verbose)
    invisible()
}

setMethod("seqSetFilter",
    signature(object="SeqVarGDSClass", variant.sel="GRangesList"),
    gds_set_filter_grangeslist)


gds_set_filter_iranges <- function(object, variant.sel, chr,
    intersect=FALSE, nthread=1L, verbose=TRUE)
{
    stopifnot(is.vector(chr))
    if (length(chr) > 1L)
        stopifnot(length(chr) == length(variant.sel))
    else
        chr <- rep(chr, length(variant.sel))

    seqSetFilterChrom(object,
        include = chr,
        from.bp = BiocGenerics::start(variant.sel),
        to.bp   = BiocGenerics::end(variant.sel),
        intersect = intersect,
        nthread = nthread, verbose = verbose)
    invisible()
}

setMethod("seqSetFilter",
    signature(object="SeqVarGDSClass", variant.sel="IRanges"),
    gds_set_filter_iranges)


#######################################################################
# Reset a working space without selected samples and variants
#
seqFilterPush <- function(object)
{
    stopifnot(inherits(object, "SeqVarGDSClass"))
    seqSetFilter(object, action="push", verbose=FALSE)
}

seqFilterPop <- function(object)
{
    stopifnot(inherits(object, "SeqVarGDSClass"))
    seqSetFilter(object, action="pop", verbose=FALSE)
}


#######################################################################
# Reset a working space without selected samples and variants
#
seqResetFilter <- function(object, sample=TRUE, variant=TRUE, verbose=TRUE)
{
    stopifnot(inherits(object, "SeqVarGDSClass"))
    stopifnot(is.logical(sample), length(sample)==1L)
    stopifnot(is.logical(variant), length(variant)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    if (sample)
        .Call(SEQ_SetSpaceSample, object, NULL, FALSE, verbose)
    if (variant)
        .Call(SEQ_SetSpaceVariant, object, NULL, FALSE, verbose, 1L)

    invisible()
}



#######################################################################
# Set a filter according to specified chromosomes
#
seqSetFilterChrom <- function(object, include=NULL, is.num=NA,
    from.bp=NULL, to.bp=NULL, intersect=FALSE, nthread=1L, verbose=TRUE)
{
    # check
    stopifnot(inherits(object, "SeqVarGDSClass"))
    stopifnot(is.null(include) | is.numeric(include) | is.character(include))
    stopifnot(is.logical(is.num), length(is.num)==1L)
    stopifnot(is.null(from.bp) | is.numeric(from.bp))
    stopifnot(is.null(to.bp) | is.numeric(to.bp))
    stopifnot(is.logical(intersect), length(intersect)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    nthread <- .check_nthread(object, nthread, "seqSetFilterChrom")

    # call C function
    .Call(SEQ_SetSpaceChrom, object, include, is.num, from.bp, to.bp, intersect,
        verbose, nthread)

    invisible()
}



#######################################################################
# Set a filter according to chromosomes, positions, ref & alt alleles
#
seqSetFilterPos <- function(object, chr, pos, ref=NULL, alt=NULL,
    intersect=FALSE, multi.pos=TRUE, ret.idx=FALSE, nthread=1L,
    verbose=TRUE)
{
    # check
    stopifnot(inherits(object, "SeqVarGDSClass"))
    stopifnot(is.vector(chr))
    stopifnot(is.vector(pos))
    stopifnot(length(chr)==1L || length(chr)==length(pos))
    if (!is.null(ref))
    {
        stopifnot(is.vector(ref), length(ref)==length(pos), is.character(ref))
        if (is.null(alt)) stop("'alt' is missing.")
    }
    if (!is.null(alt))
    {
        stopifnot(is.vector(alt), length(alt)==length(pos), is.character(alt))
        if (is.null(ref)) stop("'ref' is missing.")
    }
    stopifnot(is.logical(intersect), length(intersect)==1L)
    stopifnot(is.logical(multi.pos), length(multi.pos)==1L)
    stopifnot(is.logical(ret.idx), length(ret.idx)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    nthread <- .check_nthread(object, nthread, "seqSetFilterPos")

    # input set
    pos <- as.integer(pos)
    chr_lst <- unique(chr)
    node <- index.gdsn(object, "allele")

    # no positions to match, set an empty variant filter
    if (length(pos) == 0L)
    {
        seqSetFilter(object, variant.sel=integer(0), warn=FALSE,
            verbose=verbose)
        if (isTRUE(ret.idx))
            return(integer(0))
        else
            return(invisible())
    }

    # for-loop each chromosome
    dd <- lapply(chr_lst, function(chr1)
    {
        # subset of input set, sorted by position; NULL if it is 1:length(pos),
        #     i.e., all the positions are on the chromosome and in ascending
        #     order, so that no order index is created
        if (length(chr)==1L || length(chr_lst)==1L)
        {
            i_sub <- if (isFALSE(is.unsorted(pos))) NULL else order(pos)
        } else {
            # NA chromosome entries never match any variant, but keep their
            # indices so that ret.idx can be aligned with the query
            if (is.na(chr1))
                i_sub <- which(is.na(chr))
            else
                i_sub <- which(chr==chr1)
            i_sub <- i_sub[order(pos[i_sub])]
        }
        # the variants on the chromosome with any of the positions; the
        #     positions are read once and piece by piece, and the current
        #     filter is not changed
        p0 <- if (is.null(i_sub)) pos else pos[i_sub]
        if (anyNA(p0)) p0 <- p0[!is.na(p0)]
        p1 <- .Call(SEQ_FindPosition, object, as.character(chr1), p0,
            intersect, nthread)
        i1 <- p1[[2L]]; p1 <- p1[[1L]]
        # match, no need to order the positions if they are in ascending order
        ord1 <- if (isFALSE(is.unsorted(p1))) NULL else order(p1)
        .Call(SEQ_FindMatchIndex, pos, ref, alt, i_sub, p1, i1, ord1,
            node, multi.pos, nthread)
    })

    if (length(dd) == 1L)
    {
        # only one chromosome, no need to combine
        dd <- dd[[1L]]
        names(dd) <- c("i0", "i1", "i2")
    } else {
        dd <- list(
            i0 = unlist(lapply(dd, `[`, i=1L), use.names=FALSE),
            i1 = unlist(lapply(dd, `[`, i=2L), use.names=FALSE),
            i2 = unlist(lapply(dd, `[`, i=3L), use.names=FALSE))
    }

    # set the filter
    if (!isFALSE(multi.pos))
    {
        # multi.pos = TRUE or NA
        seqSetFilter(object, variant.sel=dd$i2, warn=FALSE, verbose=verbose)
    } else {
        # multi.pos = FALSE
        seqSetFilter(object, variant.sel=dd$i1, warn=FALSE, verbose=verbose)
    }
    # output
    if (isTRUE(ret.idx))
    {
        # dd$i0 is NULL if the query positions are in ascending order
        i1 <- if (is.null(dd$i0)) dd$i1 else dd$i1[order(dd$i0)]
        match(i1, seqGetData(object, "$variant_index"))
    } else {
        invisible()
    }
}


# The number of threads for seqSetFilter*(), since each additional thread opens
#   the file again; or one thread with a warning, if the file could have data not
#   saved yet, or is neither a local file nor opened by a package for cloud files
#   (e.g., gdscloud, see the attribute 'pkgname')
.check_nthread <- function(gdsfile, nthread, fun)
{
    stopifnot(is.numeric(nthread), length(nthread)==1L, is.finite(nthread),
        nthread >= 1L)
    nthread <- as.integer(nthread)
    if (nthread <= 1L) return(1L)
    if (!isTRUE(gdsfile$readonly))
        s <- "the GDS file is not opened read-only"
    else if (!file.exists(gdsfile$filename) &&
            is.null(attr(gdsfile$filename, "pkgname")))
        s <- "the GDS file is not a local file"
    else
        return(nthread)
    warning(fun, "() uses 1 thread, since ", s, ".", call.=FALSE)
    1L
}


#######################################################################
# Set a filter according to specified conditions of MAF, MAC and missing rates
#
seqSetFilterCond <- function(gdsfile, maf=NaN, mac=1L, missing.rate=NaN,
    parallel=seqGetParallel(), balancing=NA, .progress=FALSE, verbose=TRUE)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    stopifnot(is.numeric(maf), length(maf) %in% 1:2)
    stopifnot(is.numeric(mac), length(mac) %in% 1:2)
    stopifnot(is.numeric(missing.rate), length(missing.rate)==1L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(.progress), length(.progress)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    verbose <- .progress || verbose

    if (!all(is.na(maf), is.na(mac), is.na(missing.rate)))
    {
        # get MAF, MAC and missing rate
        v <- seqGetAF_AC_Missing(gdsfile, minor=TRUE, parallel=parallel,
            balancing=balancing, verbose=.progress)
        names(v) <- c("maf", "mac", "miss")
        # selection
        sel <- rep(TRUE, length(v$maf))
        # check mac[1] <= ... < mac[2]
        if (!is.na(mac[1L]))
            sel <- sel & (mac[1L] <= v$mac)
        if (!is.na(mac[2L]))
            sel <- sel & (v$mac < mac[2L])
        # check maf[1] <= ... < maf[2]
        if (any(!is.na(maf)))
        {
            if (!is.na(maf[1L]))
                sel <- sel & (maf[1L] <= v$maf)
            if (!is.na(maf[2L]))
                sel <- sel & (v$maf < maf[2L])
        }
        # check ... <= missing.rate
        if (!is.na(missing.rate))
            sel <- sel & (v$miss <= missing.rate)
        # set filter
        seqSetFilter(gdsfile, variant.sel=sel, action="intersect",
            verbose=verbose)
    } else if (verbose)
        cat("No action in the filter of MAF, MAC and missing rate.\n")

    invisible()
}



#######################################################################
# Set a filter with RS ID (stored in annotation/id)
#
seqSetFilterAnnotID <- function(object, id, ret.idx=FALSE, nthread=1L,
    verbose=TRUE)
{
    # check
    stopifnot(inherits(object, "SeqVarGDSClass"))
    stopifnot(is.character(id))
    stopifnot(is.logical(ret.idx), length(ret.idx)==1L)
    nthread <- .check_nthread(object, nthread, "seqSetFilterAnnotID")
    # call C function, return match(id, seqGetData(object, "annotation/id"))
    #   if ret.idx=TRUE (NA is treated as FALSE)
    rv <- .Call(SEQ_SetSpaceAnnotID, object, id, ret.idx, verbose, nthread)
    # output
    if (isTRUE(ret.idx)) rv else invisible()
}



#######################################################################
# To get a working space
#
seqGetFilter <- function(gdsfile, .useraw=FALSE)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    # call C function
    .Call(SEQ_GetSpace, gdsfile, .useraw)
}



#######################################################################
# Get data from a working space with selected samples and variants
#
seqGetData <- function(gdsfile, var.name, .useraw=FALSE, .padNA=TRUE,
    .tolist=FALSE, .envir=NULL, nthread=1L)
{
    # check
    stopifnot(is.numeric(nthread), length(nthread)==1L, is.finite(nthread),
        nthread >= 1L)
    if (is.character(gdsfile))
    {
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }
    .Call(SEQ_GetData, gdsfile, var.name, .useraw, .padNA, .tolist, .envir,
        as.integer(nthread))
}

print.SeqVarDataList <- function(x, ...) str(x)



#######################################################################
# Unload GDS nodes from memory, and clear the indexing of the variables
#   cached by seqGetData()
#
seqUnloadNode <- function(gdsfile, node)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    if (inherits(node, "gdsn.class")) node <- list(node)
    if (is.character(node))
    {
        if (anyNA(node)) stop("'node' should not contain NA.")
        node <- lapply(node, function(nm) index.gdsn(gdsfile, nm))
    } else if (!is.list(node) ||
        !all(vapply(node, inherits, TRUE, what="gdsn.class")))
    {
        stop("'node' should be a character vector of variable names, ",
            "a gdsn.class object or a list of gdsn.class objects.")
    }
    # the array nodes to be unloaded: a folder with "data" (e.g., "genotype",
    #   "phase" or "annotation/format/DP") is replaced by "data", and a
    #   variable is unloaded together with its index (e.g., "@AA" for "AA")
    lst <- list()
    path <- character()
    for (nd in node)
    {
        if (objdesp.gdsn(nd)$type %in% c("Folder", "VFolder"))
        {
            n <- index.gdsn(nd, "data", silent=TRUE)
            if (is.null(n))
            {
                stop("Not allowed to unload a folder without 'data': ",
                    sQuote(name.gdsn(nd, fullname=TRUE)), ".")
            }
            nd <- n
        }
        nm <- sub("^@", "", name.gdsn(nd))
        folder <- getfolder.gdsn(nd)
        for (s in c(nm, paste0("@", nm)))
        {
            n <- index.gdsn(folder, s, silent=TRUE)
            if (!is.null(n))
            {
                lst <- c(lst, list(n))
                path <- c(path, name.gdsn(n, fullname=TRUE))
            }
        }
    }
    # clear the cached indexing before unloading the nodes
    .Call(SEQ_ClearVarMapNode, gdsfile, unique(path))
    for (n in lst[!duplicated(path)]) unload.gdsn(n)
    invisible()
}

seqNewVarData <- function(len, data)
{
    # check
    stopifnot(is.vector(len), is.numeric(len) | is.raw(len))
    stopifnot(is.vector(data) | is.matrix(data) | is.factor(data))
    len <- as.integer(len)
    if (any(len < 0L) || anyNA(len))
        stop("'len' should be a non-negative vector.'")
    if (!is.matrix(data))
    {
        if (sum(len) != length(data))
            stop("Invalid length of data.")
    } else {
        if (sum(len) != ncol(data))
            stop("Invalid column number of data.")
    }
    # output
    rv <- list(length=len, data=data)
    class(rv) <- "SeqVarDataList"
    rv
}

seqListVarData <- function(obj, useList=FALSE)
{
    # check
    stopifnot(is(obj, "SeqVarDataList") || is(obj, "CompressedAtomicList"))
    # process
    if (is(obj, "SeqVarDataList"))
    {
        if (isTRUE(useList))
        {
            classname <- class(obj$data)[1L]
            ans <- .List_IRanges_value[[classname]]
            if (is.null(ans))
                stop("No type found: ", classname)
            ans@unlistData <- obj$data
            ans@partitioning@end <- cumsum(obj$length)
            ans
        } else {
            # call
            .Call(SEQ_ListVarData, obj$length, obj$data)
        }
    } else {
        # it is CompressedAtomicList
        if (isTRUE(useList)) return(obj)
        # call
        len <- diff(c(0L, obj@partitioning@end))
        .Call(SEQ_ListVarData, len, obj@unlistData)
    }
}



#######################################################################
# Apply functions over margins on a working space with selected
# samples and variants
#

.seq_apply_var_fc <- function(f, .vn, .FUN, .as.is, .varidx, .param, ...)
{
    .Call(SEQ_Apply_Variant, f, .vn, .FUN, .as.is, .varidx, .param, new.env())
}

.seq_apply_samp_fc <- function(f, .vn, .FUN, .as.is, .varidx, .param, ...)
{
    .Call(SEQ_Apply_Sample, f, .vn, .FUN, .as.is, .varidx, .param, new.env())
}

seqApply <- function(gdsfile, var.name, FUN,
    margin=c("by.variant", "by.sample"),
    as.is=c("none", "list", "integer", "double", "character", "logical", "raw"),
    var.index=c("none", "relative", "absolute"), parallel=FALSE,
    .useraw=FALSE, .progress=FALSE, .list_dup=TRUE, .balancing=FALSE,
    .package=NULL, ...)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass") || is.character(gdsfile))
    stopifnot(is.character(var.name), length(var.name)>0L)
    FUN <- match.fun(FUN)
    margin <- match.arg(margin)
    var.index <- match.arg(var.index)
    stopifnot(is.logical(.useraw), length(.useraw)==1L)
    stopifnot(is.logical(.list_dup), length(.list_dup)==1L)
    stopifnot(is.logical(.progress) || is.character(.progress),
        length(.progress)==1L)
    stopifnot(is.logical(.balancing), length(.balancing)==1L)
    stopifnot(is.null(.package) || is.character(.package))

    # gds file
    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile)==1L)
        if (isTRUE(.progress))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    }

    parallel <- .McoreParallel(parallel)
    njobs <- .NumParallel(parallel)
    param <- list(useraw=.useraw, list_dup=.list_dup,
        progress=isTRUE(.progress), progressfile=NULL)
    if (is.character(.progress) && njobs==1L)
    {
        param$progress <- isTRUE(attr(.progress, "verbose"))
        param$progressfile <- file(.progress, "at")
        on.exit(close(param$progressfile), add=TRUE)
        if (isTRUE(attr(.progress, "delete")))
            on.exit(unlink(.progress, force=TRUE), add=TRUE)
    }

    if (inherits(as.is, "connection") || inherits(as.is, "gdsn.class"))
    {
        if (njobs > 1L)
        {
            stop("the parallel function is not available ",
                "when 'as.is' is 'connection' or 'gdsn.class'.")
        }
    } else {
        as.is <- match.arg(as.is)
    }

    # get # of samples & variants
    dm <- .seldim(gdsfile)
    if (margin == "by.variant")
    {
        if ((njobs <= 1L) || (dm[3L] <= 0L))
        {
            # C call, by.variant
            .load_package(.package)
            rv <- .Call(SEQ_Apply_Variant, gdsfile, var.name, FUN, as.is,
                var.index, param, new.env())
        } else {
            # multiple cores
            rv <- seqParallel(parallel, gdsfile, FUN = .seq_apply_var_fc,
                split=margin, .balancing=.balancing,
                .status_file=param$progress, .proc_time=param$progress,
                .package=.package,
                .vn=var.name, .FUN=FUN, .as.is=as.is, .varidx=var.index,
                .param=param, ...)
        }
    } else {
        if ((njobs <= 1L) || (dm[2L] <= 0L))
        {
            # C call, by.sample
            .load_package(.package)
            rv <- .Call(SEQ_Apply_Sample, gdsfile, var.name, FUN, as.is,
                var.index, param, new.env())
        } else {
            # multiple cores
            rv <- seqParallel(parallel, gdsfile, FUN = .seq_apply_samp_fc,
                split=margin, .balancing=.balancing,
                .status_file=param$progress, .proc_time=param$progress,
                .package=.package,
                .vn=var.name, .FUN=FUN, .as.is=as.is, .varidx=var.index,
                .param=param, ...)
        }
    }

    # output
    if (!is.character(as.is) | identical(as.is, "none"))
        return(invisible())
    rv
}



#######################################################################
# Apply functions over margins with chunks
#
seqBlockApply <- function(gdsfile, var.name, FUN, margin=c("by.variant"),
    as.is=c("none", "list", "unlist"),
    var.index=c("none", "relative", "absolute"), bsize=1024L, parallel=FALSE,
    .useraw=FALSE, .padNA=TRUE, .tolist=FALSE, .balancing=FALSE,
    .progress=FALSE, .package=NULL, ...)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass") || is.character(gdsfile))
    stopifnot(is.character(var.name), length(var.name)>0L)
    FUN <- match.fun(FUN)
    margin <- match.arg(margin)
    var.index <- match.arg(var.index)
    stopifnot(is.numeric(bsize), length(bsize)==1L)
    stopifnot(is.logical(.useraw), length(.useraw)==1L)
    stopifnot(is.logical(.padNA), length(.padNA)==1L)
    stopifnot(is.logical(.tolist), length(.tolist)==1L)
    stopifnot(is.logical(.balancing), length(.balancing)==1L)
    stopifnot(is.logical(.progress), length(.progress)==1L)
    stopifnot(is.null(.package) || is.character(.package))

    parallel <- .McoreParallel(parallel)
    njobs <- .NumParallel(parallel)
    if (!inherits(as.is, "connection") & !inherits(as.is, "gdsn.class"))
        as.is <- match.arg(as.is)
    param <- list(bsize=bsize, useraw=.useraw, padNA=.padNA, tolist=.tolist,
        progress=.progress, progressfile=NULL)

    # gds file
    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile)==1L)
        if (isTRUE(.progress))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    }

    # get # of samples & variants
    dm <- .seldim(gdsfile)
    if (margin == "by.variant")
    {
        if ((njobs <= 1L) || (dm[3L] <= 0L))
        {
            # initialize
            .init_proc()
            .load_package(.package)
            on.exit(seqFilterPop(gdsfile))  # in case if it fails
            # C call, blocking by variant
            rv <- .Call(SEQ_BApply_Variant, gdsfile, var.name, FUN, as.is,
                var.index, param, new.env())
            on.exit()
        } else {
            # multiple cores
            rv <- seqParallel(parallel, gdsfile,
                FUN=function(.gds, .vn, .FUN, .as.is, .varidx, .param, ...)
                {
                    # check whether has a progress file or not
                    fn <- .PkgEnv$process_status_fname[process_index]
                    if (is.character(fn))
                    {
                        .param$progressfile <- file(fn, "at")
                        on.exit({
                            close(.param$progressfile)
                            unlink(fn, force=TRUE)
                        })
                    }
                    # C call, blocking by variant
                    .Call(SEQ_BApply_Variant, .gds, .vn, .FUN, .as.is,
                        .varidx, .param, new.env())
                }, split=margin, .balancing=.balancing, .proc_time=.progress,
                    .package=.package,
                    .vn=var.name, .FUN=FUN, .as.is=as.is, .varidx=var.index,
                    .param=param, ...)
        }
    }

    # output
    if (!is.character(as.is) | identical(as.is, "none"))
        return(invisible())
    else if (identical(as.is, "unlist"))
        rv <- unlist(rv, recursive = FALSE)
    rv
}



#######################################################################
# Data Analysis
#######################################################################

#######################################################################
# The number of alleles per site
#
seqNumAllele <- function(gdsfile)
{
    seqGetData(gdsfile, "$num_allele")
}



#######################################################################
# Missing rate
#

.combine_lst <- function(v1, v2)
    list(c(v1[[1L]], v2[[1L]]), v1[[2L]]+v2[[2L]])

seqMissing <- function(gdsfile, per.variant=TRUE, parallel=seqGetParallel(),
    balancing=NA, verbose=FALSE)
{
    # check
    stopifnot(is.logical(per.variant), length(per.variant)==1L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile) == 1L)
        if (isTRUE(verbose))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }

    # check genotypes
    nm <- "genotype"
    gv <- .has_geno(gdsfile)
    if (!gv) nm <- .has_dosage(gdsfile)

    # calculate
    if (is.na(per.variant))
    {
        dm <- .seldim(gdsfile)
        if (gv)
        {
            sv <- seqParallel(parallel, gdsfile, split="by.variant",
                FUN = function(f, num, pg)
                {
                    ssum <- integer(num)
                    v <- seqApply(f, "genotype", as.is="double",
                        FUN=.cfunction2("FC_Missing_SampVariant"), y=ssum,
                        .progress=.process_verbose(pg))
                    list(v, ssum)
                }, .combine=.combine_lst, .balancing=balancing,
                    .status_file=TRUE, .proc_time=verbose,
                    num=dm[2L], pg=verbose)
            sv[[2L]] <- sv[[2L]] / (dm[1L] * dm[3L])
        } else {
            sv <- seqParallel(parallel, gdsfile, split="by.variant",
                FUN = function(f, num, pg, nm)
                {
                    ssum <- integer(num)
                    tmpsum <- integer(num)
                    v <- seqApply(f, nm, as.is="double",
                        FUN=.cfunction3("FC_Missing_DS_SampVariant"),
                        y=ssum, z=tmpsum,
                        .progress=.process_verbose(pg))
                    list(v, ssum)
                }, .combine=.combine_lst, .balancing=balancing,
                    .status_file=TRUE, .proc_time=verbose,
                    num=dm[2L], pg=verbose, nm=nm)
            sv[[2L]] <- sv[[2L]] / dm[3L]
        }
        names(sv) <- c("variant", "sample")
        sv

    } else if (per.variant)
    {
        seqParallel(parallel, gdsfile, split="by.variant",
            FUN = function(f, pg, nm)
            {
               seqApply(f, nm, as.is="double",
                   FUN=.cfunction("FC_Missing_PerVariant"), .useraw=NA,
                   .progress=.process_verbose(pg))
            }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                pg=verbose, nm=nm)

    } else {
        dm <- .seldim(gdsfile)
        if (gv)
        {
            sv <- seqParallel(parallel, gdsfile, split="by.variant",
                FUN = function(f, num, pg)
                {
                    ssum <- integer(num)
                    seqApply(f, "genotype", as.is="none",
                        FUN=.cfunction2("FC_Missing_PerSamp"),
                        y=ssum, .useraw=NA,
                        .progress=.process_verbose(pg))
                    ssum
                }, .balancing=balancing, .status_file=TRUE, .combine="+",
                    .proc_time=verbose, num=dm[2L], pg=verbose)
            sv / (dm[1L] * dm[3L])
        } else {
            sv <- seqParallel(parallel, gdsfile, split="by.variant",
                FUN = function(f, num, pg, nm)
                {
                    ssum <- integer(num)
                    tmpsum <- integer(num)
                    seqApply(f, nm, as.is="none",
                        FUN=.cfunction3("FC_Missing_DS_PerSamp"),
                        y=ssum, z=tmpsum, .useraw=NA,
                        .progress=.process_verbose(pg))
                    ssum
                }, .balancing=balancing, .status_file=TRUE, .combine="+",
                    .proc_time=verbose, num=dm[2L], pg=verbose, nm=nm)
            sv / dm[3L]
        }
    }
}



#######################################################################
# Allele frequency
#
seqAlleleFreq <- function(gdsfile, ref.allele=0L, minor=FALSE,
    parallel=seqGetParallel(), balancing=NA, verbose=FALSE)
{
    # check
    stopifnot(is.null(ref.allele) | is.numeric(ref.allele) |
        is.character(ref.allele))
    stopifnot(is.logical(minor), length(minor)==1L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile) == 1L)
        if (isTRUE(verbose))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }

    # check genotypes
    gv <- .has_geno(gdsfile)
    if (gv)
    {
        nm <- "genotype"
        ploidy <- .dim(gdsfile)[1L]
    } else {
        nm <- .has_dosage(gdsfile)
        ploidy <- getOption("seqarray.ploidy", 2L)
        err <- "No 'genotype/data', try seqAlleleFreq(, ref.allele=0)"
    }
    if (is.na(ploidy)) ploidy <- 2L

    # calculate
    if (is.null(ref.allele))
    {
        if (!gv) stop(err)
        seqParallel(parallel, gdsfile, split="by.variant",
            FUN = function(f, pg)
            {
                seqApply(f, c("genotype", "$num_allele"), as.is="list",
                    FUN=.cfunction("FC_AF_List"), .list_dup=FALSE, .useraw=NA,
                    .progress=.process_verbose(pg))
            }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                pg=verbose)
    } else if (is.numeric(ref.allele))
    {
        if (length(ref.allele) == 1L)
        {
            if (ref.allele == 0L)
            {
                seqParallel(parallel, gdsfile, split="by.variant",
                    FUN = function(f, pg, nm, mi, pl, cn)
                    {
                        .cfunction3("FC_AF_SetIndex")(0L, mi, pl)
                        seqApply(f, nm, as.is="double", FUN=.cfunction(cn),
                            .useraw=NA,
                            .progress=.process_verbose(pg))
                    }, .balancing=balancing, .status_file=TRUE,
                        .proc_time=verbose,
                        pg=verbose, nm=nm, mi=minor, pl=ploidy,
                        cn=ifelse(gv, "FC_AF_Ref", "FC_AF_DS_Ref"))
            } else {
                seqParallel(parallel, gdsfile, split="by.variant",
                    FUN = function(f, ref, pg, nm, mi, pl, cn)
                    {
                        .cfunction3("FC_AF_SetIndex")(ref, mi, pl)
                        seqApply(f, c(nm, "$num_allele"), as.is="double",
                            FUN=.cfunction(cn), .useraw=NA,
                            .progress=.process_verbose(pg))
                    }, .balancing=balancing, .status_file=TRUE,
                        .proc_time=verbose,
                        ref=ref.allele, pg=verbose, nm=nm, mi=minor, pl=ploidy,
                        cn=ifelse(gv, "FC_AF_Index", "FC_AF_DS_Index"))
            }
        } else {
            dm <- .seldim(gdsfile)
            if (length(ref.allele) != dm[3L])
                stop("'length(ref.allele)' should be 1 or the number of selected variants.")

            ref.allele <- as.integer(ref.allele)
            seqParallel(parallel, gdsfile, split="by.variant",
                .selection.flag=TRUE,
                FUN = function(f, selflag, ref, pg, nm, mi, pl, cn)
                {
                    s <- ref[selflag]
                    .cfunction3("FC_AF_SetIndex")(s, mi, pl)
                    seqApply(f, c(nm, "$num_allele"), as.is="double",
                        FUN=.cfunction(cn), .useraw=NA,
                        .progress=.process_verbose(pg))
                }, .balancing=balancing, .status_file=TRUE,
                    .proc_time=verbose,
                    ref=ref.allele, pg=verbose, nm=nm, mi=minor, pl=ploidy,
                    cn=ifelse(gv, "FC_AF_Index", "FC_AF_DS_Index"))
        }
    } else if (is.character(ref.allele))
    {
        dm <- .seldim(gdsfile)
        if (length(ref.allele) != dm[3L])
            stop("'length(ref.allele)' should be the number of selected variants.")

        seqParallel(parallel, gdsfile, split="by.variant",
            .selection.flag=TRUE,
            FUN = function(f, selflag, ref, pg, nm, mi, pl, cn)
            {
                s <- ref[selflag]
                .cfunction3("FC_AF_SetAllele")(s, mi, pl)
                seqApply(f, c(nm, "allele"), as.is="double",
                    FUN=.cfunction(cn), .useraw=NA,
                    .progress=.process_verbose(pg))
            }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                ref=ref.allele, pg=verbose, nm=nm, mi=minor, pl=ploidy,
                cn=ifelse(gv, "FC_AF_Allele", "FC_AF_DS_Allele"))
    } else
        stop("Invalid 'ref.allele'.")
}



#######################################################################
# Allele counts
#
seqAlleleCount <- function(gdsfile, ref.allele=0L, minor=FALSE,
    parallel=seqGetParallel(), balancing=NA, verbose=FALSE)
{
    # check
    stopifnot(is.logical(minor), length(minor)==1L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile) == 1L)
        if (isTRUE(verbose))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }

    # check genotypes
    gv <- .has_geno(gdsfile)
    if (gv)
    {
        nm <- "genotype"
        ploidy <- .dim(gdsfile)[1L]
        tp <- "integer"
    } else {
        nm <- .has_dosage(gdsfile)
        ploidy <- getOption("seqarray.ploidy", 2L)
        tp <- "double"
        err <- "No 'genotype/data', try seqAlleleFreq(, ref.allele=0)"
    }
    if (is.na(ploidy)) ploidy <- 2L

    # calculate
    if (is.null(ref.allele))
    {
        if (!gv) stop(err)
        seqParallel(parallel, gdsfile, split="by.variant",
            FUN = function(f, pg)
            {
                seqApply(f, c("genotype", "$num_allele"), margin="by.variant",
                    as.is="list", FUN = .cfunction("FC_AlleleCount"),
                    .useraw=NA, .list_dup=FALSE,
                    .progress=.process_verbose(pg))
            }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                pg=verbose)
    } else if (is.numeric(ref.allele))
    {
        if (length(ref.allele) == 1L)
        {
            if (ref.allele == 0L)
            {
                seqParallel(parallel, gdsfile, split="by.variant",
                    FUN = function(f, pg, tp, nm, mi, pl, cn)
                    {
                        .cfunction3("FC_AF_SetIndex")(0L, mi, pl)
                        seqApply(f, nm, as.is=tp, FUN=.cfunction(cn),
                            .useraw=NA,
                            .progress=.process_verbose(pg))
                    }, .balancing=balancing, .status_file=TRUE,
                        .proc_time=verbose,
                        pg=verbose, tp=tp, nm=nm, mi=minor, pl=ploidy,
                        cn=ifelse(gv, "FC_AC_Ref", "FC_AC_DS_Ref"))
            } else {
                seqParallel(parallel, gdsfile, split="by.variant",
                    FUN = function(f, ref, pg, tp, nm, mi, pl, cn)
                    {
                        .cfunction3("FC_AF_SetIndex")(ref, mi, pl)
                        seqApply(f, c(nm, "$num_allele"), as.is=tp,
                            FUN=.cfunction(cn), .useraw=NA,
                            .progress=.process_verbose(pg))
                    }, .balancing=balancing, .status_file=TRUE,
                        .proc_time=verbose, ref=ref.allele,
                        pg=verbose, tp=tp, nm=nm, mi=minor, pl=ploidy,
                        cn=ifelse(gv, "FC_AC_Index", "FC_AC_DS_Index"))
            }
        } else {
            dm <- .seldim(gdsfile)
            if (length(ref.allele) != dm[3L])
                stop("'length(ref.allele)' should be 1 or the number of selected variants.")

            ref.allele <- as.integer(ref.allele)
            seqParallel(parallel, gdsfile, split="by.variant",
                .selection.flag=TRUE,
                FUN = function(f, selflag, ref, pg, tp, nm, mi, pl, cn)
                {
                    s <- ref[selflag]
                    .cfunction3("FC_AF_SetIndex")(s, mi, pl)
                    seqApply(f, c(nm, "$num_allele"), as.is=tp,
                        FUN=.cfunction(cn), .useraw=NA,
                        .progress=.process_verbose(pg))
                }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                    ref=ref.allele, pg=verbose, tp=tp, nm=nm, mi=minor,
                    pl=ploidy, cn=ifelse(gv, "FC_AC_Index", "FC_AC_DS_Index"))
        }
    } else if (is.character(ref.allele))
    {
        dm <- .seldim(gdsfile)
        if (length(ref.allele) != dm[3L])
            stop("'length(ref.allele)' should be the number of selected variants.")

        seqParallel(parallel, gdsfile, split="by.variant",
            .selection.flag=TRUE,
            FUN = function(f, selflag, ref, pg, tp, nm, mi, pl, cn)
            {
                s <- ref[selflag]
                .cfunction3("FC_AF_SetAllele")(s, mi, pl)
                seqApply(f, c(nm, "allele"), as.is=tp, FUN=.cfunction(cn),
                    .useraw=NA,
                    .progress=.process_verbose(pg))
            }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
                ref=ref.allele, pg=verbose, tp=tp, nm=nm, mi=minor, pl=ploidy,
                cn=ifelse(gv, "FC_AC_Allele", "FC_AC_DS_Allele"))
    } else
        stop("Invalid 'ref.allele'.")
}



#######################################################################
# Get AF/MAF, AC/MAC and missing rate for variants
#

seqGetAF_AC_Missing <- function(gdsfile, minor=FALSE, alt=FALSE, ns=FALSE,
    parallel=seqGetParallel(), balancing=NA, verbose=FALSE)
{
    # check
    stopifnot(is.logical(minor), length(minor)==1L)
    stopifnot(is.logical(alt), length(alt)==1L)
    stopifnot(is.logical(ns), length(ns)==1L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    parallel <- .McoreParallel(parallel)
    njobs <- .NumParallel(parallel)

    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile) == 1L)
        if (isTRUE(verbose))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }

    # check genotypes
    dm <- .seldim(gdsfile)
    gv <- .has_geno(gdsfile)
    if (gv)
    {
        nm <- "genotype"
        ploidy <- dm[1L]
    } else {
        nm <- .has_dosage(gdsfile)
        ploidy <- getOption("seqarray.ploidy", 2L)
    }
    if (is.na(ploidy)) ploidy <- 2L

    # calculate
    m3s <- seqParallel(parallel, gdsfile, split="by.variant", .combine="list",
        FUN = function(f, pg, nm, pl, minor, alt, cn)
        {
            m3 <- matrix(0, nrow=3L, ncol=.seldim(f)[3L])
            .cfunction4("FC_AF_AC_MISS_Init")(m3, pl, minor, alt)
            seqApply(f, nm, as.is="none", FUN=.cfunction(cn), .useraw=NA,
                .progress=.process_verbose(pg))
            m3
        }, .balancing=balancing, .status_file=TRUE, .proc_time=verbose,
            pg=verbose, nm=nm, pl=ploidy, minor=minor, alt=alt,
            cn=ifelse(gv, "FC_AF_AC_MISS_Geno", "FC_AF_AC_MISS_DS"))

    # merge
    if (is.list(m3s)) m3s <- do.call(cbind, m3s)
    rv <- data.frame(af=m3s[1L,], ac=m3s[2L,], miss=m3s[3L,])
    if (gv) rv$ac <- as.integer(rv$ac)
    if (isTRUE(ns))
        rv$ns <- as.integer(round(dm[2L]*(1L-rv$miss)))

    # output
    rv
}



#######################################################################
# get 2-bit packed genotypes in a raw matrix
#

# deprecated
.seqGet2bGeno <- function(gdsfile, verbose=TRUE)
{
    seqGet2bGeno(gdsfile, samp_by_var=TRUE, verbose=verbose)
}

seqGet2bGeno <- function(gdsfile, samp_by_var=TRUE, ext_nbyte=0L,
    parallel=FALSE, nthread=1L, verbose=FALSE)
{
    # check
    if (is.character(gdsfile))
    {
        stopifnot(length(gdsfile)==1L)
        if (isTRUE(verbose))
            .cat("Open ", sQuote(basename(gdsfile)))
        gdsfile <- seqOpen(gdsfile, allow.duplicate=TRUE)
        on.exit(seqClose(gdsfile))
    } else {
        stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    }
    stopifnot(is.logical(samp_by_var), length(samp_by_var)==1L)
    stopifnot(is.numeric(ext_nbyte), length(ext_nbyte)==1L, ext_nbyte>=0L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    stopifnot(is.numeric(nthread), length(nthread)==1L, is.finite(nthread),
        nthread >= 1L)

    # get gds node
    nd <- index.gdsn(gdsfile, "genotype/data", silent=TRUE)
    if (!is.null(nd))
        varnm <- "$dosage_alt2"
    else if (!is.null(index.gdsn(gdsfile, "annotation/format/DS", silent=TRUE)))
        varnm <- "annotation/format/DS"
    else
        stop("No 'genotype' or 'annotation/format/DS' is available.")

    # a number is the number of threads instead of processes
    err <- "'nthread' should be 1 when 'parallel' is used."
    if (is.numeric(parallel))
    {
        if (length(parallel)!=1L || !is.finite(parallel) || parallel<1L)
            stop("'parallel' should be a positive integer, TRUE/FALSE or a cluster.")
        if (parallel > 1L && nthread > 1L) stop(err)
        nthread <- max(nthread, parallel)
        parallel <- FALSE
    }
    parallel <- .McoreParallel(parallel)
    njobs <- .NumParallel(parallel)
    if (njobs > 1L && nthread > 1L) stop(err)

    # get num of samples and variants
    dm <- .seldim(gdsfile)
    nsamp <- dm[2L]
    nvar  <- dm[3L]
    if (isTRUE(samp_by_var))
    {
        nr <- ceiling(nsamp/4L) + ext_nbyte
        nc <- nvar
    } else {
        nr <- ceiling(nvar/4L) + ext_nbyte
        nc <- nsamp
    }

    if (njobs == 1L)
    {
        # sequential processing
        gm <- matrix(as.raw(0xFF), nrow=nr, ncol=nc)
        if (nsamp<=0L || nvar<=0L) return(gm)
        if (nthread > 1L)
        {
            # multiple threads
            .Call(SEQ_Get2bGeno, gdsfile, varnm, gm, isTRUE(samp_by_var),
                as.integer(nthread))
        } else {
            # initialize
            .cfunction("FC_InitPackedGeno")(gm)
            # fill
            seqApply(gdsfile, varnm,
                FUN = .cfunction(if (isTRUE(samp_by_var))
                    "FC_SetPackedGenoSxV" else "FC_SetPackedGenoVxS"),
                as.is="none", .useraw=NA, .progress=verbose)
        }

    } else {
        # multicore processing
        # initialize
        if (isTRUE(parallel))
        {
            parallel <- makeCluster(njobs)
            on.exit(stopCluster(parallel), add=TRUE)
        }
        assign("geno", matrix(as.raw(0xFF), nrow=nr, ncol=nc), envir=.PkgEnv)
        on.exit(remove(geno, envir=.PkgEnv), add=TRUE)
        # process
        if (isTRUE(samp_by_var))
        {
            # block size
            bs <- ceiling(nvar/100L)
            # parallel loading
            seqParallel(parallel, gdsfile, FUN=function(gds, nr, varnm)
            {
                # initialize
                nc <- .seldim(gds)[3L]
                g <- matrix(as.raw(0xFF), nrow=nr, ncol=nc)
                .cfunction("FC_InitPackedGeno")(g)
                seqApply(gds, varnm, FUN=.cfunction("FC_SetPackedGenoSxV"),
                    as.is="none", .useraw=NA)
                # output
                list(i=process_block_index, g=g)
            }, .combine=function(x)
            {
                .cfunction4("FC_SetPackedGenoSubsetSxV")(.PkgEnv$geno, x$i, bs, x$g)
                remove(x)
                gc(FALSE, reset=TRUE)
                NULL
            }, .balancing=TRUE, .bl_size=bs, .bl_progress=verbose,
                nr=nr, varnm=varnm)
        } else {
            # block size
            bs <- ceiling(ceiling(nvar/100L)/4L) * 4L
            # parallel loading
            seqParallel(parallel, gdsfile, FUN=function(gds, nc, varnm)
            {
                # initialize
                nr <- ceiling(.seldim(gds)[3L]/4L)
                g <- matrix(as.raw(0xFF), nrow=nr, ncol=nc)
                .cfunction("FC_InitPackedGeno")(g)
                seqApply(gds, varnm, FUN=.cfunction("FC_SetPackedGenoVxS"),
                    as.is="none", .useraw=NA)
                # output
                list(i=process_block_index, g=g)
            }, .combine=function(x)
            {
                .cfunction4("FC_SetPackedGenoSubsetVxS")(.PkgEnv$geno, x$i, bs, x$g)
                remove(x)
                gc(FALSE, reset=TRUE)
                NULL
            }, .balancing=TRUE, .bl_size=bs, .bl_progress=verbose,
                nc=nc, varnm=varnm)
        }
        # output
        gm <- .PkgEnv$geno
    }

    # return
    gm
}
