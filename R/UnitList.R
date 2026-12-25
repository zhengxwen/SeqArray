#######################################################################
#
# Package Name: SeqArray
#
# Description: A list of units of selected variants
#


#######################################################################
# Filter out the unit variants according to MAF, MAC and missing rates
#
seqUnitFilterCond <- function(gdsfile, units, maf=NaN, mac=1L, missing.rate=NaN,
    minsize=1L, parallel=seqGetParallel(), balancing=NA, verbose=TRUE)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    stopifnot(inherits(units, "SeqUnitListClass"))
    stopifnot(is.numeric(maf), length(maf) %in% 1:2)
    stopifnot(is.numeric(mac), length(mac) %in% 1:2)
    stopifnot(is.numeric(missing.rate), length(missing.rate)==1L)
    stopifnot(is.numeric(minsize), length(minsize)==1L, minsize>=0L)
    stopifnot(is.logical(balancing), length(balancing)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)
    if (is.na(balancing))
        balancing <- isTRUE(getOption("seqarray.balancing", TRUE))

    # save state
    seqSetFilter(gdsfile, variant.sel=unlist(units$index), action="push+set",
        warn=FALSE, verbose=FALSE)
    on.exit({ seqSetFilter(gdsfile, action="pop", verbose=FALSE) })
    if (verbose)
    {
        dm <- .seldim(gdsfile)
        .cat("Dataset: ", .pretty(dm[2L]), " sample", .plural(dm[2L]),
            " x ", .pretty(dm[3L]), " variant", .plural(dm[3L]))
    }

    # calculate # of ref. allele and missing genotype
    if (verbose)
        cat("Calculating MAF, MAC and missing rates ...\n")
    # get MAF, MAC, missing rate
    v <- seqGetAF_AC_Missing(gdsfile, minor=TRUE, parallel=parallel,
        balancing=balancing, verbose=verbose)
    names(v) <- c("maf", "mac", "miss")
    # show maf, mac and missing rate
    if (verbose)
    {
        if (length(maf) == 1L)
            smaf <- paste0(">=", maf)
        else
            smaf <- paste0("[", maf[1L], ",", maf[2L], ")")
        if (length(mac) == 1L)
            smac <- paste0(">=", mac)
        else
            smac <- paste0("[", mac[1L], ",", mac[2L], ")")
        .cat("[Filter] MAF: ", smaf, "; MAC: ", smac, "; missing rate: ",
            ifelse(is.na(missing.rate), "no", paste0("<=", missing.rate)))
    }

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
    # exclude the variant if MAF or MAC is NA (i.e., no genotype), which is the
    #   same as seqSetFilterCond()
    sel[is.na(sel)] <- FALSE
    if (all(sel))
    {
        if (verbose) .cat("No variant excluded!")
    } else {
        if (verbose)
        {
            n <- length(sel) - sum(sel)
            .cat("Excluding ", .pretty(n), " variant", .plural(n), " ...")
        }
        # global sel according to all variants
        x <- rep(FALSE, .dim(gdsfile)[3L])
        x[seqGetData(gdsfile, "$variant_index")] <- sel
        sel <- x
        # for each unit
        units$index <- lapply(units$index, function(ii) {
            s <- sel[ii]
            if (all(s, na.rm=TRUE)) return(ii)
            ii[s]
        })
    }

    # check unit size
    x <- lengths(units$index) >= minsize
    if (!all(x))
    {
        if (verbose)
        {
            n <- length(x) - sum(x)
            .cat("Remove ", .pretty(n), " unit", .plural(n))
        }
        units <- seqUnitSubset(units, x)
    }
    units
}


#######################################################################
# Get a list of units of selected variants via sliding windows
# based on basepairs
#
seqUnitSlidingWindows <- function(gdsfile, win.size=5000L, win.shift=2500L,
    win.start=0L, dup.rm=TRUE, verbose=TRUE)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    stopifnot(is.numeric(win.size), length(win.size)==1L, win.size>0L)
    stopifnot(is.numeric(win.shift), length(win.shift)==1L, win.shift>0L)
    stopifnot(is.numeric(win.start), is.finite(win.start),
        length(win.start)==1L)
    stopifnot(is.logical(dup.rm), length(dup.rm)==1L)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    # save state
    seqSetFilter(gdsfile, action="push", verbose=FALSE)
    on.exit({ seqSetFilter(gdsfile, action="pop", verbose=FALSE) })

    # chromosome list
    chrlst <- unique(seqGetData(gdsfile, "chromosome"))
    if (length(chrlst) <= 0L) stop("No selected variant!")
    ans_tab <- ans_idx <- NULL
    for (chr in chrlst)
    {
        if (verbose)
            cat("Chromosome ", chr, ", ", sep="")
        seqSetFilterChrom(gdsfile, include=chr, intersect=TRUE, verbose=FALSE)
        idx <- which(seqGetFilter(gdsfile)$variant.sel)
        pos <- seqGetData(gdsfile, "position")
        if (!isFALSE(is.unsorted(pos)))
        {
            i <- order(pos)
            pos <- pos[i]; idx <- idx[i]
        }
        # generated by sliding windows
        v <- .Call(SEQ_Unit_SlidingWindows, pos, idx, win.size, win.shift,
            win.start, dup.rm, integer(length(pos)))
        names(v[[2L]]) <- rep(paste0("chr", chr), length(v[[2L]]))
        ans_idx <- c(ans_idx, v[[2L]])
        v <- v[[1L]]
        ans_tab <- rbind(ans_tab, data.frame(
            chr=rep(chr, length(v)), start=v, end=as.integer(v+win.size-1L),
            stringsAsFactors=FALSE))
        if (verbose)
            cat("# of units: ", length(v), "\n", sep="")
        # reset
        seqSetFilter(gdsfile, action="pop", verbose=FALSE)
        seqSetFilter(gdsfile, action="push", verbose=FALSE)
    }
    if (verbose)
        cat("# of units in total: ", length(ans_idx), "\n", sep="")

    # output
    ans <- list(desp=ans_tab, index=ans_idx)
    class(ans) <- "SeqUnitListClass"
    ans
}


#######################################################################
# Create, subset and merge the units
#
seqUnitCreate <- function(idx, desp=NULL)
{
    # check
    stopifnot(is.list(idx))
    stopifnot(is.null(desp) | is.data.frame(desp))
    if (is.data.frame(desp))
        stopifnot(length(idx) == nrow(desp))
    if (is.null(desp))
        desp <- data.frame(id=seq_along(idx))
    rownames(desp) <- NULL
    for (i in seq_along(idx))
    {
        k <- idx[[i]]
        if (is.numeric(k) && is.vector(k))
        {
            if (anyNA(k) || any(k < 1L, na.rm=TRUE))
            {
                idx[[i]] <- k[!is.na(k) & (k >= 1L)]
            }
        } else
            stop(sprintf("idx[[%d]] should be a numeric index vector.", i))
    }

    # output
    ans <- list(desp=desp, index=idx)
    class(ans) <- "SeqUnitListClass"
    ans
}

seqUnitSubset <- function(units, i)
{
    # check
    stopifnot(inherits(units, "SeqUnitListClass"))
    stopifnot(is.vector(i), is.numeric(i) | is.logical(i))
    n <- length(units$index)
    if (is.logical(i))
    {
        if (n != length(i))
            stop("'i' should be a logical vector of length ", n, ".")
        i[is.na(i)] <- FALSE
    } else {
        x <- (1L <= i) & (i <= n)
        if (anyNA(x))
            stop("'i' should not have NA.")
        if (!all(x))
            stop("'i' should be between 1 and ", n, ".")
    }

    # output
    v <- units$desp[i, ]
    if (!is.data.frame(v))  # if only one column
    {
        v <- data.frame(v)
        names(v) <- names(units$desp)
    }
    rownames(v) <- NULL
    units$desp <- v
    units$index <- units$index[i]
    units
}

seqUnitMerge <- function(...)
{
    # check
    args <- list(...)
    stopifnot(length(args) >= 1L)
    for (i in seq_along(args))
        stopifnot(inherits(args[[i]], "SeqUnitListClass"))
    # output
    if (length(args) == 1L) return(args[[1L]])
    ans <- list(desp=NULL, index=NULL)
    ans$desp <- Reduce(rbind, lapply(args, function(x) x$desp))
    rownames(ans$desp) <- NULL
    ans$index <- unlist(lapply(args, function(x) x$index), recursive=FALSE)
    class(ans) <- "SeqUnitListClass"
    ans
}

seqUnitSetDiff <- function(ut1, ut2, drop=TRUE)
{
    # check
    stopifnot(inherits(ut1, "SeqUnitListClass"))
    stopifnot(inherits(ut2, "SeqUnitListClass"))
    stopifnot(is.logical(drop), length(drop)==1L)
    # the units of ut1 and ut2 with the same name (a name can be used by more
    #   than one unit, e.g., "chr1" in the units of sliding windows), or all
    #   units if there is no name
    idx <- ut1$index
    nm1 <- names(idx); nm2 <- names(ut2$index)
    if (is.null(nm1) || is.null(nm2))
        nm1 <- nm2 <- ""
    i1 <- split(seq_along(idx), rep_len(nm1, length(idx)))
    i2 <- split(seq_along(ut2$index), rep_len(nm2, length(ut2$index)))
    i2 <- i2[match(names(i1), names(i2))]
    # setdiff, using a flag for each variant
    flag <- logical(max(0L, unlist(idx), unlist(ut2$index)))
    for (k in seq_along(i1))
    {
        v <- unlist(ut2$index[i2[[k]]], use.names=FALSE)
        if (length(v) <= 0L) next
        flag[v] <- TRUE
        for (i in i1[[k]]) idx[[i]] <- idx[[i]][!flag[idx[[i]]]]
        flag[v] <- FALSE
    }
    ut1$index <- idx
    # drop empty units
    if (isTRUE(drop))
    {
        x <- lengths(ut1$index) > 0L
        if (!all(x))
        {
            ut1$desp <- ut1$desp[x, , drop=FALSE]
            rownames(ut1$desp) <- NULL
            ut1$index <- ut1$index[x]
        }
    }
    # output
    ut1
}


#######################################################################
# Apply a user-defined function to each unit
#

# call FUN(x, ...) on the units in the i-th block in a worker of BiocParallel,
#   using the file opened in .bp_init_worker()
.bp_do_unit <- function(i, .fun, .args, .units, .var.name, .bl_size, .useraw,
    .padNA, .tolist, .envir, .init)
{
    .bp_init_worker(i, .init)
    .set_proc_block(i, NULL)
    f <- .PkgEnv$bp_worker$gdsfile
    # chuck size
    k <- (i - 1L) * .bl_size
    b <- min(.bl_size, length(.units) - k)
    rv <- vector("list", b)
    # set variant filter for each sub unit
    for (j in seq_len(b))
    {
        seqSetFilter(f, variant.sel=.units[[j+k]], verbose=FALSE)
        x <- seqGetData(f, .var.name, .useraw, .padNA, .tolist, .envir)
        v <- do.call(.fun, c(list(x), .args), quote=TRUE)
        if (!is.null(v)) rv[[j]] <- v
    }
    # return
    rv
}

seqUnitApply <- function(gdsfile, units, var.name, FUN,
    as.is=c("none", "list", "unlist"), parallel=FALSE, ..., .bl_size=256L,
    .progress=FALSE, .useraw=FALSE, .padNA=TRUE, .tolist=FALSE, .envir=NULL,
    .package=NULL)
{
    # check
    stopifnot(inherits(gdsfile, "SeqVarGDSClass"))
    stopifnot(inherits(units, "SeqUnitListClass"))
    stopifnot(is.character(var.name))
    FUN <- match.fun(FUN)
    stopifnot(length(units) > 0L)
    as.is <- match.arg(as.is)
    stopifnot(is.numeric(.bl_size), length(.bl_size)==1L, .bl_size>0L)
    stopifnot(is.logical(.progress), length(.progress)==1L)
    stopifnot(is.logical(.useraw), length(.useraw)==1L)
    stopifnot(is.logical(.padNA), length(.padNA)==1L)
    stopifnot(is.null(.envir) || is.environment(.envir) || is.list(.envir))
    stopifnot(is.null(.package) || is.character(.package))

    # further check units
    stopifnot(is.data.frame(units$desp))
    stopifnot(is.list(units$index))
    stopifnot(nrow(units$desp) == length(units$index))
    stopifnot(all(sapply(units$index, is.integer)))

    # initialize internally
    .clear_varmap(gdsfile)
    .init_proc()

    # get the number of workers
    parallel <- .McoreParallel(parallel)
    njobs <- .NumParallel(parallel)
    if (njobs == 1L)
    {
        # load the packages
        .load_package(.package)
        # save state
        seqFilterPush(gdsfile)
        on.exit(seqFilterPop(gdsfile))
        # progress info
        n <- length(units$index)
        progress <- if (.progress) .seqProgress(n) else NULL
        # for-loop
        ans <- vector("list", n)
        for (i in 1:n)
        {
            seqSetFilter(gdsfile, variant.sel=units$index[[i]], verbose=FALSE)
            x <- seqGetData(gdsfile, var.name, .useraw, .padNA, .tolist, .envir)
            v <- FUN(x, ...)
            if (!is.null(v)) ans[[i]] <- v
            if (!is.null(progress)) .seqProgForward(progress, 1L)
        }
        # release progress info bar
        remove(progress)

    } else if (inherits(parallel, "BiocParallelParam"))
    {
        # multiple cores with BiocParallel

        # parameters for load balancing
        n <- length(units$index)
        .bl_size <- as.integer(.bl_size)
        if (is.na(.bl_size) || (.bl_size * njobs > n))
        {
            .bl_size <- n %/% njobs
            if (.bl_size <= 0L) .bl_size <- 1L
        }
        ntot <- as.integer(ceiling(n / .bl_size))

        # start the workers if needed, so that they are kept during this call
        isup <- BiocParallel::bpisup(parallel)
        if (!isup) BiocParallel::bpstart(parallel)
        token <- .bp_token()
        # the file is opened once in each worker with the sample selection
        init <- list(token=token, pkgname=attr(gdsfile$filename, "pkgname"),
            package=.package, cnt=njobs, blcnt=ntot, gds.fn=gdsfile$filename,
            sel=list(.compress(.Call(SEQ_GetSpaceSample, gdsfile)), NULL))
        # finalize the workers on exit, and stop the workers if started here
        on.exit(.bp_done(parallel, isup, token), add=TRUE)

        # progress information
        progress <- if (.progress) .seqProgress(n) else NULL
        updatefun <- if (.progress)
            function(i) .seqProgForward(progress, .bl_size) else NULL
        # distributed for-loop
        ans <- .bp_dynamic_call(parallel, ntot, .dofun = .bp_do_unit,
            .combinefun="list", .updatefun=updatefun, .fun=FUN,
            .args=list(...), .units=units$index, .var.name=var.name,
            .bl_size=.bl_size, .useraw=.useraw, .padNA=.padNA,
            .tolist=.tolist, .envir=.envir, .init=init)
        ans <- unlist(ans, recursive=FALSE)
        # release progress info bar
        remove(progress)

    } else {
        # multiple cores

        # parameters for load balancing
        n <- length(units$index)
        .bl_size <- as.integer(.bl_size)
        if (is.na(.bl_size) || (.bl_size * njobs > n))
        {
            .bl_size <- n %/% njobs
            if (.bl_size <= 0L) .bl_size <- 1L
        }
        ntot <- as.integer(ceiling(n / .bl_size))

        # multiple processes
        if (.IsForking(parallel))
        {
            # forking
            .PkgEnv$gdsfile <- gdsfile
            .PkgEnv$units <- units$index
            .PkgEnv$var.name <- var.name
            .PkgEnv$envir <- .envir
            # load the packages before forking
            .load_package(.package)
            parallel <- parallel::makeForkCluster(njobs)
            on.exit({
                with(.PkgEnv, gdsfile <- units <- var.name <- envir <- NULL)
                stopCluster(parallel)
            })
        } else {
            need_cluster <- is.numeric(parallel) || is.logical(parallel)
            if (need_cluster)
            {
                # no forking on windows
                parallel <- makeCluster(njobs)
            }
            # distribute the parameters to each node
            clusterCall(parallel, function(fn, ut, vn, ss, env, pkg)
            {
                .load_package(attr(fn, "pkgname"))
                .load_package(pkg)
                f <- SeqArray::seqOpen(fn, allow.duplicate=TRUE)
                .PkgEnv$gdsfile <- f
                ss <- .decompress(ss)
                SeqArray::seqSetFilter(f, sample.sel=ss, verbose=FALSE)
                .PkgEnv$units <- ut
                .PkgEnv$var.name <- vn
                .PkgEnv$envir <- env
                invisible()
            }, fn=gdsfile$filename, ut=units$index, vn=var.name,
                ss=.compress(.Call(SEQ_GetSpaceSample, gdsfile)),
                env=.envir, pkg=.package)
            # finalize
            on.exit({
                clusterCall(parallel, function() {
                    SeqArray::seqClose(.PkgEnv$gdsfile)
                    with(.PkgEnv, gdsfile <- units <- var.name <- envir <- NULL)
                })
            })
            if (need_cluster)
                on.exit(stopCluster(parallel), add=TRUE)
        }
        # initialize internally
        clusterApply(parallel, 1:njobs,
            function(i, njobs) .init_proc(i, njobs), njobs=njobs)

        # progress information
        progress <- if (.progress) .seqProgress(n) else NULL
        updatefun <- if (.progress)
            function(i) .seqProgForward(progress, .bl_size) else NULL
        # distributed for-loop
        ans <- .DynamicClusterCall(parallel, ntot,
            .fun = function(i, FUN, .useraw, .bl_size, ...)
        {
            # chuck size
            b <- .bl_size
            k <- (i - 1L) * b
            if (k + b > length(.PkgEnv$units))
                b <- length(.PkgEnv$units) - k
            # temporary
            f <- .PkgEnv$gdsfile
            vn <- .PkgEnv$var.name
            env <- .PkgEnv$envir
            rv <- vector("list", b)
            # set variant filter for each sub unit
            for (j in seq_len(b))
            {
                seqSetFilter(f, variant.sel=.PkgEnv$units[[j+k]], verbose=FALSE)
                x <- seqGetData(f, vn, .useraw, .padNA, .tolist, env)
                v <- FUN(x, ...)
                if (!is.null(v)) rv[[j]] <- v
            }
            # return
            rv
        }, .combinefun="list", .updatefun=updatefun,
            FUN=FUN, .useraw=.useraw, .bl_size=.bl_size, ...)
        ans <- unlist(ans, recursive=FALSE)
        # release progress info bar
        remove(progress)
    }

    # output
    if (as.is == "unlist")
        ans <- unlist(ans, recursive=FALSE)
    else if (as.is == "none")
        ans <- invisible()
    ans
}


print.SeqUnitListClass <- function(x, ...) str(x, list.len=6L)

summary.SeqUnitListClass <- function(object, ...)
{
    .cat("# of units: ", length(object$index))
    .cat("# of variants in total: ",
        .pretty(length(unique(unlist(object$index, use.names=FALSE)))))
    v <- lengths(object$index, use.names=FALSE)
    .cat("Avg # of variants per unit: ", mean(v))
    .cat("Median # of variants in a unit: ", median(v))
    .cat("Min # of variants in a unit: ", min(v))
    .cat("Max # of variants in a unit: ", max(v))
    .cat("SD # of variants in a unit: ", sd(v))
    invisible()
}
