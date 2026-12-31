###########################################################################
#
# Test SeqArray functions
#

library(SeqArray)
library(parallel)
library(RUnit)


.create_valid_data <- function()
{
	# open the GDS file
	gds.fn <- seqExampleFileName("gds")
	f <- seqOpen(gds.fn)
	on.exit(seqClose(f))

	set.seed(1000)
	samp.id <- seqGetData(f, "sample.id")
	variant.id <- seqGetData(f, "variant.id")

	# get results
	fcAlleleFreq <- list(
		d1=seqAlleleFreq(f, NULL),
		d2=seqAlleleFreq(f, 0L),
		d3=seqAlleleFreq(f, sample(c(0L,1L), length(variant.id), replace=TRUE)),
		d4=seqAlleleFreq(f, toupper(seqGetData(f, "annotation/info/AA")$data))
	)

	# validation data
	Valid <- list(
		fcAlleleFreq = fcAlleleFreq
	)
	save(Valid, file="Valid.RData", compress="xz")

	invisible()
}


# load the validation data
Valid <- get(load(system.file("unitTests", "data", "Valid.RData",
	package="SeqArray", mustWork=TRUE)))


test_allele_freq <- function()
{
	num.cores <- 2L

	# open the GDS file
	gds.fn <- seqExampleFileName("gds")
	f <- seqOpen(gds.fn)
	on.exit(seqClose(f))

	samp.id <- seqGetData(f, "sample.id")
	variant.id <- seqGetData(f, "variant.id")

	# get results
	for (p in 1L:num.cores)
	{
		d <- seqAlleleFreq(f, NULL, parallel=p)
		checkEquals(Valid$fcAlleleFreq$d1, d, paste0("seqAlleleFreq 1:", p))
	}

	for (p in 1L:num.cores)
	{
		d <- seqAlleleFreq(f, 0L, parallel=p)
		checkEquals(Valid$fcAlleleFreq$d2, d, paste0("seqAlleleFreq 2:", p))
	}

	for (p in 1L:num.cores)
	{
		# 'Rounding' was the default in versions prior to R_3.6.0
		# it is used for reproduction of the results created by R (v3.5.2)
		tryCatch(suppressWarnings(RNGkind("Mersenne-Twister", "Inversion", "Rounding")),
			error=function(e) FALSE)
		set.seed(1000)
		d <- seqAlleleFreq(f, sample(c(0L,1L), length(variant.id),
			replace=TRUE), parallel=p)
		checkEquals(Valid$fcAlleleFreq$d3, d, paste0("seqAlleleFreq 3:", p))
	}

	for (p in 1L:num.cores)
	{
		d <- seqAlleleFreq(f, seqGetData(f, "annotation/info/AA"), parallel=p)
		checkEquals(Valid$fcAlleleFreq$d4, d, paste0("seqAlleleFreq 4:", p))
	}

	invisible()
}


test_random_genotype <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	seqResetFilter(f)
	gm <- seqGetData(f, "genotype")

	set.seed(100)
	for (i in 1:10)
	{
		x <- sample.int(dim(gm)[3L], round(dim(gm)[3L]/3))
		y <- sample.int(dim(gm)[2L], round(dim(gm)[2L]/3))
		seqSetFilter(f, variant.sel=x, sample.sel=y, verbose=FALSE)
		m1 <- seqGetData(f, "genotype")

		f1 <- rep(FALSE, dim(gm)[3L]); f1[x] <- TRUE
		f2 <- rep(FALSE, dim(gm)[2L]); f2[y] <- TRUE
		m2 <- gm[, f2, f1]
		checkEquals(m1, m2, "genotype: random access")
	}

	invisible()
}


test_dosage <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	gm <- seqGetData(f, "genotype")
	dm <- seqGetData(f, "$dosage")
	dimnames(dm) <- NULL
	m <- (gm[1L,,]==0L) + (gm[2L,,]==0L)
	checkEquals(dm, m, "dosage, integer")

	gm <- seqGetData(f, "genotype", .useraw=TRUE)
	dm <- seqGetData(f, "$dosage", .useraw=TRUE)
	dimnames(dm) <- NULL
	m <- (gm[1L,,]==0L) + (gm[2L,,]==0L)
	m[gm[1L,,]==255L | gm[2L,,]==255L] <- 255L
	m <- as.raw(m)
	dim(m) <- dim(dm)
	checkEquals(dm, m, "dosage, raw")

	invisible()
}


test_random_dosage <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	seqResetFilter(f)
	gm <- seqGetData(f, "$dosage")

	set.seed(200)
	for (i in 1:10)
	{
		x <- sample.int(dim(gm)[2L], round(dim(gm)[2L]/3))
		y <- sample.int(dim(gm)[1L], round(dim(gm)[1L]/3))
		seqSetFilter(f, variant.sel=x, sample.sel=y, verbose=FALSE)
		m1 <- seqGetData(f, "$dosage")

		f1 <- rep(FALSE, dim(gm)[2L]); f1[x] <- TRUE
		f2 <- rep(FALSE, dim(gm)[1L]); f2[y] <- TRUE
		m2 <- gm[f2, f1]
		checkEquals(m1, m2, "dosage: random access")
	}

	invisible()
}


test_random_phase <- function()
{
	# open the GDS file
	file.copy(seqExampleFileName("gds"), "test.gds", overwrite=TRUE)

	f <- openfn.gds("test.gds", FALSE)
	m <- read.gdsn(index.gdsn(f, "phase/data"))
	s <- sample.int(2, length(m), TRUE) - 1L
	dim(s) <- dim(m)
	add.gdsn(index.gdsn(f, "phase"), "data", s, replace=TRUE)
	closefn.gds(f)

	f <- seqOpen("test.gds")
	seqResetFilter(f)
	gm <- seqGetData(f, "phase")

	set.seed(300)
	for (i in 1:10)
	{
		x <- sample.int(dim(gm)[2L], round(dim(gm)[2L]/3))
		y <- sample.int(dim(gm)[1L], round(dim(gm)[1L]/3))
		seqSetFilter(f, variant.sel=x, sample.sel=y, verbose=FALSE)
		m1 <- seqGetData(f, "phase")

		f1 <- rep(FALSE, dim(gm)[2L]); f1[x] <- TRUE
		f2 <- rep(FALSE, dim(gm)[1L]); f2[y] <- TRUE
		m2 <- gm[f2, f1]
		checkEquals(m1, m2, "phasing information: random access (1)")

		v <- seqApply(f, "phase", function(x) x, as.is="list")
		m3 <- matrix(unlist(v), nrow=length(v[[1L]]))
		checkEquals(m1, m3, "phasing information: random access (2)")
	}

	# close the GDS file
	seqClose(f)
	unlink("test.gds", force=TRUE)

	invisible()
}


test_random_info <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	set.seed(200)
	num <- seqSummary(f, "genotype", check="none", verbose=FALSE)$dim[3L]

	for (nm in ls.gdsn(index.gdsn(f, "annotation/info")))
	{
		seqResetFilter(f, verbose=FALSE)
		dat <- seqGetData(f, paste0("annotation/info/", nm), .padNA=FALSE)
		if (is.list(dat)) dat <- dat$data
		dimnames(dat) <- NULL

		for (i in 1:5)
		{
			idx <- sample.int(num, num)
			rv <- vector("list", length(idx))
			for (k in idx)
			{
				seqSetFilter(f, variant.sel=k, verbose=FALSE)
				d <- unlist(seqApply(f, paste0("annotation/info/", nm),
					function(x) x, as.is="list"), recursive=FALSE)
				if (!is.null(d)) rv[[k]] <- d
			}

			m <- unlist(rv)
			checkEquals(dat, m, sprintf("INFO (%s): random access", nm))
		}
	}

	invisible()
}


test_random_format <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	seqResetFilter(f)
	dat <- seqGetData(f, "annotation/format/DP", .padNA=FALSE)
	y <- dat$data
	dimnames(y) <- NULL

	set.seed(200)
	for (i in 1:5)
	{
		idx <- sample.int(length(dat$length), length(dat$length))
		rv <- vector("list", length(idx))
		for (k in idx)
		{
			seqSetFilter(f, variant.sel=k, verbose=FALSE)
			d <- unlist(seqApply(f, "annotation/format/DP", function(x) x,
				as.is="list"), recursive=FALSE)
			rv[[k]] <- d
		}

		m <- matrix(unlist(rv), nrow=length(d))
		checkEquals(y, m, "FORMAT: random access")
	}

	invisible()
}


test.apply_vs_blockapply <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	n <- seqSummary(f, "genotype", verbose=FALSE)$dim[3L]

	# randoms variant set
	set.seed(1000)
	seqSetFilter(f, variant.sel=sample.int(n, 2/3*n))

	# genotype
	v1 <- seqApply(f, "genotype", function(x) mean(x, na.rm=TRUE),
		as.is="double")
	v2 <- seqBlockApply(f, "genotype", function(x)
		colMeans(x, na.rm=TRUE, dims=2L), as.is="unlist", bsize=128L)
	checkEquals(v1, v2, "Apply vs BlockApply: genotype")

	# phase
	v1 <- seqApply(f, "phase", function(x) mean(x, na.rm=TRUE),
		as.is="double")
	v2 <- seqBlockApply(f, "phase", function(x)
		colMeans(x, na.rm=TRUE), as.is="unlist", bsize=128L)
	checkEquals(v1, v2, "Apply vs BlockApply: phase")

	# annotation/info/AC
	v1 <- seqApply(f, "annotation/info/AC", function(x) x, as.is="double")
	v2 <- seqBlockApply(f, "annotation/info/AC", function(x) x,
		as.is="unlist", bsize=128L)
	checkEquals(v1, v2, "Apply vs BlockApply: AC")

	# annotation/info/BN
	v1 <- seqApply(f, "annotation/info/BN", function(x) x, as.is="double")
	v2 <- seqBlockApply(f, "annotation/info/BN", function(x) x,
		as.is="unlist", bsize=128L)
	checkEquals(v1, v2, "Apply vs BlockApply: BN")

	# annotation/format/DP
	v1 <- seqApply(f, "annotation/format/DP", function(x) mean(x, na.rm=TRUE),
		as.is="double")
	v2 <- seqBlockApply(f, "annotation/format/DP", function(x) {
			if (inherits(x, "SeqVarDataList"))
				colMeans(x$data, na.rm=TRUE)
			else
				colMeans(x, na.rm=TRUE)
		}, as.is="unlist", bsize=128L)
	checkEquals(v1, v2, "Apply vs BlockApply: DP")

	invisible()
}


test.dosage_alt <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	# check integer
	g1 <- seqGetData(f, "$dosage")
	g2 <- seqGetData(f, "$dosage_alt")
	checkEquals(is.na(g1), is.na(g2), "GetData (int genotype): missing genotypes")
	g <- g1 + g2
	checkEquals(unique(c(g)), c(NA, 2L), "GetData (int genotype): sum of dosage and dosage_alt")

	# check RAW
	g1 <- seqGetData(f, "$dosage", .useraw=TRUE)
	g2 <- seqGetData(f, "$dosage_alt", .useraw=TRUE)
	checkEquals(g1==0xFF, g2==0xFF, "GetData (RAW genotype): missing genotypes")
	g <- as.integer(g1) + as.integer(g2)
	checkEquals(unique(g), c(510L, 2L), "GetData (RAW genotype): sum of dosage and dosage_alt")

	invisible()
}


test.parallel_balancing <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	# test 1
	p0 <- seqGetData(f, "position")

	p1 <- seqParallel(2, f, function(gds) seqGetData(gds, "position"))
	checkEquals(p0, p1, "Parallel load balancing: test 1 (1)")
	p2 <- seqParallel(2, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p2, "Parallel load balancing: test 1 (2)")
	p3 <- seqParallel(1, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p3, "Parallel load balancing: test 1 (3)")
	p4 <- seqParallel(2, f, function(gds, flag) p0[flag],
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE, .selection.flag=TRUE)
	checkEquals(p0, p4, "Parallel load balancing: test 1 (4)")

	cl <- makeCluster(2)
	p5 <- seqParallel(cl, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p5, "Parallel load balancing: test 1 (5)")
	p6 <- seqParallel(cl, f, function(gds, flag) p0[flag],
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE, .selection.flag=TRUE)
	checkEquals(p0, p6, "Parallel load balancing: test 1 (6)")
	stopCluster(cl)

	# test 2
	set.seed(1000)
	sel <- sample(c(FALSE, TRUE), length(p0), replace=TRUE)
	p0 <- p0[sel]
	seqSetFilter(f, variant.sel=sel)

	p1 <- seqParallel(2, f, function(gds) seqGetData(gds, "position"))
	checkEquals(p0, p1, "Parallel load balancing: test 2 (1)")
	p2 <- seqParallel(2, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p2, "Parallel load balancing: test 2 (2)")
	p3 <- seqParallel(1, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p3, "Parallel load balancing: test 2 (3)")
	p4 <- seqParallel(2, f, function(gds, flag) p0[flag],
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE, .selection.flag=TRUE)
	checkEquals(p0, p4, "Parallel load balancing: test 2 (4)")

	cl <- makeCluster(2)
	p5 <- seqParallel(cl, f, function(gds) seqGetData(gds, "position"),
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE)
	checkEquals(p0, p5, "Parallel load balancing: test 2 (5)")
	p6 <- seqParallel(cl, f, function(gds, flag) p0[flag],
		.balancing=TRUE, .bl_size=5, .bl_progress=TRUE, .selection.flag=TRUE)
	checkEquals(p0, p6, "Parallel load balancing: test 2 (6)")
	stopCluster(cl)

	invisible()
}


test.parallel_cluster <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"), allow.duplicate=TRUE)
	on.exit(seqClose(f))
	cl <- makeCluster(2)
	on.exit(stopCluster(cl), add=TRUE)

	# the package in attr(gdsfile$filename, "pkgname") is loaded in the nodes
	units <- seqUnitSlidingWindows(f, win.size=50000L, win.shift=25000L,
		verbose=FALSE)
	f2 <- f
	f2$filename <- structure(f$filename, pkgname="tools")
	v <- seqUnitApply(f2, units, "genotype", function(x) file_ext("a.txt"),
		as.is="unlist", parallel=cl)
	checkIdentical(rep("txt", length(units$index)), v,
		"seqUnitApply() with a cluster, pkgname")

	# split="none", each process uses all selected samples and variants
	seqSetFilter(f, sample.sel=1:10, variant.sel=seq(1L, 1348L, 2L),
		verbose=FALSE)
	v <- seqParallel(cl, f, function(g) SeqArray:::.seldim(g)[2:3],
		split="none", .combine="list")
	checkIdentical(rep(list(c(10L, 674L)), 2L), v,
		"seqParallel(, split='none') with a cluster")

	# no more processes than the selected variants or samples
	seqSetFilter(f, sample.sel=5L, variant.sel=3L, verbose=FALSE)
	pv <- function(g) c(SeqArray:::.seldim(g)[2:3], SeqArray:::process_index,
		SeqArray:::process_count)
	for (bl in c(FALSE, TRUE))
	{
		for (sp in c("by.variant", "by.sample"))
		{
			v <- seqParallel(cl, f, pv, split=sp, .balancing=bl,
				.combine="list")
			checkIdentical(list(c(1L, 1L, 1L, 1L)), v, paste0(
				"seqParallel() with a cluster, 1 selected, ", sp,
				", .balancing=", bl))
		}
	}

	# the status files are removed
	seqResetFilter(f, verbose=FALSE)
	st <- list.files(".", "^_parallel_.*\\.txt$")
	for (bl in c(FALSE, TRUE))
	{
		seqParallel(cl, f, function(g) NULL, .balancing=bl, .status_file=TRUE)
		checkIdentical(st, list.files(".", "^_parallel_.*\\.txt$"),
			paste0("seqParallel() with a cluster, .status_file=TRUE, ",
			".balancing=", bl))
	}

	invisible()
}


test.sp_dosage <- function()
{
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	g1 <- seqGetData(f, "$dosage_alt")
	g2 <- seqGetData(f, "$dosage_sp")
	g3 <- seqGetData(f, "$dosage_sp", .useraw=TRUE)

	g1 <- as(g1, "sparseMatrix")
	dimnames(g1) <- list(NULL, NULL)

	checkEquals(g1, g2, "Sparse matrix for dosages")
	checkEquals(g2, g3, "Sparse matrix for dosages")

	invisible()
}


test.apply_ref_alt_numallele <- function()
{
	# open the GDS file
	f <- seqOpen(seqExampleFileName("gds"))
	on.exit(seqClose(f))

	# test $ref: seqApply vs seqGetData
	v1 <- seqApply(f, "$ref", function(x) x, as.is="character")
	v2 <- seqGetData(f, "$ref")
	checkEquals(v1, v2, "seqApply $ref vs seqGetData $ref")

	# test $alt: seqApply vs seqGetData
	v1 <- seqApply(f, "$alt", function(x) x, as.is="character")
	v2 <- seqGetData(f, "$alt")
	checkEquals(v1, v2, "seqApply $alt vs seqGetData $alt")

	# test $num_allele: seqApply vs seqGetData
	v1 <- seqApply(f, "$num_allele", function(x) x, as.is="integer")
	v2 <- seqGetData(f, "$num_allele")
	checkEquals(v1, v2, "seqApply $num_allele vs seqGetData $num_allele")

	# test with a subset of variants
	set.seed(500)
	n <- seqSummary(f, "genotype", check="none", verbose=FALSE)$dim[3L]
	seqSetFilter(f, variant.sel=sample.int(n, n %/% 2), warn=FALSE, verbose=FALSE)

	v1 <- seqApply(f, "$ref", function(x) x, as.is="character")
	v2 <- seqGetData(f, "$ref")
	checkEquals(v1, v2, "seqApply $ref vs seqGetData $ref (subset)")

	v1 <- seqApply(f, "$alt", function(x) x, as.is="character")
	v2 <- seqGetData(f, "$alt")
	checkEquals(v1, v2, "seqApply $alt vs seqGetData $alt (subset)")

	v1 <- seqApply(f, "$num_allele", function(x) x, as.is="integer")
	v2 <- seqGetData(f, "$num_allele")
	checkEquals(v1, v2, "seqApply $num_allele vs seqGetData $num_allele (subset)")

	invisible()
}


test.file_split <- function()
{
	# each variant should be assigned to exactly one process
	for (n in c(2:60, 199L, 1000L, 4097L))
	{
		for (p in 2:min(n, 16L))
		{
			for (st in c(1L, 8L, 1000L, 200001L))
			{
				v <- SeqArray:::.file_split(n, p, st)
				i <- unlist(mapply(function(s, k) s + seq_len(k) - 1, v[[1L]],
					v[[2L]], SIMPLIFY=FALSE))
				msg <- sprintf("count=%d, pnum=%d, start=%d", n, p, st)
				checkEquals(i, seq.int(st, length.out=n), msg)
				# the start of an empty part is also within the range
				checkTrue(all(v[[1L]] >= st & v[[1L]] < st + n), msg)
			}
		}
	}
}


test.vcf_parallel_start <- function()
{
	# import part of the VCF file, serial vs parallel
	vcf.fn <- seqExampleFileName("vcf")
	fn <- c(tempfile(fileext=".gds"), tempfile(fileext=".gds"))
	on.exit(unlink(fn))
	# start, count; the last one has an empty part (see test.file_split() for
	#   more processes)
	for (v in list(c(8L, 29L), c(1001L, 100L), c(1344L, 5L)))
	{
		d <- lapply(1:2, function(i)
		{
			seqVCF2GDS(vcf.fn, fn[i], storage.option="ZIP_RA", start=v[1L],
				count=v[2L], parallel=if (i == 1L) FALSE else 2L, verbose=FALSE)
			f <- seqOpen(fn[i])
			on.exit(seqClose(f))
			seqGetData(f, c("variant.id", "position", "allele", "genotype"))
		})
		checkEquals(length(d[[1L]]$variant.id), v[2L])
		checkIdentical(d[[1L]], d[[2L]], paste(v, collapse=", "))
	}
}


test.vcf_no_gt <- function()
{
	# a variant without GT in its FORMAT column (e.g., a non-variant site in a
	#   gVCF) has missing genotypes, serial vs parallel (#85)
	# no GT in the whole first or last part of 2 processes (1-24 and 25-40)
	.vcf_no_gt(c(1:24, 29L, 32L))
	.vcf_no_gt(c(1L, 4L, 25:40))
	invisible()
}

# 'no_gt': the variants without GT
.vcf_no_gt <- function(no_gt)
{
	nsamp <- 5L; nvar <- 40L
	has_gt <- !(seq_len(nvar) %in% no_gt)
	geno <- array(NA_integer_, c(2L, nsamp, nvar))
	phase <- matrix(0L, nsamp, nvar)
	lines <- vapply(seq_len(nvar), function(i)
	{
		dp <- seq_len(nsamp) + i
		if (has_gt[i])
		{
			a1 <- (seq_len(nsamp) + i) %% 2L
			a2 <- (seq_len(nsamp) * i) %% 2L
			sep <- ifelse(seq_len(nsamp) %% 2L == 1L, "|", "/")
			g <- paste0(a1, sep, a2)
			g[nsamp] <- "./."
			fmt <- "GT:DP"; s <- paste(g, dp, sep=":")
		} else if (i %% 2L == 0L)
		{
			fmt <- "DP"; s <- dp
		} else {
			fmt <- "."; s <- rep(".", nsamp)
		}
		paste(c("1", 100L*i, ".", "A", "G", ".", "PASS", ".", fmt, s),
			collapse="\t")
	}, "")
	for (i in which(has_gt))
	{
		a1 <- (seq_len(nsamp) + i) %% 2L
		a2 <- (seq_len(nsamp) * i) %% 2L
		geno[1L, -nsamp, i] <- a1[-nsamp]
		geno[2L, -nsamp, i] <- a2[-nsamp]
		phase[-nsamp, i] <- as.integer(seq_len(nsamp) %% 2L == 1L)[-nsamp]
	}
	header <- c("##fileformat=VCFv4.2",
		'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
		'##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
		paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
			"INFO", "FORMAT", paste0("s", seq_len(nsamp))), collapse="\t"))
	vcf.fn <- tempfile(fileext=".vcf")
	gds.fn <- tempfile(fileext=".gds")
	on.exit(unlink(c(vcf.fn, gds.fn)))

	# the first variant has no GT, but the ploidy should be 2
	writeLines(c(header, lines), vcf.fn)
	checkEquals(seqVCF_Header(vcf.fn)$ploidy, 2L, "ploidy")
	for (pnum in 1:2)
	{
		suppressWarnings(seqVCF2GDS(vcf.fn, gds.fn, storage.option="ZIP_RA",
			parallel=pnum, verbose=FALSE))
		f <- seqOpen(gds.fn)
		msg <- sprintf("no GT, parallel=%d", pnum)
		checkEquals(seqGetData(f, "position"), 100L*seq_len(nvar), msg)
		checkEquals(unname(seqGetData(f, "genotype")), geno, msg)
		checkEquals(unname(seqGetData(f, "phase")), phase, msg)
		seqClose(f)
	}

	# no variant has GT (e.g., dosages only), then no genotype is stored
	writeLines(c(header, lines[!has_gt]), vcf.fn)
	for (pnum in 1:2)
	{
		suppressWarnings(seqVCF2GDS(vcf.fn, gds.fn, storage.option="ZIP_RA",
			parallel=pnum, verbose=FALSE))
		f <- seqOpen(gds.fn)
		msg <- sprintf("no GT in any variant, parallel=%d", pnum)
		checkTrue(is.null(index.gdsn(f, "genotype/data", silent=TRUE)), msg)
		checkEquals(length(seqGetData(f, "position")), sum(!has_gt), msg)
		seqClose(f)
	}

	invisible()
}


test.merge_filter <- function()
{
	# merge the variants of the files with different descriptions of the same
	#   FILTER ID (#68)
	fn <- c(tempfile(fileext=".vcf"), tempfile(fileext=".vcf"),
		tempfile(fileext=".vcf"))
	gds.fn <- c(sub("vcf$", "gds", fn), tempfile(fileext=".gds"))
	on.exit(unlink(c(fn, gds.fn)))
	filter <- list(c("PASS", "q10"), c("LowQual", "PASS"), c("PASS", "LowQual"))
	desc <- list(c(PASS="", q10="Quality below 10"),
		c(PASS="All filters passed", LowQual="Low quality"),
		c(PASS="Passed", LowQual="Low quality (QUAL<30)"))
	for (i in seq_along(fn))
	{
		writeLines(c("##fileformat=VCFv4.2",
			sprintf('##FILTER=<ID=%s,Description="%s">', names(desc[[i]]),
				desc[[i]]),
			'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
			paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
				"INFO", "FORMAT", "s1", "s2"), collapse="\t"),
			sprintf("1\t%d\t.\tA\tG\t.\t%s\t.\tGT\t0/1\t1/1", 100L*i + 1:2,
				filter[[i]])), fn[i])
		seqVCF2GDS(fn[i], gds.fn[i], verbose=FALSE)
	}
	suppressWarnings(seqMerge(gds.fn[1:3], gds.fn[4L], verbose=FALSE))
	f <- seqOpen(gds.fn[4L])
	on.exit(seqClose(f), add=TRUE)
	checkEquals(as.character(seqGetData(f, "annotation/filter")),
		unlist(filter), "seqMerge, FILTER")
	# the first description not empty
	checkEquals(seqSummary(f, "$filter", check="none", verbose=FALSE),
		data.frame(ID=c("PASS", "q10", "LowQual"), Description=c(
			"All filters passed", "Quality below 10", "Low quality")),
		"seqMerge, FILTER descriptions")
	invisible()
}
