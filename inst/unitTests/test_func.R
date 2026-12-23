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


test.gen2gds <- function()
{
	# 3 samples, the 2nd sample is missing at the 1st variant
	gen <- c(
		"--- rs1 100 A G 0.95 0.05 0 0 0 0 0.1 0.2 0.7",
		"snp2 rs2 200 C T 0 0.02 0.98 0.3 0.6 0.1 0.9 0.1 0")
	gen.fn <- tempfile(fileext=".gen.gz")
	con <- gzfile(gen.fn, "w"); writeLines(gen, con); close(con)
	samp.fn <- tempfile(fileext=".sample")
	writeLines(c("ID_1 ID_2 missing sex", "0 0 0 D", "s1 s1 0 1", "s2 s2 0 2",
		"s3 s3 0 1"), samp.fn)
	gds.fn <- tempfile(fileext=".gds")
	on.exit(unlink(c(gen.fn, samp.fn, gds.fn)))

	seqGEN2GDS(gen.fn, samp.fn, gds.fn, chr.code=22, verbose=FALSE)
	f <- seqOpen(gds.fn)
	on.exit(seqClose(f), add=TRUE)

	checkEquals(seqGetData(f, "sample.id"), c("s1", "s2", "s3"), "GEN: sample.id")
	checkEquals(seqGetData(f, "chromosome"), c("22", "22"), "GEN: chromosome")
	checkEquals(seqGetData(f, "allele"), c("A,G", "C,T"), "GEN: allele")
	checkEquals(seqGetData(f, "annotation/info/SNPID"), c("---", "snp2"),
		"GEN: SNP ID")
	g <- seqGetData(f, "$dosage_alt")
	checkEquals(as.vector(g), c(0L, NA, NA, 2L, NA, 0L), "GEN: GT")
	ds <- seqGetData(f, "annotation/format/DS")
	checkEquals(as.vector(ds), c(0.05, NaN, 1.6, 1.98, 0.8, 0.1),
		"GEN: DS", tolerance=1e-4)
	gp <- seqGetData(f, "annotation/format/GP")
	checkEquals(gp$length, c(3L, 3L), "GEN: GP length")
	checkEquals(as.vector(gp$data[, 1:3]), c(0.95, NaN, 0.1, 0.05, NaN, 0.2,
		0, NaN, 0.7), "GEN: GP", tolerance=1e-4)

	invisible()
}


test_format_v1_1 <- function()
{
	vcf.fn <- seqExampleFileName("vcf")
	fn <- c("tmp_v1_0.gds", "tmp_v1_1.gds")
	on.exit(unlink(fn, force=TRUE))
	seqVCF2GDS(vcf.fn, fn[1L], storage.option="ZIP_RA", verbose=FALSE)
	seqVCF2GDS(vcf.fn, fn[2L], storage.option="ZIP_RA", version="1.1",
		verbose=FALSE)

	nm <- c("variant.id", "chromosome", "phase/data")
	get_desp <- function(f, x)
		sapply(nm, function(s) objdesp.gdsn(index.gdsn(f, s))[[x]],
			USE.NAMES=FALSE)
	get_version <- function(f) get.attr.gdsn(f$root)$FileVersion
	has_chrom_rle <- function(f)
		c(exist.gdsn(f, "@chrom_rle_val"), exist.gdsn(f, "@chrom_rle_len"))
	get_data <- function(f)
	{
		seqSetFilter(f, variant.id=seq(2L, 1300L, 7L), sample.sel=c(3L, 10:40),
			verbose=FALSE)
		v1 <- seqGetData(f, c("variant.id", "chromosome", "genotype", "phase"))
		v2 <- seqApply(f, "phase", function(x) x, as.is="list")
		seqResetFilter(f, verbose=FALSE)
		v3 <- seqGetData(f, c("variant.id", "chromosome", "phase"))
		# chromosome indexing
		seqSetFilterChrom(f, c("2", "22"), verbose=FALSE)
		v4 <- seqGetData(f, "variant.id")
		seqResetFilter(f, verbose=FALSE)
		list(v1, v2, v3, v4)
	}

	f1 <- seqOpen(fn[1L])
	v1 <- get_data(f1)
	checkEquals(get_version(f1), "v1.0", "FileVersion v1.0")
	checkEquals(has_chrom_rle(f1), c(TRUE, TRUE), "@chrom_rle in v1.0")
	seqClose(f1)
	f2 <- seqOpen(fn[2L])
	v2 <- get_data(f2)
	ver <- get_version(f2)
	s2 <- get_desp(f2, "storage")
	z2 <- get_desp(f2, "compress") != ""
	r2 <- has_chrom_rle(f2)
	seqClose(f2)
	checkEquals(ver, "v1.1", "FileVersion v1.1")
	checkEquals(s2, c("dRleInt32", "dRleStr8", "dRleUInt8"), "RLE storage")
	checkEquals(z2, c(FALSE, FALSE, TRUE), "RLE compression")
	checkEquals(r2, c(FALSE, FALSE), "no @chrom_rle in v1.1")
	checkIdentical(v1, v2, "v1.0 vs v1.1 data")

	# keep RLE after resetting variant.id
	seqResetVariantID(fn[2L], start=11L, verbose=FALSE)
	f2 <- seqOpen(fn[2L])
	s2 <- get_desp(f2, "storage")
	id <- seqGetData(f2, "variant.id")
	seqClose(f2)
	checkEquals(s2[1L], "dRleInt32", "RLE storage in seqResetVariantID()")
	checkEquals(id, seq_along(v1[[3L]]$variant.id) + 10L, "new variant.id")

	invisible()
}
