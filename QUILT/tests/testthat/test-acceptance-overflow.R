if ( 1 == 0 ) {

    library("testthat")
    library("QUILT")
    dir <- "~/proj/QUILT/"
    setwd(paste0(dir, "/QUILT/R"))
    a <- dir(pattern = "*.R")
    b <- grep("~", a)
    if (length(b) > 0) {
        a <- a[-b]
    }
    o <- sapply(a, source)

}

## Regression test for github issue #29
## "problem with Rcpp_get_top_K_or_more_matches_while_building_gamma" /
## "upper value must be greater than lower value"
## Very high recombination between grids (large nGen * cM, e.g. hotspots near
## chromosome ends) with low coverage overflowed the forward pass to inf / NaN.
## Large nGen used here to make the high recombination rate on a small region.
test_that("QUILT runs without overflow when recombination between grids is very high", {

    n_snps <- 2000
    K <- 20
    chr <- "chr20"
    reads_span_n_snps <- 3
    set.seed(29)
    L <- seq(1, by = 100, length.out = n_snps)
    phasemaster <- array(sample(c(0, 1), n_snps * K, replace = TRUE), c(n_snps, K))
    data_package <- STITCH::make_acceptance_test_data_package(
        reads_span_n_snps = reads_span_n_snps,
        n_samples = 1,
        n_snps = n_snps,
        n_reads = round(0.2 * n_snps / reads_span_n_snps), ## low coverage
        seed = 2,
        chr = chr,
        K = K,
        L = L,
        phasemaster = phasemaster
    )
    refpack <- STITCH::make_reference_package(
        n_snps = n_snps,
        L = L,
        n_samples_per_pop = 50,
        reference_populations = c("CEU", "GBR"),
        chr = chr,
        phasemaster = phasemaster
    )

    ## 1e7: not_jump_prob tiny, alphaHat overflows over several grids
    ## 1e8: not_jump_prob underflows to exactly 0
    for (nGen in c(1e7, 1e8)) {
        outputdir <- STITCH::make_unique_tempdir()
        QUILT(
            outputdir = outputdir,
            chr = chr,
            regionStart = min(L),
            regionEnd = max(L),
            buffer = 0,
            bamlist = data_package$bamlist,
            posfile = data_package$posfile,
            reference_haplotype_file = refpack$reference_haplotype_file,
            reference_legend_file = refpack$reference_legend_file,
            genetic_map_file = refpack$reference_genetic_map_file,
            nGen = nGen,
            nGibbsSamples = 3,
            n_seek_its = 2
        )
        regionName <- paste0(chr, ".", min(L), ".", max(L))
        file <- file.path(outputdir, paste0("quilt.", regionName, ".vcf.gz"))
        expect_true(file.exists(file))
        vcf <- read.table(file, header = FALSE, stringsAsFactors = FALSE)
        format <- strsplit(vcf[1, 9], ":")[[1]]
        ds <- as.numeric(sapply(strsplit(vcf[, 10], ":"), function(x) x[format == "DS"]))
        expect_equal(length(ds), n_snps)
        expect_true(all(is.finite(ds)))
    }

})
