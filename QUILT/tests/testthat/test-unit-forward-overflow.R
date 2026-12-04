## Regression tests for github issue #29
## "problem with Rcpp_get_top_K_or_more_matches_while_building_gamma" /
## "upper value must be greater than lower value"
## Cause: with high recombination between grids (large nGen * cM), the
## forward pass (which divides by not_jump_prob each grid and only normalizes
## when emissions get small) overflowed alphaHat to inf / NaN

run_haploid_dosage_versus_refs_for_overflow_test <- function(
    test_package,
    transMatRate_t,
    always_normalize,
    use_eigen
) {
    rhb_t <- test_package[["rhb_t"]]
    gl <- test_package[["gl"]]
    gammaSmall_cols_to_get <- test_package[["gammaSmall_cols_to_get"]]
    K <- nrow(rhb_t)
    nSNPs <- ncol(gl)
    nGrids <- ncol(rhb_t)
    if (use_eigen) {
        arma_alphaHat_t <- array(0, c(1, 1))
        eigen_alphaHat_t <- array(0, c(K, nGrids))
    } else  {
        arma_alphaHat_t <- array(0, c(K, nGrids))
        eigen_alphaHat_t <- array(0, c(1, 1))
    }
    betaHat_t <- array(0, c(K, nGrids))
    c <- array(1, c(nGrids))
    gamma_t <- array(0, c(K, nGrids))
    gammaSmall_t <- array(0, c(K, sum(gammaSmall_cols_to_get != (-1))))
    dosage <- numeric(nSNPs)
    best_haps_stuff_list <- as.list(1:sum(gammaSmall_cols_to_get >= 0))
    Rcpp_haploid_dosage_versus_refs(
        gl = gl,
        arma_alphaHat_t = arma_alphaHat_t,
        eigen_alphaHat_t = eigen_alphaHat_t,
        betaHat_t = betaHat_t,
        c = c,
        gamma_t = gamma_t,
        gammaSmall_t = gammaSmall_t,
        dosage = dosage,
        transMatRate_t = transMatRate_t,
        rhb_t = matrix(as.integer(1), 1, 1),
        eMatDH_special_matrix_helper = test_package[["eMatDH_special_matrix_helper"]],
        eMatDH_special_matrix = test_package[["eMatDH_special_matrix"]],
        use_eMatDH_special_symbols = TRUE,
        ref_error = test_package[["ref_error"]],
        use_eMatDH = TRUE,
        distinctHapsB = test_package[["distinctHapsB"]],
        distinctHapsIE = test_package[["distinctHapsIE"]],
        hapMatcher = test_package[["hapMatcher"]],
        hapMatcherR = test_package[["hapMatcherR"]],
        use_hapMatcherR = FALSE,
        gammaSmall_cols_to_get = gammaSmall_cols_to_get,
        get_best_haps_from_thinned_sites = TRUE,
        return_dosage = TRUE,
        return_gammaSmall_t = TRUE,
        return_gamma_t = TRUE,
        K_top_matches = 5,
        always_normalize = always_normalize,
        min_emission_prob_normalization_threshold = 1e-100,
        best_haps_stuff_list = best_haps_stuff_list,
        eMatDH_special_values_list = test_package[["eMatDH_special_values_list"]],
        eMatDH_special_grid_which = test_package[["eMatDH_special_grid_which"]],
        suppressOutput = 1,
        normalize_emissions = TRUE,
        use_eigen = use_eigen,
        is_version_2 = !use_eigen
    )
    list(dosage = dosage, gammaSmall_t = gammaSmall_t)
}


test_that("forward pass does not overflow when not_jump_prob is very small", {

    test_package <- make_reference_single_test_package(
        nSNPs = 500,
        K = 100,
        nMaxDH = 20
    )
    nGrids <- ncol(test_package[["rhb_t"]])
    ## near-certain recombination between every pair of grids, but above the
    ## not-jump floor applied in get_transMatRate_tc_H_and_smooth_cm
    sigmaCurrent <- rep(1e-45, nGrids - 1)
    transMatRate_t <- rbind(sigmaCurrent, 1 - sigmaCurrent)

    for (use_eigen in c(FALSE, TRUE)) {
        ## the production setting (always_normalize = FALSE) used to give NaN
        out_seldom <- run_haploid_dosage_versus_refs_for_overflow_test(
            test_package, transMatRate_t, always_normalize = FALSE, use_eigen = use_eigen
        )
        out_always <- run_haploid_dosage_versus_refs_for_overflow_test(
            test_package, transMatRate_t, always_normalize = TRUE, use_eigen = use_eigen
        )
        expect_true(all(is.finite(out_seldom[["dosage"]])))
        expect_true(all(is.finite(out_seldom[["gammaSmall_t"]])))
        expect_equal(out_seldom[["dosage"]], out_always[["dosage"]])
        expect_equal(out_seldom[["gammaSmall_t"]], out_always[["gammaSmall_t"]])
    }

})


test_that("not-jump probability is floored when building transition matrices", {

    L_grid <- c(1, 1001, 2001, 3001, 4001)
    sigmaCurrent_m <- array(c(0.5, 1e-10, 1e-300, 0), c(4, 1))
    out <- get_transMatRate_tc_H_and_smooth_cm(
        sigmaCurrent_m = sigmaCurrent_m,
        L_grid = L_grid,
        shuffle_bin_radius = 5000
    )
    full_transMatRate_t_H <- out[["full_transMatRate_t_H"]]
    small_transMatRate_tc_H <- out[["small_transMatRate_tc_H"]]
    ## compare on log scale, as expect_equal tolerance would treat 1e-300 as 1e-50
    expected <- log(c(0.5, 1e-10, 1e-50, 1e-50))
    expect_equal(log(full_transMatRate_t_H[1, ]), expected)
    expect_equal(log(small_transMatRate_tc_H[1, , 1]), expected)
    expect_true(all(is.finite(out[["smooth_cm"]])))

})
