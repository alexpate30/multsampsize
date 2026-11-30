test_that("a very basic test", {
  my_sampsize_calc <- pmsampsize_mult_general(type = "m",
                                              parameters = 17,
                                              shrinkage = 0.9,
                                              cstatistic = c(0.85, 0.92, 0.99, 0.95, 0.75, 0.95, 0.87, 0.87, 0.71, 0.82),
                                              ### New parameters
                                              K = 5,
                                              mult_n_events = c(2557, 186, 176, 467, 120),
                                              mult_nagrsquared_overall = 0.15)

  testthat::expect_equal(my_sampsize_calc$parameters, 17)
  testthat::expect_equal(my_sampsize_calc$sample_size, 13136)
  testthat::expect_equal(my_sampsize_calc$type, "multinomial")
  testthat::expect_equal(class(my_sampsize_calc), "list")
})


test_that("sample sizes differ across numbers of outcome categories", {

  ### Calculate sample sizes for K = 3, 4 and 5
  results <- lapply(3:5, function(K) {

    pmsampsize_mult_general(type = "m",
                            parameters = 17,
                            shrinkage = 0.9,
                            cstatistic = rep(0.8, choose(K, 2)),
                            K = K,
                            mult_n_events = rep(250, K),
                            mult_nagrsquared_overall = 0.15)$results_all

  })

  ### Check that sample sizes differ for each criterion
  for (criterion in c("Criteria 1", "Criteria 2", "Criteria 3")) {

    testthat::expect_equal(length(unique(sapply(results, function(x) x[criterion]))), 3)

  }

})
