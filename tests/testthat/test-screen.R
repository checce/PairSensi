test_that("sex-ratio boundaries and missing markers reproduce the calibrated calls", {
  y <- rbind(XIST = c(662, 1083, 15, 17, 16, 9, 0), RPS4Y1 = c(8, 7, 2, 2, 2, 0, 10),
    DDX3Y = c(7, 7, 3, 1, 2, 0, 0), UTY = 0)
  expect_identical(unname(sex_ratio_pattern(y)),
    c("XIST", "XIST", "Y", "XIST", "ambiguous", "low_total", "ambiguous"))
  expect_true(all(sex_ratio_pattern(y[-4, , drop = FALSE]) == "missing_markers"))
})

test_that("risk screening adds the reciprocal exchange and handles reference-only scenarios", {
  x <- fixture_inputs()
  none <- pairsensi_audit(x$counts, x$samples, mode = "flagged-swaps")
  expect_identical(none$fit_coverage$id, "reference")
  expect_true(all(none$screen_summary$units$pattern == "missing_markers"))
  expect_true(all(none$candidate_summary$point_status == "single_supplied_mapping"))

  rownames(x$counts)[1:4] <- c("XIST", "RPS4Y1", "DDX3Y", "UTY")
  x$counts[1:4, ] <- 0
  x$counts[1, ] <- 50
  x$counts[1, c(1, 10)] <- 0
  x$counts[2:3, c(1, 10)] <- 10
  flags <- data.frame(left = "U11", right = "U12", evidence = "Reviewed capture-pool records")
  a <- pairsensi_audit(x$counts, x$samples, mode = "flagged-swaps", flags = flags, max_swaps = 1L)
  expect_equal(sum(a$screen_summary$units$paired_conflict), 4)
  chosen <- a$screen_summary$edges[!is.na(a$screen_summary$edges$id), ]
  expect_identical(chosen$left, "U09")
  expect_identical(chosen$right, "U10")
  expect_true(chosen$sex_conflict)
  expect_identical(unique(a$mapping_qualification$effective_completeness), "partial")

  x$counts[1, 11] <- 0
  x$counts[2:3, 11] <- 10
  several <- pairsensi_audit(x$counts, x$samples, mode = "flagged-swaps")
  expect_equal(sum(several$screen_summary$units$paired_conflict), 6)
  expect_equal(several$screen_summary$selected, 0)
})

test_that("group restrictions and the expression fingerprint are independent selection layers", {
  x <- fixture_inputs()
  input <- audit_object_input(x$counts, x$samples, NULL, NULL)
  axis <- batch50_axis(input$declarations, colnames(x$counts), input$pin, rownames(x$counts))
  enumeration <- audit_generate(input, axis, "all-single-swaps", "ctrl", NULL, NULL, NULL, NULL, NULL, 0L)
  expect_equal(enumeration$selected, 28)
  expect_equal(nrow(enumeration$declarations$provenance), 29)
  expect_true(all(enumeration$edges$left %in% x$samples$unit_id[x$samples$condition == "ctrl"]))

  x$samples$batch <- x$samples$unit_id
  x$samples$batch[9:10] <- "shared"
  g <- pairsensi_audit(x$counts, x$samples, mode = "within-group", group_col = "batch")
  expect_equal(g$screen_summary$possible, 28)
  expect_equal(g$screen_summary$selected, 1)
  expect_identical(g$screen_summary$edges$left, "U09")
  expect_identical(g$screen_summary$edges$right, "U10")
  expect_identical(unique(g$mapping_qualification$effective_completeness), "complete")

  x$counts[, 9:16] <- x$counts[, c(2, 1, 3:8)]
  panel <- data.frame(gene = rownames(x$counts)[5:100], margin = 0.1)
  a <- pairsensi_audit(x$counts, x$samples, mode = "flagged-swaps", panel = panel)
  chosen <- a$screen_summary$edges[!is.na(a$screen_summary$edges$id), ]
  expect_identical(chosen$left, "U09")
  expect_identical(chosen$right, "U10")
  expect_gte(chosen$fingerprint_gain, 0.1)
})
