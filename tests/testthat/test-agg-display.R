# Industrial agglomeration, display: a missing value in a table cell is shown blank (this test fails on version 1.0.0).
ri <- utils::read.csv(sp_data("region_industry.csv"))

test_that("without establishment counts the plant Herfindahl H cells are missing, not a numeric NA (jamovi shows it as NaN)", {
    # jmvcore sends a numeric NA as a double, which jamovi shows as "NaN"; a logical NA is sent as missing and shown blank
    t <- run_analysis(agg, ri, region = "region", industry = "industry", value = "employment")$industryTable
    v <- lapply(seq_len(t$rowCount), function(i) t$getCell(rowNo = i, "H")$value)
    chk("industries", t$rowCount > 0)
    chk("H missing, not a numeric NA", all(vapply(v, function(x) length(x) == 1 && is.na(x) && !is.numeric(x), TRUE)))
    # with the counts the column holds numbers, as before
    t2 <- run_analysis(agg, ri, region = "region", industry = "industry", value = "employment", firms = "establishments")$industryTable
    v2 <- lapply(seq_len(t2$rowCount), function(i) t2$getCell(rowNo = i, "H")$value)
    chk("H with counts", all(vapply(v2, function(x) is.numeric(x) && !is.na(x), TRUE)))
})
