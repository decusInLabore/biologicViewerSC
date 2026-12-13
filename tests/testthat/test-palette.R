test_that("Crick palette matches the reference (figure-style skill, python)", {
    ref <- c("#3264B9", "#C669FF", "#B9E66E", "#7DD2FF", "#FAE618", "#000000", "#1A3461", "#9A00F8",
             "#86C222", "#0DABFF", "#9E9103", "#638DD5", "#E2B3FF", "#D9F1AF", "#B3E5FF", "#FCEE63")
    expect_identical(crickGroupPalette(16), ref)
    expect_identical(crickGroupPalette(3), ref[1:3])
    expect_length(unique(crickGroupPalette(30)), 30)
    expect_identical(crickSampleShades("#3264B9", 3), c("#22437D", "#3264B9", "#638DD5"))
    expect_identical(crickSampleShades("#000000", 3), c("#000000", "#464646", "#8C8C8C"))
    expect_identical(crickSampleShades("#FAE618", 1), "#FAE618")
})
