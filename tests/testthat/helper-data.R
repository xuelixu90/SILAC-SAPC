# Shared mini synthetic dataset (mirrors the real workbook structure).
# Lives in a helper so every test file can use it regardless of load order.

make_mini_data <- function() {
  tibble::tibble(
    `Protein IDs` = c("P_ALB", "P_RES", "P_ACQ"),
    `Representative ID` = c("P_ALB", "P_RES", "P_ACQ"),
    `Protein names` = c("Albumin", "Residual", "Acquired"),
    `Gene names` = c("ALB", "RES", "ACQ"),
    In_house_db = c("in_house_serum", NA, NA),
    Plasma_Altas_db = c("PA001", NA, "PA003"),
    # Pre-classified control rule case (input column, 1-4):
    Rule_case = c(3, 3, 1),
    # control group CTR, 2 reps
    "Intensity L C1" = c(1000, 1000, NA),
    "Intensity H C1" = c(500, 500, NA),
    "Intensity L C2" = c(1100, 950, NA),
    "Intensity H C2" = c(550, 480, NA),
    # target group TGT, 2 reps
    "Intensity L T1" = c(2000, 1000, 1500),
    "Intensity H T1" = c(400, 480, NA),
    "Intensity L T2" = c(2100, 980, 1400),
    "Intensity H T2" = c(420, 500, NA),
    "Unique peptides C1" = c(5, 5, NA),
    "Unique peptides C2" = c(5, 5, NA),
    "Unique peptides T1" = c(5, 5, 3),
    "Unique peptides T2" = c(5, 5, 3)
  )
}

make_mini_sample_info <- function() {
  tibble::tibble(
    sample_id = c("C1", "C2", "T1", "T2"),
    group = c("CTR", "CTR", "TGT", "TGT"),
    light_column = paste("Intensity L", c("C1", "C2", "T1", "T2")),
    heavy_column = paste("Intensity H", c("C1", "C2", "T1", "T2")),
    peptide_column = paste("Unique peptides", c("C1", "C2", "T1", "T2"))
  )
}
