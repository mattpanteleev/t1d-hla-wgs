library(readxl)
library(BIGDAWG)

# 1. Import df
hla_df <- as.data.frame(read_excel("hla_bigdawg.xlsx"))
hla_df$SubjectID <- as.character(hla_df$SubjectID)

# 2. Haplotype association analysis
BIGDAWG(hla_df, Run.Tests = "H", Trim = TRUE, Res = 2)
BIGDAWG(
  hla_df,
  Run.Tests = "H",
  Trim = T,
  Res = 2,
  Loci.Set=list(
    c("DQA1", "DQB1", "DRB1"),
    c("DQA1", "DQB1", "DRB1", "B")
  )
)

# 3. Amino acid residue association analysis
BIGDAWG(hla_df, Run.Tests = "A", Trim = TRUE, Res = 2, Output = TRUE)
