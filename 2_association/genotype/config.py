EXPECTED_CASES = 103
EXPECTED_CONTROLS = 106
PCS = ["PC1", "PC2"]
COVARIATES = [*PCS, "sex_bin"]
LOCI = (
    "A", "B", "C", "DQA1", "DQB1", "DRB1", "DOA", "DMA", "DMB", "DPA1", "DPB1",
    "DRA", "DOB", "DRB9", "DPA2", "E", "F", "G", "H", "K", "L", "T", "W",
)
MISSING = {"", "NA", "N/A", "NaN", "."}

ALPHA = 0.05
FREQ_MIN = 0.05
LOGIT_SE_MAX = 5

DR4_DQ8 = {
    "03:01~03:02~04:01",
    "03:01~03:02~04:02",
    "03:01~03:02~04:04",
    "03:01~03:02~04:05",
    "03:01~03:02~04:08",
}
DR4_DQ8_SUBGROUP = "03:01~03:02~04:04"

MDES_POWER = 0.80
MDES_CONTROL_FREQS = (0.05, 0.10, 0.15, 0.20, 0.30)

FREQ_TAG = f"Freq{FREQ_MIN:g}".replace(".", "")
S1_FDR_COLUMN = f"P_FDR_BH_{FREQ_TAG}"
