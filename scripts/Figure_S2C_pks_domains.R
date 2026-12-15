# Analyses of PKS quantification
# Amphidinolide biosynthesis machinery is present and expressed in the symbiotic Waminoa holobiont
# by Sandra Montaño Salazar
# Supplementary Figure S2.C

# 1. Load libraries
library(tximport)
library(pheatmap)

# 2. Set the pathway (modify workdir to fit your path structure)
workdir <- '/lisc/home/user/montano/Defensymb/'
setwd(workdir)

# Adjust this path to where your quant.sf files are
files <- list.files("data/sample_quant", pattern = "quant.sf", full.names = TRUE)

# Name samples properly
names(files) <- basename(dirname(files))

# 3. Load PKS IDs determined by blastp, Eggnog and IPS
pks_ids <- read.table("data/id_pks_and3_algae_hk_genes.txt",
                      stringsAsFactors = FALSE)$V1

# 4. Import TPM with tximport

txi <- tximport(files,
                type = "salmon",
                txOut = TRUE,
                countsFromAbundance = "no")

# TPM matrix
tpm_matrix <- txi$abundance

# 5. Clean IDs (remove protein suffix if present)
pks_ids_clean <- sub("\\.p[0-9]+$", "", pks_ids)

# 6. Match IDs with TPM table
common_ids <- intersect(pks_ids_clean, rownames(tpm_matrix))

if (length(common_ids) == 0) {
  stop("No matching transcript IDs found. Check ID formats.")
}

pks_tpm <- tpm_matrix[common_ids, , drop = FALSE]

# 7. Convert to long format

df <- as.data.frame(pks_tpm)
df$transcript <- rownames(df)

df_long <- pivot_longer(df,
                        cols = -transcript,
                        names_to = "sample",
                        values_to = "TPM")

# 8. Average TPM per transcript
df_mean <- df_long %>%
  group_by(transcript) %>%
  summarise(TPM = mean(TPM, na.rm = TRUE)) %>%
  arrange(desc(TPM))   # highest TPM first

# 9. Assign custom names
custom_names <- c(
  "Actin1",  # 1st highest TPM
  "psbD",     # 2nd
  "seq01",    # 3rd
  "seq02",    # 4th
  "seq03",    # 5th
  "seq04",    # 6th
  "psbO",     # 7th
  "seq05",    # 8th
  paste0("seq", sprintf("%02d", 6:15))  # seq06 to seq15
)

# Check that the number of labels matches the number of transcripts
if (nrow(df_mean) != length(custom_names)) {
  stop(
    paste(
      "Number of transcripts (", nrow(df_mean),
      ") does not match number of labels (",
      length(custom_names), ")."
    )
  )
}

df_mean$plot_name <- custom_names

# 10. Bar plot Figure S2.C
ggplot(df_mean,
       aes(x = reorder(plot_name, TPM),
           y = TPM)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Transcript Expression (TPM)",
       x = "Gene/SeqID",
       y = "Mean TPM")

