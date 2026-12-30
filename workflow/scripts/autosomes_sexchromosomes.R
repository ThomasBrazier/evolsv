library(jsonlite)
library(dplyr)

seq = snakemake@params[['seq']]
sexchromosomes = snakemake@params[['sexchromosomes']]
autosomes = snakemake@params[['autosomes']]
scaffolds_to_exclude = snakemake@params[['scaffolds_to_exclude']]
chromosome_names = snakemake@params[['chromosome_names']]

# seq='data/GCA_905220545.2/GCA_905220545.2_sequence_report.jsonl'
# sexchromosomes='data/GCA_905220545.2/GCA_905220545.2.sexchromosomes'
# autosomes='data/GCA_905220545.2/GCA_905220545.2.autosomes'
# chromosome_names='data/GCA_905220545.2/GCA_905220545.2.chromosomes'
# scaffolds_to_exclude = "MT,Mt,Un"

cat(seq, "\n")

json_text = readLines(seq, warn = FALSE, encoding = "UTF-8")

df = lapply(json_text, fromJSON) |>
    bind_rows()

df = as.data.frame(df)

colnames(df)

# df[,c("assemblyAccession", "chrName", "genbankAccession", "refseqAccession", "length")]


df$start = 1
df$end = df$length

# Genbank or Refseq chromosome names
if (grepl("GCA_", unique(df$assemblyAccession))) {
    df$chromAccession = df$genbankAccession
} else {
    df$chromAccession = df$refseqAccession
}

write.table(df[,c("chrName", "chromAccession", "length")], chromosome_names, quote = F, row.names = F, col.names = T, sep = "\t")

# X, Y, Z and W, optionally numbered (Z1, Z2, W1, X1...). The anchors keep Roman-numbered
# autosomes such as XI out.
is_sexchr = grepl("^[WXYZ][0-9]*$", df$chrName)

formula = as.character(paste("--chr", as.vector(df$chromAccession[which(is_sexchr & df$role == "assembled-molecule")]), collapse = " "))
formula
formula = df[which(is_sexchr & df$role == "assembled-molecule"), c("chromAccession", "start", "end")]

write.table(formula, sexchromosomes, quote = F, row.names = F, col.names = F, sep = "\t")

exclude = unlist(strsplit(scaffolds_to_exclude, ","))

formula = as.character(paste("--chr", as.vector(df$chromAccession[which(!is_sexchr & !(df$chrName %in% exclude) & df$role == "assembled-molecule")]), collapse = " "))
formula
formula = df[which(!is_sexchr & !(df$chrName %in% exclude) & df$role == "assembled-molecule"), c("chromAccession", "start", "end")]

write.table(formula, autosomes, quote = F, row.names = F, col.names = F, sep = "\t")