#===============================================================================
#                Tabla de anotación para WGCNA de CYP2D6
#===============================================================================
### Se basa en el archivo de anotación de Gencode v47 compatible con GTEx v11,
### este a su vez corresponde al build 113 de Ensembl.

# Se establece la ruta para importar el archivo

gtf_gencodev47_path = "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver/Anotacion/gencode.v47.primary_assembly.annotation.gtf.gz"

library(rtracklayer)

# Se importa la información

gtf_gencodev47 <- import(gtf_gencodev47_path, format = "gtf")

head(gtf_gencodev47)

genes_only <- gtf_gencodev47[gtf_gencodev47$type == "gene"]

head(genes_only)

# Se construye la tabla con datos necesarios para anotar según el script de 
# Red de gemes y módulos.R en la sección de anotación de los genes del módulo.

ensembl_description <- data.frame(
  ENSEMBL_ID       = genes_only$gene_id,
  ENSEMBL_clean    = sub("\\..*", "", genes_only$gene_id),
  Name             = genes_only$gene_name,
  gene_type        = genes_only$gene_type,
  
  stringsAsFactors = FALSE
)

head(ensembl_description)
dim(ensembl_description) # 78932 genes

# Se revisa el número categorías y cuantos hay por cada una
length(unique(ensembl_description$gene_type)) # 39 tipos o biotipos
table(ensembl_description$gene_type)

# artifact                         IG_C_gene                             IG_C_pseudogene 
# 19                               14                                    9 
# IG_D_gene                        IG_J_gene                             IG_J_pseudogene 
# 37                               18                                    3 
# IG_pseudogene                    IG_V_gene                             IG_V_pseudogene 
# 1                                145                                   187 
# lncRNA                           miRNA                                 misc_RNA 
# 35068                            1879                                  2217 
# Mt_rRNA                          Mt_tRNA                               processed_pseudogene 
# 2                                22                                    9490 
# protein_coding                   pseudogene                            ribozyme 
# 20116                            4                                     8 
# rRNA                             rRNA_pseudogene                       scaRNA 
# 53                               497                                   49 
# scRNA                            snoRNA                                snRNA 
# 1                                942                                   1910 
# sRNA                             TEC                                   TR_C_gene 
# 5                                1020                                  6 
# TR_D_gene                        TR_J_gene                             TR_J_pseudogene 
# 5                                79                                    4 
# TR_V_gene                        TR_V_pseudogene                       transcribed_processed_pseudogene 
# 107                              33                                    1159 
# transcribed_unitary_pseudogene   transcribed_unprocessed_pseudogene    translated_processed_pseudogene 
# 181                              1600                                  2 
# unitary_pseudogene               unprocessed_pseudogene                vault_RNA 
# 79                               1957                                  4 

# Se puede agregar una columna de descripción del gen usando org.Hs.eg.db

library(BiocManager)
#BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)

# Se mapea el nombre descriptivo completo
full_name_genes = mapIds(
  org.Hs.eg.db,
  keys      = ensembl_description$ENSEMBL_clean,
  column    = "GENENAME",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

# Se libera memoria 
rm(gtf_gencodev47)

# Se agrega la nueva columna a la tabla
ensembl_description$Description = full_name_genes

cyp2d6_id = ensembl_description[grep("CYP2D6", ensembl_description$Name), ]

# Se exporta la tabla
write.table(
  ensembl_description,
  file = "Bases de datos/ENSEMBL_Description.txt",
  sep = "\t",
  quote = F,
  row.names = F,
  col.names = T
)

# Para leer la tabla se cargan los datos

ENSEMBL_Description = read.table("Bases de datos/ENSEMBL_Description.txt", 
                                 header = T, 
                                 sep = "\t",
                                 quote = "",
                                 comment.char = "",
                                 stringsAsFactors = FALSE)


# Se crean las bases de datos de lncRNAs y miRNAs

df_lncRNA = ENSEMBL_Description[ENSEMBL_Description$gene_type == "lncRNA", ] 
dim(df_lncRNA) # 35068

df_miRNA = ENSEMBL_Description[ENSEMBL_Description$gene_type == "miRNA", ]
dim(df_miRNA) # 1879

gencodev47_lncRNA = data.frame(
  gene_id   = df_lncRNA$ENSEMBL_ID,
  gene_type = df_lncRNA$gene_type,
  gene_name = df_lncRNA$Name,
  stringsAsFactors = FALSE
)

gencodev47_lncRNA = unique(gencodev47_lncRNA[!is.na(gencodev47_lncRNA$gene_id), ])
dim(gencodev47_lncRNA) # 35068
head(gencodev47_lncRNA, 4)

gencodev47_miRNA = data.frame(
  gene_id   = df_miRNA$ENSEMBL_ID,
  gene_type = df_miRNA$gene_type,
  gene_name = df_miRNA$Name,
  stringsAsFactors = FALSE
)

gencodev47_miRNA = unique(gencodev47_miRNA[!is.na(gencodev47_miRNA$gene_id), ])
dim(gencodev47_miRNA) # 1879
head(gencodev47_miRNA, 4)

# Se guardan las bases de datos

write.csv(gencodev47_lncRNA, "Bases de datos/lncRNA_v47.csv", row.names = FALSE)
write.csv(gencodev47_miRNA, "Bases de datos/miRNA_v47.csv", row.names = FALSE)

# Para generar la tabla con cada gen se hace

library(tidyverse)

df_gene_types = ENSEMBL_Description %>%
  count(gene_type,
        name = "Count",
        sort = TRUE)

write.csv(df_gene_types,
          file = "Bases de datos/gene_types_gencodev47.csv",
          row.names = FALSE)


# Se agrupan todos los pseudogenes en una sola categoría

library(tidyverse)

gene_types_grouped = df_gene_types %>%
  mutate(gene_type = if_else(grepl("pseudogene", gene_type, ignore.case = TRUE),
                                 "pseudogene",
                                 gene_type)) %>%
  group_by(gene_type) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  arrange(desc(Count))

write.csv(gene_types_grouped,
          "Bases de datos/gene_types_grouped_gencodev47.csv",
          row.names = FALSE)
#---------------Anotación de lncRNAs--------------------------------------------
# No se usará ya que hay la misma info de lncRNAs que en la base general.


library(rtracklayer)

# Se importa la información

gtf_gencodev47_lncRNA_path = "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/gencode.v47.long_noncoding_RNAs.gtf.gz"

gtf__lncRNA_gencodev47 <- import(gtf_gencodev47_lncRNA_path, format = "gtf")

head(gtf__lncRNA_gencodev47)

lnc_genes = subset(gtf__lncRNA_gencodev47, type == "gene")

db_lncRNA = data.frame(
  ensembl_id_version = lnc_genes$gene_id,
  ensemble_id_clean = sub("\\..*", "", lnc_genes$gene_id),
  gene_name = lnc_genes$gene_name,
  gene_type = lnc_genes$gene_type,
  chr = seqnames(lnc_genes),
  stringsAsFactors = FALSE
)
