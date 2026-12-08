#===============================================================================
#            Figuras de comparación de grupos de genes (CYP2D6)
#===============================================================================

# 0. Cargar paquetes necesarios
library(ggplot2)
library(ggbeeswarm)
library(tidyverse)

animalTFDB_humanTF = read.table(file = "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver/Anotacion/Homo_sapiens_TF.txt",
                                sep = "\t",
                                header = T)

dim(animalTFDB_humanTF)
## 1659 TFs

head(animalTFDB_humanTF)

table(animalTFDB_humanTF$Species)
# 1659 human TFs

humanTF_symbols = unique(animalTFDB_humanTF$Symbol)

# 1. Estandarizar el formato de las aristas
prep_edges = function(df, tissue, condition, group_label, tf_list) {
  # Identificar cuál columna contiene el símbolo del regulador (no CYP2D6)
  reg_col = ifelse(df$fromAltName == "CYP2D6", df$toAltName, df$fromAltName)
  
  reg_type = ifelse(reg_col %in% tf_list, "TF", "ncRNA")
  
  data.frame(
    Gene       = reg_col,
    Weight     = df$weight,
    Type       = reg_type,
    Tissue     = tissue,
    Condition  = condition,
    Group      = group_label,
    stringsAsFactors = FALSE
  )
}

# 2. Cargar las 4 bases de datos de aristas
liver_all = readRDS("WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.rds")
dim(liver_all)

intestine_all = readRDS("WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.rds")
dim(intestine_all)

liver_pc = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.rds")
dim(liver_pc)

intestine_pc = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.rds")
dim(intestine_pc)

# 3. Aplicar estandarización asignando formalmente los grupos
# Hígado: Group 1 (con ncRNA) y Group 3 (solo TFs)
df_liver_all = prep_edges(liver_all, "Liver", "With ncRNAs", "Group 1", humanTF_symbols)
df_liver_pc  = prep_edges(liver_pc,  "Liver", "Without ncRNAs (TFs only)", "Group 2", humanTF_symbols)

# Intestino: Group 2 (con ncRNA) y Group 4 (solo TFs)
df_intestine_all = prep_edges(intestine_all, "Small Intestine", "With ncRNAs", "Group 3", humanTF_symbols)
df_intestine_pc  = prep_edges(intestine_pc,  "Small Intestine", "Without ncRNAs (TFs only)", "Group 4", humanTF_symbols)

#===============================================================================
#                               FIGURA 3
#===============================================================================

# 4. Dataset para violines (todos los reguladores)
data_violins_fig3 = rbind(df_liver_all, df_liver_pc, df_intestine_all, df_intestine_pc)

data_violins_fig3$Group_class = ifelse(
  data_violins_fig3$Group %in% c("Group 1", "Group 3"),
  "groups with TFs and ncRNAs",
  "groups with TFs"
)

# Fijar el orden estricto de izquierda a derecha en el eje X
x_order_fig3 = c("Group 1", "Group 2", "Group 3", "Group 4")
data_violins_fig3$Group = factor(data_violins_fig3$Group, levels = x_order_fig3)

# 5. Dataset para puntos (TFs compartidos y ncRNAs)
shared_tf_liver     = intersect(df_liver_all$Gene[df_liver_all$Type == "TF"], df_liver_pc$Gene)
shared_tf_intestine = intersect(df_intestine_all$Gene[df_intestine_all$Type == "TF"], df_intestine_pc$Gene)

# Puntos para Hígado
pts_liver_all = df_liver_all %>% filter(Gene %in% shared_tf_liver | Type == "ncRNA")
pts_liver_pc  = df_liver_pc  %>% filter(Gene %in% shared_tf_liver)

# Puntos para Intestino
pts_intestine_all = df_intestine_all %>% filter(Gene %in% shared_tf_intestine | Type == "ncRNA")
pts_intestine_pc  = df_intestine_pc  %>% filter(Gene %in% shared_tf_intestine)

data_points_fig3 = rbind(pts_liver_all, pts_liver_pc, pts_intestine_all, pts_intestine_pc)
data_points_fig3$Group      = factor(data_points_fig3$Group, levels = x_order_fig3)
data_points_fig3$Point_Type = ifelse(data_points_fig3$Type == "TF", "TF", "ncRNA")

# 6. Graficar Figura 3 (estilo limpio con solo nombres de grupo)
p_fig3 = suppressWarnings({
  ggplot() +
    # Violines
    geom_violin(
      data           = data_violins_fig3,
      aes(x = Group, y = Weight, fill = Group_class),
      trim           = FALSE,
      draw_quantiles = c(0.25, 0.50, 0.75),
      scale          = "count",
      alpha          = 0.8
    ) +
    # Puntos distribuidos
    geom_quasirandom(
      data        = data_points_fig3,
      aes(x = Group, y = Weight, color = Point_Type),
      dodge.width = 0.8,
      size        = 1.8,
      alpha       = 0.85
    ) +
    # Paleta de colores idéntica al artículo
    scale_fill_manual(values = c(
      "groups with TFs"            = "#ff726f",
      "groups with TFs and ncRNAs" = "#00c5cd"
    )) +
    scale_color_manual(values = c(
      "TF"    = "red",
      "ncRNA" = "blue"
    )) +
    labs(
      title = "Comparison of CYP2D6-associated regulators with and without ncRNAs",
      x     = "",
      y     = "Weight",
      fill  = "",
      color = ""
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x     = element_text(size = 12, color = "black"),
      axis.text.y     = element_text(size = 12, color = "black"),
      axis.title.y    = element_text(size = 14),
      legend.position = "right"
    )
})

print(p_fig3)


ggsave(
  filename = "Figuras de comparacion/Figure3_CYP2D6_with_without_ncRNAs.png",
  plot     = p_fig3,
  width    = 9,
  height   = 6,
  units    = "in",
  dpi      = 600
)

#===============================================================================
#                               FIGURA 6
#===============================================================================

# 7. Construir dataset para la Figura 6 (Hígado vs Intestino en la red completa)
df_liver_full     = df_liver_all
df_intestine_full = df_intestine_all

data_violins_fig6 = rbind(df_liver_full, df_intestine_full)
data_violins_fig6$Tissue = factor(data_violins_fig6$Tissue, 
                                  levels = c("Liver", "Small Intestine"))

# 8. Identificar reguladores tisulares compartidos
shared_regulators = intersect(df_liver_full$Gene, df_intestine_full$Gene)

data_points_fig6 = data_violins_fig6 %>%
  filter(Gene %in% shared_regulators)

data_points_fig6$Point_Type = ifelse(data_points_fig6$Type == "TF", "TFs", "ncRNAs")

# 9. Graficar Figura 6
p_fig6 = suppressWarnings({
  ggplot() +
    # Violines
    geom_violin(
      data           = data_violins_fig6,
      aes(x = Tissue, y = Weight, fill = Tissue),
      trim           = FALSE,
      draw_quantiles = c(0.25, 0.50, 0.75),
      scale          = "count",
      alpha          = 0.8
    ) +
    # Puntos bi-tisulares
    geom_quasirandom(
      data        = data_points_fig6,
      aes(x = Tissue, y = Weight, color = Point_Type),
      dodge.width = 0.8,
      size        = 2.2,
      alpha       = 0.9
    ) +
    scale_fill_manual(values = c(
      "Liver"           = "#f8766d",
      "Small Intestine" = "#00ba38"
    )) +
    scale_color_manual(values = c(
      "TFs"    = "red",
      "ncRNAs" = "blue"
    )) +
    labs(
      x     = "",
      y     = "Weight",
      fill  = "Tissue",
      color = "Overlapping regulators"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x     = element_text(size = 12, color = "black"),
      axis.text.y     = element_text(size = 12, color = "black"),
      axis.title.y    = element_text(size = 14),
      legend.position = "right"
    )
})

print(p_fig6)

# Guardar Figura 6
ggsave(
  filename = "Figuras de comparacion/Figure6_CYP2D6_liver_vs_intestine.png",
  plot     = p_fig6,
  width    = 7.5,
  height   = 6,
  units    = "in",
  dpi      = 600
)

#===============================================================================
#                     Generación de las tablas suplementarias
#===============================================================================
# Función auxiliar para formatear "Numero (Porcentaje)" con 1 decimal
fmt_diff = function(total, overlap) {
  diff = total - overlap
  pct = ifelse(total > 0, (diff / total) * 100, 0)
  sprintf("%d (%.1f%%)", diff, pct)
}

#------------------Comparación de TFs vs sin ncRNAs (Figura 3)------------------

# Extraer las listas de los TFs únicos por grupo
# Aquí se extraen todos los nombres de los genes que son TFs
tf_g1 = unique(df_liver_all$Gene[df_liver_all$Type == "TF"])
tf_g2 = unique(df_intestine_all$Gene[df_intestine_all$Type == "TF"])
tf_g3 = unique(df_liver_pc$Gene[df_liver_pc$Type == "TF"])
tf_g4 = unique(df_intestine_pc$Gene[df_intestine_pc$Type == "TF"])

# Se cuentan los TFs entre los grupos 1 y 3 de hígado y el número de genes com-
# partidos


# Para hígado
n_tf_g1 = length(tf_g1) # 56
n_tf_g3 = length(tf_g3) # 8
ov_tf_liver = length(intersect(tf_g1, tf_g3)) # 8

# Para intestino
n_tf_g2 = length(tf_g2) # 383
n_tf_g4 = length(tf_g4) # 353
ov_tf_intestine = length(intersect(tf_g2, tf_g4)) # 321

# Estructura de la tabla

Table_S4 = data.frame(
  CYP2D6 = c("CYP2D6", "", "", ""),
  Tissue = c("Liver", "Liver", "Small intestine", "Small intestine"),
  Group = c("Group 1 with ncRNAs", "Group 3 without ncRNAs", 
            "Group 2 with ncRNAs", "Group 4 without ncRNAs"),
  Number_of_TFs = c(n_tf_g1, n_tf_g3, n_tf_g2, n_tf_g4),
  Number_of_overlapping_TFs = c(ov_tf_liver, "", ov_tf_intestine, ""),
  Diff_TFs_and_perctg = c(fmt_diff(n_tf_g1, ov_tf_liver),
                          fmt_diff(n_tf_g3, ov_tf_liver),
                          fmt_diff(n_tf_g2, ov_tf_intestine),
                          fmt_diff(n_tf_g4, ov_tf_intestine)),
  stringsAsFactors = FALSE
)

# Se guarda la tabla

write.csv(Table_S4, "Figuras de comparacion/Comparacion_TFs_por_grupos.csv",
          row.names = FALSE)

#-----------Comparación de TFs vs ncRNAs entre tejidos(Figura 3)----------------
# Se extraen los ncRNAs únicos de cada red completa (grupos 1 y 2)
nc_g1 = unique(df_liver_all$Gene[df_liver_all$Type == "ncRNA"])
nc_g2 = unique(df_intestine_all$Gene[df_intestine_all$Type == "ncRNA"])

# Se hacen los conteos de los ncRNAs totales y los solapamientos entre tejidos
n_nc_g1 = length(nc_g1) # 264
n_nc_g2 = length(nc_g2) # 1843
ov_nc_tissues = length(intersect(nc_g1, nc_g2)) # 49

# Se hacen los conteos de los TFs totales y los solapamientos entre tejidos

n_tf_g1 # 56
n_tf_g2 # 383
ov_tf_tissues = length(intersect(tf_g1, tf_g2)) #20

# Se crea la tabla

Table_S6 = data.frame(
  CYP2D6 = c("CYP2D6", ""),
  Tissue = c("Liver", "Small intestine"),
  Gene_type = c("All genes", "All genes"),
  Number_of_ncRNAs = c(n_nc_g1, n_nc_g2),
  Num_overlap_ncRNAs = c(ov_nc_tissues, ""),
  Num_and_pctg_of_dff_ncRNAs = c(fmt_diff(n_nc_g1, ov_nc_tissues),
                                 fmt_diff(n_nc_g2, ov_nc_tissues)),
  Num_of_TFs = c(n_tf_g1, n_tf_g2),
  Num_overlap_TFs = c(ov_tf_tissues, ""),
  Num_and_pctg_of_dff_TFs = c(fmt_diff(n_tf_g1, ov_tf_tissues),
                                 fmt_diff(n_tf_g2, ov_tf_tissues)),
  stringsAsFactors = FALSE
)

print(Table_S6)

write.csv(Table_S6, "Figuras de comparacion/Comparacion_ncRNAs_entre_Tejidos.csv",
          row.names = FALSE)
