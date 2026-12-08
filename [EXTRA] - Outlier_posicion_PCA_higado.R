#===============================================================================
#                       Revisión de outlier de hígado
#===============================================================================
# Se usa este código para generar los gráficos de PCA etiquetando únicamente la
# muestra GTEX-O5YT que en el dendograma de agrupamiento jerárquico se muestra
# como un claro outlier en las muestras de hígado.

# Para hacer esto, se debe correr el PCA en el script "Preprocesamiento de
# datos" esta línea en específico   pca = prcomp(t(dat), scale=TRUE)

# Luego de esto se crea un nuevo dataset en el que se ponen los datos de
# isquemia y se agrega otra columna con la etiqueta del nombre recortado.

library(ggplot2)
library(ggrepel)

# 1. Convertir la matriz de componentes a data frame
df_pca = as.data.frame(pca$x)
dim(df_pca) # 214 muestras 214 columnas

# 2. Agregar cada covariable de color alineando con los rownames
df_pca$SMTSISCH = batch_df$discrete_SMTSISCH[match(rownames(df_pca), batch_df$SAMPID)]
df_pca$SMRIN = batch_df$discrete_RIN[match(rownames(df_pca), batch_df$SAMPID)]
df_pca$AGE = as.factor(batch_df$AGE[match(rownames(df_pca), batch_df$SAMPID)])
df_pca$SEX = factor(batch_df$SEX[match(rownames(df_pca), batch_df$SAMPID)],
                    levels = c(1, 2),
                    labels = c("Male", "Female"))
df_pca$HARDY = as.factor(batch_df$DTHHRDY[match(rownames(df_pca), batch_df$SAMPID)])

dim(df_pca) # 214 muestras 219 columnas

# 3. Crear columna de etiqueta condicional evaluando los rownames
# Si el nombre de la fila contiene "O5YT", asigna "O5YT"; de lo contrario deja vacío ""
df_pca$target_label = ifelse(grepl("O5YT", rownames(df_pca)), "O5YT", "")
dim(df_pca) # 214 muestras 220 columnas

# 4. Graficar el PCA resaltando la muestra específica

## Isquemia
pca_isquemia_label = ggplot(df_pca, aes(x = PC1, y = PC2, color = SMTSISCH)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_text_repel(aes(label = target_label),
                  size = 2,
                  fontface = "bold",
                  color = "red",         # Color distintivo para la etiqueta
                  nudge_y = -8,
                  direction = "y",
                  vjust = 1,
                  box.padding = 0.2,
                  point.padding = 0.2,
                  show.legend = FALSE) +  # Evita que el texto afecte la leyenda de colores
  xlab(xlab) +
  ylab(ylab) +
  labs(title = "PCA - Ischemic Time (Outlier O5YT)", color = "Ischemia (min)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(pca_isquemia_label)

## RIN
pca_rin_label = ggplot(df_pca, aes(x = PC1, y = PC2, color = SMRIN)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_text_repel(aes(label = target_label),
                  size = 2,
                  fontface = "bold",
                  color = "red",         # Color distintivo para la etiqueta
                  nudge_y = -8,
                  direction = "y",
                  vjust = 1,
                  box.padding = 0.2,
                  point.padding = 0.2,
                  show.legend = FALSE) +  # Evita que el texto afecte la leyenda de colores
  xlab(xlab) +
  ylab(ylab) +
  labs(title = "PCA - RIN (Outlier O5YT)", color = "RIN Range") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(pca_rin_label)

## Edad
pca_age_label = ggplot(df_pca, aes(x = PC1, y = PC2, color = AGE)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_text_repel(aes(label = target_label),
                  size = 2,
                  fontface = "bold",
                  color = "red",         # Color distintivo para la etiqueta
                  nudge_y = -8,
                  direction = "y",
                  vjust = 1,
                  box.padding = 0.2,
                  point.padding = 0.2,
                  show.legend = FALSE) +  # Evita que el texto afecte la leyenda de colores
  xlab(xlab) +
  ylab(ylab) +
  labs(title = "PCA - Age (Outlier O5YT)", color = "Age (years)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(pca_age_label)

## Sexo
pca_sex_label = ggplot(df_pca, aes(x = PC1, y = PC2, color = SEX)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_text_repel(aes(label = target_label),
                  size = 2,
                  fontface = "bold",
                  color = "red",         # Color distintivo para la etiqueta
                  nudge_y = -8,
                  direction = "y",
                  vjust = 1,
                  box.padding = 0.2,
                  point.padding = 0.2,
                  show.legend = FALSE) +  # Evita que el texto afecte la leyenda de colores
  xlab(xlab) +
  ylab(ylab) +
  labs(title = "PCA - Sex (Outlier O5YT)", color = "Sex") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(pca_sex_label)

## Escala de Hardy
pca_hardy_label = ggplot(df_pca, aes(x = PC1, y = PC2, color = HARDY)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", linetype = 2) +
  geom_text_repel(aes(label = target_label),
                  size = 2,
                  fontface = "bold",
                  color = "red",         # Color distintivo para la etiqueta
                  nudge_y = -8,
                  direction = "y",
                  vjust = 1,
                  box.padding = 0.2,
                  point.padding = 0.2,
                  show.legend = FALSE) +  # Evita que el texto afecte la leyenda de colores
  xlab(xlab) +
  ylab(ylab) +
  labs(title = "PCA - Hardy Scale (Outlier O5YT)", color = "Scale") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(pca_hardy_label)

# PCA plot of SMTSISCH
ggsave("Gráficos/Hígado/outlier_O5YT/PCA_hígado_isquemia_antes_outlier.png", plot = pca_isquemia_label, width = 7, height = 4,
       dpi = 600)

# PCA plot of RIN
ggsave("Gráficos/Hígado/outlier_O5YT/PCA_hígado_RIN_antes_outlier.png", plot = pca_rin_label, width = 7, height = 4,
       dpi = 600)

# PCA plot of gender
ggsave("Gráficos/Hígado/outlier_O5YT/PCA_hígado_sexo_antes_outlier.png", plot = pca_sex_label, width = 7, height = 4,
       dpi = 600)

# PCA plot of age
ggsave("Gráficos/Hígado/outlier_O5YT/PCA_hígado_edad_antes_outlier.png", plot = pca_age_label, width = 7, height = 4,
       dpi = 600)

# PCA plot of DTHHRDY
ggsave("Gráficos/Hígado/outlier_O5YT/PCA_hígado_hardy_antes_outlier.png", plot = pca_hardy_label, width = 7, height = 4,
       dpi = 600)
