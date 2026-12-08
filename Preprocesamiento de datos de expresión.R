# ==============================================================================
#                    Preprocesamiento de datos de expresión
# ==============================================================================

# ----------------------------Filtrado de genes---------------------------------

# Genes con TPM > quantile(m.mean)[2] encontrados en más del 80% de las muestras

# dat se asigna como la matriz de expresión, y zero_th = 0.8 es el umbral de 
# muestras que debe cumplir con la proporción para que el gen sea retenido
filter_5 <- function(dat, zero_th = 0.8)
{
  # Aquí se calcula la media de TPM de cada gen, por fila, indicado por 1,
  # devuelve un vector numérico m.mean que da un promedio por cada gen.
  m.mean = apply(dat, 1, mean)
  # quantile(m.mean) divide el vector de medias en los 5 cuantiles estándar, al
  # usar [2] se extrae el valor escalar del Q1. Al aplicar dat > se genera una
  # matriz booleana en la que cada celda es TRUE si el valor es mayor que Q1
  # y FALSE si no lo es. Finalmente rowSums suma los TRUE que valen 1 por cada
  # fila.
  condition = rowSums(dat > quantile(m.mean)[2])
  # dim(dat) obtiene el número de columnas que se seleccionan con [2] y este 
  # resultado divide al valor de condition para dar el cociente que representa
  # el porcentaje de muestras que superan el Q1 por cada fila y lo compara con
  # el punto de corte zero_th. Como todo está dentro de corchetes y hay un
  # espacio después de la coma, se seleccionan todas las filas que cumplen con
  # el umbral, es decir, lo superan.
  dat_filter = dat[condition/dim(dat)[2] > zero_th, ] 
  # Se usar para devolver la matriz reducida y lista para los siguientes pasos
  return(dat_filter)
}


Liver_tpm_filter = filter_5(Liver_tpm)
Intestine_tpm_filter = filter_5(Intestine_tpm)

dim(Liver_tpm_filter)  
## 24745   genes
##   214 samples
Liver_tpm_filter[1:3, 1:3]

dim(Intestine_tpm_filter) 
## 28799   genes
##   195 samples
Intestine_tpm_filter[1:3, 1:3]

#-----------------------Normalización por cuantiles-----------------------------
# Carga el paquete de Bioconductor que implementa algoritmos optimizados de 
# normalización en lenguaje C para alta velocidad computacional.
library(preprocessCore)

## liver samples
dim(Liver_tpm_filter)
## 22304   193
Liver_tpm_filter[1:3, 1:3] 

# La normalización por cuantiles fuerza a que todas las muestras de un tejido 
# compartan exactamente la misma distribución estadística empírica (mismos 
# percentiles globales), eliminando sesgos derivados de diferencias técnicas en 
# la profundidad de secuenciación o preparación de librerías.

# normalize.quantiles() requiere de una matriz numérica pura por eso se aplica
# as.matrix(), y ejecuta el algoritmo en 4 pasos:
# 1. Ordena los niveles de expresión de cada muestra de menor a mayor.
# 2. Calcula el promedio de cada fila a través de todas las columnas (muestras).
# 3. Reemplaza los valores ordenados de cada muestra por dicho promedio.
# 4. Devuelve cada gen a su posición de fila original.
Liver_quantile = normalize.quantiles(as.matrix(Liver_tpm_filter))
# Como la función se compila en C, elimina nombres de columnas y filas
Liver_quantile[1:3, 1:3]

# Se restauran los nombres de las columnas y filas
colnames(Liver_quantile) = colnames(Liver_tpm_filter)
rownames(Liver_quantile) = rownames(Liver_tpm_filter)
Liver_quantile[1:3, 1:3]

## small intestine samples
dim(Intestine_tpm_filter) 
## 28799   195
Intestine_tpm_filter[1:3, 1:3]

Intestine_quantile = normalize.quantiles(as.matrix(Intestine_tpm_filter))
Intestine_quantile[1:3, 1:3]

colnames(Intestine_quantile) = colnames(Intestine_tpm_filter)
rownames(Intestine_quantile) = rownames(Intestine_tpm_filter)
Intestine_quantile[1:3, 1:3]

#------------------------Normalización logarítmica------------------------------
# Se aplica una ransformación logarítmica en base 2 con pseudoconteo, esto
# debido a que el logaritmo 2 de 0 no está definido, por lo que se agrega +1 
# para que el valor final sea 0 preservando el valor de lecturas basales con 0.

# Los datos de secuenciación en escala lineal presentan heterocedasticidad 
# (la varianza aumenta drásticamente en genes altamente expresados). La 
# transformación logarítmica estabiliza la varianza a lo largo de todo el rango 
# dinámico.

Liver_quantile[1:3, 1:3]
Liver_log = log2(Liver_quantile + 1)
Liver_log[1:3, 1:3]

Intestine_quantile[1:3, 1:3]
Intestine_log = log2(Intestine_quantile + 1)
Intestine_log[1:3, 1:3]

#--------------------- Chequeo de los datos antes del WGCNA---------------------
# goodSamplesGenes esta función se usa para revisar la matriz de expresión 
# antes del WGCNA.

library(WGCNA)

#------------------------------------Hígado-------------------------------------

Liver_log[1:3, 1:3]

# Aplica una transposición porque así lo solicita la función, ahora las muestras
# están en las filas y los genes en las columnas.
Liver_log_t = as.data.frame(t(Liver_log))
dim(Liver_log_t)
## 214 24745

Liver_log_t[1:3, 1:3]
# goodSamplesGenes evalúa la integridad de la matriz de expresión, detecta genes
# con varianza 0, valores ausentes o anómales (NA, NaN o infinitos [inf]) y
# muestras o genes incompletos, verbose = 3 indica un reporte detallado de 
# pasos y advertencias.
gsg = goodSamplesGenes(Liver_log_t, verbose = 3)
# Si el valor es TRUE todas las muestras y todos los genes pasaron el control de
# calidad; los datos están limpios y listos para continuar sin eliminar nada, si 
# es FALSE se deben eliminar las muestras que no pasan. 
gsg$allOK   
## El valor es TRUE por lo que las muestras están listas


Liver_log[1:3, 1:3]
Liver_log_t = as.data.frame(t(Liver_log))
dim(Liver_log_t) 
## 214 24745

## Si se devuelve un falso se puede intentar esto:
if (!gsg$allOK)
{
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(Liver_log_t)[!gsg$goodGenes], collapse= ", ")));
  
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(Liver_log_t)[!gsg$goodSamples], collapse=", ")));
  
  Liver_log_t= Liver_log_t[gsg$goodSamples, gsg$goodGenes]
}

#---------------------------Vizualización de los datos--------------------------
#+++++++++++++++++++++++++++++++Importante++++++++++++++++++++++++++++++++++++++
# Aquí se está usando Liver_log_t que después de pasar por todo el proceso de 
# análisis y en especial en el dendograma de agrupamiento jerárquico se
# encuentra que la muestra GTEX-O5YT es un outlier por lo que se filtra y 
# a partir de esta nueva información se genera Liver_log_t_filtered que tiene
# 213 muestras en lugar de 214, y también se genera Liver_conf_pheno_filtered
# que es el otro que se usa para generar los gráficos.

# Se define el objeto dat y se convierte a dataframe aplicando una transposición
dat = as.data.frame(t(Liver_log_t_filtered))
dim(dat) 
dat[1:3, 1:3]

# Se define el objeto batch_df a partir del dataset con todos los datos
batch_df = Liver_conf_pheno_filtered
dim(batch_df)
batch_df[1:3,]

# Se comprueba que la columna SAMPID de batch_df sea igual y en el mismo orden
# que los nombres de las columnas en el objeto dat.
identical(batch_df$SAMPID, colnames(dat)) # TRUE
# Deber ser TRUE

# if(F) (o if(FALSE)): Indica a R que no ejecute este bloque automáticamente si 
# se corre todo el script de corrido (source()). Se hace para control de calidad

## Gráfico PCA
if(F)
{ 
  # aquete especializado en la extracción y visualización elegante de métodos 
  # multivariados (PCA, clústeres).
  library(factoextra)
  # Se transpone la matriz para que las filas sean muestras y las columnas los
  # genes porque así lo solicita prcomp(). Se usa scale=TRUE para estandarizar
  # cada gen a media cero y varianza unitaria (z-score), para evitar que los 
  # genes con TPM muy alto dominen los PC.
  pca = prcomp(t(dat), scale=TRUE)
  # Se genera un Scree Plot (gráfico de sedimentación) que muestra el porcentaje
  # de varianza total explicado por cada uno de los componentes principales
  p1 = fviz_eig(pca, addlabels = TRUE, main = "Scree Plot - Liver") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p1)
  
  # Extrae dinámicamente la proporción de varianza explicada por el primer y 
  # segundo componente desde la matriz summary(pca)$importance para utilizarlos 
  # como etiquetas en los ejes (ejemplo: "PC1 (28.4%)").
  xlab <- paste("PC1","(",round((summary(pca))$importance[2,1]*100,1),"%)",sep="")
  ylab <- paste("PC2","(",round((summary(pca))$importance[2,2]*100,1),"%)",sep="")
  
  # Los gráficos de dispersión proyectan las muestras en el espacio 
  # bidimensional de PC1 frente a PC2 utilizando las coordenadas de las muestras
  # (pca$x), incorporando:
  # geom_point(): Grafica cada muestra individual como un punto.
  # stat_ellipse(): Dibuja elipses de confianza alrededor de cada grupo para 
  # visualizar si las categorías se separan o se superponen.
  
  # PCA plot of SMTSISCH
  SMTSISCH = batch_df$discrete_SMTSISCH
  pca1 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = SMTSISCH)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Ischemic Time (SMTSISCH)", color = "Ischemic time (min)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca1)
  
  # PCA plot of RIN
  RIN = batch_df$discrete_RIN
  pca2 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = RIN)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - RNA Integrity Number (SMRIN)", color = "RIN Range") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca2)
  
  # PCA plot of gender
  sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female"))
  pca3 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = sex)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Donor Sex", color = "Sex") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca3)
  
  # PCA plot of age
  age = as.factor(batch_df$AGE)
  pca4 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = age)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Age", color = "Age Range (years)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca4)
  
  # PCA plot of DTHHRDY
  DTHHRDY = as.factor(batch_df$DTHHRDY)
  pca5 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = DTHHRDY)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Hardy Scale (DTHHRDY)", color = "Scale") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca5)
  
  # Guardar los gráficos
  
  # Scree Plot
  ggsave("Gráficos/ScreePlot_hígado_antes.png", plot = p1, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of SMTSISCH
  ggsave("Gráficos/PCA_hígado_isquemia_antes.png", plot = pca1, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of RIN
  ggsave("Gráficos/PCA_hígado_RIN_antes.png", plot = pca2, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of gender
  ggsave("Gráficos/PCA_hígado_sexo_antes.png", plot = pca3, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of age
  ggsave("Gráficos/PCA_hígado_edad_antes.png", plot = pca4, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of DTHHRDY
  ggsave("Gráficos/PCA_hígado_hardy_antes.png", plot = pca5, width = 7, height = 4,
         dpi = 600)
}

## Gráfico de caja

# Este bloque transforma la matriz de expresión de un formato ancho (wide) a un
# formato largo (long) y genera un diagrama de cajas (boxplot) por muestra para 
# verificar la homogeneidad de las distribuciones transcriptómicas tras la 
# normalización.

if(F)
{
  library(reshape2)
  library(ggplot2)
  dat[1:3, 1:3]
  dim(dat) 
  
  # Convierte la base en un dataframe se crea una columna (gene_id) con los
  # identificadores de Ensembl que estaban como nombres de fila dat[, 1:ncol(dat)]
  dat_m = data.frame(gene_id = rownames(dat), dat[, 1:ncol(dat)])
  dim(dat_m)
  dat_m[1:3, 1:3]
  # Utiliza el paquete reshape2 para pivotar la matriz, reduce el número de
  # de columnas, que son gene_id,  variable (muestra) y valor (expresión).
  dat_L = melt(dat_m, id = "gene_id")
  # Se renombran las columnas generadas por defecto con los nomnbres descritos
  colnames(dat_L)[2:3] = c("sample", "exprs")
  dim(dat_L)
  dat_L[1:4, ]
  # Al crear dat_m con data.frame se convierten los guiones de los nombres de
  # las muestras en puntos, se usa gsub() para identificar el signo y cambiarlo
  # por el deseado en una columna específica.
  dat_L$sample = gsub(".", "-", dat_L$sample, fixed = TRUE) 
  dat_L[1:4, ]
  
  # Se crea una columna SUBJID usando el df creado a partir de la función 
  # match() entre la columna sample de datL y SAMPID de batch_df
  dat_L$SUBJID = batch_df$SUBJID[match(dat_L$sample, batch_df$SAMPID)]
  # Incorpora el rango discreto de la isquemia como variable categórica. Se usan
  # las columnas sample de la base de datos a modificar y SAMPID que tienen los
  # mismos valores para hacer el match(), estos valores están en la columna
  # discrete_SMTSISCH de la base batch_df, se usa as.factor() para indicar que
  # es una variabel categórica de jerarquía
  dat_L$SMTSISCH = as.factor(batch_df$discrete_SMTSISCH[match(dat_L$sample, batch_df$SAMPID)])  
  dat_L[1:5, ] 
  
  # Grafica la base dat_L poniendo cada muestra (SUBJID) en el eje x y la 
  # expresión en el eje y.
  boxplot = ggplot(data = dat_L, aes(x = SUBJID, y = exprs)) +
    # theme(...) rota las etiquetas de las muestras y reduce la tipografía en 5
    # puntos para que no se empalmen.
    geom_boxplot(fill = "#5D9CEC",
                 color = "gray20",
                 width = 0.6,
                 outlier.shape = NA,
                 linewidth = 0.3) +
    coord_cartesian(ylim = c(0, 16)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.5),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(title = "Liver - Expression Distribution by Sample",
         x = "Donor (SUBJID)",
         y = "log2(TPM +1)")
  
  ggsave("Gráficos/boxplot_higado.png", plot = boxplot, width = 18, height = 6,
         dpi = 600)
}


## Dendograma de agrupamiento jerarquíco
if(F)
{
  library(WGCNA)
  # sampleTree es el objeto, se usa hclust(), t(dat) transpone la matriz, dist()
  # calcula la matriz de distancias euclidianas entre todos los pares de
  # muestras en funciones de sus niveles de expresión génica. Finalmente, 
  # hclust() hace el agrupamiento jerárquico mediante el método estándar.
  sampleTree = hclust(dist(t(dat)), method = "average")
  
  # Guardar el gráfico
  png("Gráficos/Sample_clustering_dendrogram_liver_linea.png", 
      width = 21, 
      height = 6, 
      units = "in", 
      res = 600)
  
  # Ajusta los márgenes exteriores de la figura (bottom, left, top, right)
  par(mar = c(5, 5, 3, 1))
  
  plot(sampleTree, 
       main = "Sample clustering (Liver)", 
       sub = "", 
       xlab = "",
       cex = 0.35, # Reduce el tamaño de los nombres de muestras
       cex.lab = 1.2, 
       cex.axis = 1.0, 
       cex.main = 1.4)
  
# Usar solo si se quiere visualizar la línea de corte  
# abline(h = 135, col = "red", lty = 2, lwd = 2)
  
  dev.off()
}
#-------------------------------Filtrado de outliers---------------------------
# En este paso se encontró que la muestra GTEX-O5YT-0826-SM-3TW8N era un outlier
# ya que aparece en una rama separada del resto de muestras cuando se usa una
# la línea de corte en h = 135. Por lo que se eliminará usando la función 
# cutreeStatic() de WGCNA.

# Comprobación numérica
# 1. Matriz de correlación entre muestras
#sample_cor = cor(t(Liver_log_t), use = "p")

# 2. Conectividad escalar por muestra (suma de correlaciones)
#k = apply(sample_cor, 1, sum) - 1

# 3. Puntuación Z de estandarización
#Z.k = scale(k)

# 4. Identificar muestras con Z.k < -2.5 o -3 (desviaciones estándar por debajo de la media)
#outliers_Z = names(k)[Z.k < -2.5]
#print(outliers_Z)

# Genera las siguientes muestras, pero solo se eliminará la muestra que se ve
# en el dendograma
# "GTEX-11TT1-1726-SM-5EQLJ" 
# "GTEX-132AR-0426-SM-5IFH8" 
# "GTEX-13O1R-2026-SM-5KM3N"
# "GTEX-13OVJ-1026-SM-5IFGI" 
# "GTEX-1H1DF-1326-SM-9WPPR" 
# "GTEX-O5YT-0826-SM-3TW8N" <------ solo este se elimina
# "GTEX-QXCU-1826-SM-HLJS6"

# Se genera una base de datos que será la que contiene el resultado después del
# corte con la función, se estable el corte en 135 según el dendograma y se
# establece que el clúster mínimo debe tener 10 muestras, así eliminando el 
# outlier

#clust = cutreeStatic(sampleTree, cutHeight = 135, minSize = 10)
# Se verifica la distribución de los clústeres
#table(clust)
# 0   1  | 0 se refiere al grupo de descartados que corresponde a 1
# 1 213  | 1 se refiere al grupo retenido que son las 213 muestras restantes

# Se filtra la matriz de expresión transpuesta para conservar solo el cluster 1

#keepSamples = (clust == 1)
#Liver_log_t_filtered = Liver_log_t[keepSamples, ]
#dim(Liver_log_t_filtered) 213 muestras 24745 genes

# Se hace el match con Liver_conf_pheno

#Liver_conf_pheno_filtered = Liver_conf_pheno[match(rownames(Liver_log_t_filtered), 
#                                                   Liver_conf_pheno$SAMPID), ]
#dim(Liver_conf_pheno_filtered) # 213 muestras 12 columnas

## Correlación de variables con los componentes principales
if(F)
{
  # Se calculará el coeficiente de determinación (R^2) que es una métrica que 
  # cuantifica la proporción de la varianza total de una variable dependiente
  # que es explicada por una y más variables independientes a través de un
  # modelo de regresión.
  
  # Número de componentes principales a incluir en el análisis 
  n_pcs = 5
  # pca$x: Es la matriz de scores o proyecciones generada por prcomp(). Cada 
  # fila representa una muestra biológica y cada columna un PC. Filtra solo las
  # primeras 5 columnas conservando todas las muestras.
  pcs = pca$x[, 1:n_pcs]
  
  # Se seleccionan y se preparan las covariables de interés asegurando el orden
  # de las muestras
  
  # Aquí se usa match(rownames(pcs), batch_df$SAMPID) para garantizar que los 
  # nombres de las filas sean los mismos que los nombres de las muestras en la
  # columna SAMPID que tiene estas muestras. 
  # La isquemia y el RIN se conservan como variables continuas y el sexo, la
  # edad y el tipo de muerte se convierten a factores con as.factor()
  covariates = data.frame(
    Ischemia  = batch_df$SMTSISCH[match(rownames(pcs), batch_df$SAMPID)],
    RIN       = batch_df$SMRIN[match(rownames(pcs), batch_df$SAMPID)],
    Sex       = as.factor(batch_df$SEX[match(rownames(pcs), batch_df$SAMPID)]),
    Age       = as.factor(batch_df$AGE[match(rownames(pcs), batch_df$SAMPID)]),
    Hardy     = as.factor(batch_df$DTHHRDY[match(rownames(pcs), batch_df$SAMPID)])
  )
  
  # Se inicia la matriz para almacenar los valores de R2
  
  # matrix(NA, nrow = 5, ncol = 5): Reserva un espacio en memoria de 5 x 5 
  # relleno temporalmente con valores NA.Y dimnames asigna nombres semánticos
  # a la matriz. Las filas tienen los nombres de las 5 covariables y las 
  # columnas tienen el nombre los componentes (PC1...PC5)
  r2_mat = matrix(NA,
                  nrow = ncol(covariates),
                  ncol = n_pcs,
                  dimnames = list(colnames(covariates), colnames(pcs)))
  
  # Se ajusta el modelo lineal para cada covariable - PC 
  
  # Doble bucle for: Realiza una evaluación exhaustiva de todas las 
  # combinaciones posibles (5 x 5 = 25 modelos lineales independientes).
  for (i in seq_len(ncol(covariates))) {
    for (j in seq_len(n_pcs)) {
      # trait = covariates[[i]] / pc_val = pcs[, j]: Extrae el vector de la 
      # covariable i (variable independiente X) y el vector de coordenadas 
      # del componente j (variable dependiente Y).
      trait = covariates[[i]]
      pc_val = pcs[, j]
      
      # lm() calcula automáticamente la regresión simpre (continuas) o ANOVA
      # (factores)
      
      # fit = lm(pc_val ~ trait): Ajusta el modelo lineal general, Si trait es 
      # numérico, realiza una regresión lineal simple. Si trait es un factor, R 
      # aplica internamente codificación dummy y realiza un análisis de varianza
      # (ANOVA unidireccional), evaluando si las medias de los scores del PC 
      # difieren significativamente entre categorías.
      fit = lm(pc_val ~ trait)
      # summary(fit)$r.squared: Extrae el coeficiente de determinación R^2, el 
      # cual representa la proporción de la variabilidad del componente 
      # principal que es explicada directamente por esa covariable.
      # r2_mat[i, j] = ...: Almacena el valor numérico en su celda 
      # correspondiente dentro de la matriz final.
      r2_mat[i, j] = summary(fit)$r.squared
    }
  }
  
  # Se vizualiza el mapa de calor de correlaciones
  library(pheatmap)
  
  pheatmap(r2_mat,
           display_numbers = matrix(sprintf("%.2f", r2_mat), nrow = nrow(r2_mat)),
           fontsize_number = 10,
           color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#DE2D26", "#A50F15"))(50),
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           main = "Covariate - PC Association (R²) - Liver",
           filename = "Gráficos/Hígado/Heatmap_R2_pheatmap_higado.png", # Guarda directamente
           width = 7,
           height = 5.5)
}
#-----------------------------------Intestino-----------------------------------

Intestine_log[1:3, 1:3]
# Aplica una transposición porque así lo solicita la función, ahora las muestras
# están en las filas y los genes en las columnas.
Intestine_log_t = as.data.frame(t(Intestine_log))
dim(Intestine_log_t)
## 195 28799

Intestine_log_t[1:3, 1:3]
# goodSamplesGenes evalúa la integridad de la matriz de expresión, detecta genes
# con varianza 0, valores ausentes o anómales (NA, NaN o infinitos [inf]) y
# muestras o genes incompletos, verbose = 3 indica un reporte detallado de 
# pasos y advertencias.
gsg = goodSamplesGenes(Intestine_log_t, verbose = 3)
# Si el valor es TRUE todas las muestras y todos los genes pasaron el control de
# calidad; los datos están limpios y listos para continuar sin eliminar nada, si 
# es FALSE se deben eliminar las muestras que no pasan. 
gsg$allOK   
## El valor es TRUE por lo que las muestras están listas


Intestine_log[1:3, 1:3]
Intestine_log_t = as.data.frame(t(Intestine_log))
dim(Intestine_log_t) 
## 195 28799

Intestine_log_t[1:3, 1:3]
gsg = goodSamplesGenes(Intestine_log_t, verbose = 3)
gsg$allOK  
## El valor es TRUE por lo que las muestras están listas

## Si se devuelve un falso se puede intentar esto:
if (!gsg$allOK)
{
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(Intestine_log_t)[!gsg$goodGenes], collapse= ", ")));
  
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(Intestine_log_t)[!gsg$goodSamples], collapse=", ")));
  
  Intestine_log_t= Intestine_log_t[gsg$goodSamples, gsg$goodGenes]
}

#---------------------------Vizualización de los datos--------------------------
# Se define el objeto dat y se convierte a dataframe aplicando una transposición
dat = as.data.frame(t(Intestine_log_t))
dim(dat) 
dat[1:3, 1:3]

# Se define el objeto batch_df a partir del dataset con todos los datos
batch_df = SmallIntestine_conf_pheno
dim(batch_df)
batch_df[1:3,]

# Se comprueba que la columna SAMPID de batch_df sea igual y en el mismo orden
# que los nombres de las columnas en el objeto dat.
identical(batch_df$SAMPID, colnames(dat)) # TRUE
# Deber ser TRUE

# if(F) (o if(FALSE)): Indica a R que no ejecute este bloque automáticamente si 
# se corre todo el script de corrido (source()). Se hace para control de calidad

## Gráfico PCA
if(F)
{
  # aquete especializado en la extracción y visualización elegante de métodos 
  # multivariados (PCA, clústeres).
  library(factoextra)
  # Se transpone la matriz para que las filas sean muestras y las columnas los
  # genes porque así lo solicita prcomp(). Se usa scale=TRUE para estandarizar
  # cada gen a media cero y varianza unitaria (z-score), para evitar que los 
  # genes con TPM muy alto dominen los PC.
  pca = prcomp(t(dat), scale=TRUE)
  # Se genera un Scree Plot (gráfico de sedimentación) que muestra el porcentaje
  # de varianza total explicado por cada uno de los componentes principales
  p1 = fviz_eig(pca, addlabels = TRUE, main = "Scree Plot - Intestine") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p1)
  
  # Extrae dinámicamente la proporción de varianza explicada por el primer y 
  # segundo componente desde la matriz summary(pca)$importance para utilizarlos 
  # como etiquetas en los ejes (ejemplo: "PC1 (28.4%)").
  xlab <- paste("PC1","(",round((summary(pca))$importance[2,1]*100,1),"%)",sep="")
  ylab <- paste("PC2","(",round((summary(pca))$importance[2,2]*100,1),"%)",sep="")
  
  # Los gráficos de dispersión proyectan las muestras en el espacio 
  # bidimensional de PC1 frente a PC2 utilizando las coordenadas de las muestras
  # (pca$x), incorporando:
  # geom_point(): Grafica cada muestra individual como un punto.
  # stat_ellipse(): Dibuja elipses de confianza alrededor de cada grupo para 
  # visualizar si las categorías se separan o se superponen.
  
  # PCA plot of SMTSISCH
  SMTSISCH = batch_df$discrete_SMTSISCH
  pca1 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = SMTSISCH)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Ischemic Time (SMTSISCH)", color = "Ischemic time (min)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca1)
  
  # PCA plot of RIN
  RIN = batch_df$discrete_RIN
  pca2 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = RIN)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - RNA Integrity Number (SMRIN)", color = "RIN Range") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca2)
  
  # PCA plot of gender
  sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female"))
  pca3 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = sex)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Donor Sex", color = "Sex") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca3)
  
  # PCA plot of age
  age = as.factor(batch_df$AGE)
  pca4 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = age)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Age", color = "Age Range (years)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca4)
  
  # PCA plot of DTHHRDY
  DTHHRDY = as.factor(batch_df$DTHHRDY)
  pca5 = ggplot(as.data.frame(pca$x), aes(x = PC1, y = PC2, color = DTHHRDY)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Hardy Scale (DTHHRDY)", color = "Scale") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca5)
  
  # Guardar los gráficos
  
  # Scree Plot
  ggsave("Gráficos/ScreePlot_intestino_antes.png", plot = p1, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of SMTSISCH
  ggsave("Gráficos/PCA_intestino_isquemia_antes.png", plot = pca1, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of RIN
  ggsave("Gráficos/PCA_intestino_RIN_antes.png", plot = pca2, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of gender
  ggsave("Gráficos/PCA_intestino_sexo_antes.png", plot = pca3, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of age
  ggsave("Gráficos/PCA_intestino_edad_antes.png", plot = pca4, width = 7, height = 4,
         dpi = 600)
  
  # PCA plot of DTHHRDY
  ggsave("Gráficos/PCA_intestino_hardy_antes.png", plot = pca5, width = 7, height = 4,
         dpi = 600)
}

## Gráfico de caja

# Este bloque transforma la matriz de expresión de un formato ancho (wide) a un
# formato largo (long) y genera un diagrama de cajas (boxplot) por muestra para 
# verificar la homogeneidad de las distribuciones transcriptómicas tras la 
# normalización.

if(F)
{
  library(reshape2)
  library(ggplot2)
  dat[1:3, 1:3]
  dim(dat) 
  
  # Convierte la base en un dataframe se crea una columna (gene_id) con los
  # identificadores de Ensembl que estaban como nombres de fila dat[, 1:ncol(dat)]
  dat_m = data.frame(gene_id = rownames(dat), dat[, 1:ncol(dat)])
  dim(dat_m)
  dat_m[1:3, 1:3]
  # Utiliza el paquete reshape2 para pivotar la matriz, reduce el número de
  # de columnas, que son gene_id,  variable (muestra) y valor (expresión).
  dat_L = melt(dat_m, id = "gene_id")
  # Se renombran las columnas generadas por defecto con los nomnbres descritos
  colnames(dat_L)[2:3] = c("sample", "exprs")
  dim(dat_L)
  dat_L[1:4, ]
  # Al crear dat_m con data.frame se convierten los guiones de los nombres de
  # las muestras en puntos, se usa gsub() para identificar el signo y cambiarlo
  # por el deseado en una columna específica.
  dat_L$sample = gsub(".", "-", dat_L$sample, fixed = TRUE) 
  dat_L[1:4, ]
  
  # Se crea una columna SUBJID usando el df creado a partir de la función 
  # match() entre la columna sample de datL y SAMPID de batch_df
  dat_L$SUBJID = batch_df$SUBJID[match(dat_L$sample, batch_df$SAMPID)]
  # Incorpora el rango discreto de la isquemia como variable categórica. Se usan
  # las columnas sample de la base de datos a modificar y SAMPID que tienen los
  # mismos valores para hacer el match(), estos valores están en la columna
  # discrete_SMTSISCH de la base batch_df, se usa as.factor() para indicar que
  # es una variabel categórica de jerarquía
  dat_L$SMTSISCH = as.factor(batch_df$discrete_SMTSISCH[match(dat_L$sample, batch_df$SAMPID)])  
  dat_L[1:5, ] 
  
  # Grafica la base dat_L poniendo cada muestra (SUBJID) en el eje x y la 
  # expresión en el eje y.
  boxplot = ggplot(data = dat_L, aes(x = SUBJID, y = exprs)) +
    # theme(...) rota las etiquetas de las muestras y reduce la tipografía en 5
    # puntos para que no se empalmen.
    geom_boxplot(fill = "#5D9CEC",
                 color = "gray20",
                 width = 0.6,
                 outlier.shape = NA,
                 linewidth = 0.3) +
    coord_cartesian(ylim = c(0, 16)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.5),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(title = "Intestine - Expression Distribution by Sample",
         x = "Donor (SUBJID)",
         y = "log2(TPM +1)")
  
  ggsave("Gráficos/boxplot_intestino.png", plot = boxplot, width = 18, height = 6,
         dpi = 600)
}


## Dendograma de agrupamiento jerarquíco
if(F)
{
  # sampleTree es el objeto, se usa hclust(), t(dat) transpone la matriz, dist()
  # calcula la matriz de distancias euclidianas entre todos los pares de
  # muestras en funciones de sus niveles de expresión génica. Finalmente, 
  # hclust() hace el agrupamiento jerárquico mediante el método estándar.
  sampleTree = hclust(dist(t(dat)), method = "average")
  
  # Guardar el gráfico
  png("Gráficos/Sample_clustering_dendrogram_Intestine.png", 
      width = 21, 
      height = 6, 
      units = "in", 
      res = 600)
  
  # Ajusta los márgenes exteriores de la figura (bottom, left, top, right)
  par(mar = c(5, 5, 3, 1))
  
  plot(sampleTree, 
       main = "Sample clustering (Intestine)", 
       sub = "", 
       xlab = "",
       cex = 0.35, # Reduce el tamaño de los nombres de muestras
       cex.lab = 1.2, 
       cex.axis = 1.0, 
       cex.main = 1.4)
  dev.off()
}

## Correlación de variables con los componentes principales
if(F)
{
  # Se calculará el coeficiente de determinación (R^2) que es una métrica que 
  # cuantifica la proporción de la varianza total de una variable dependiente
  # que es explicada por una y más variables independientes a través de un
  # modelo de regresión.
  
  # Número de componentes principales a incluir en el análisis 
  n_pcs = 5
  # pca$x: Es la matriz de scores o proyecciones generada por prcomp(). Cada 
  # fila representa una muestra biológica y cada columna un PC. Filtra solo las
  # primeras 5 columnas conservando todas las muestras.
  pcs = pca$x[, 1:n_pcs]
  
  # Se seleccionan y se preparan las covariables de interés asegurando el orden
  # de las muestras
  
  # Aquí se usa match(rownames(pcs), batch_df$SAMPID) para garantizar que los 
  # nombres de las filas sean los mismos que los nombres de las muestras en la
  # columna SAMPID que tiene estas muestras. 
  # La isquemia y el RIN se conservan como variables continuas y el sexo, la
  # edad y el tipo de muerte se convierten a factores con as.factor()
  covariates = data.frame(
    Ischemia  = batch_df$SMTSISCH[match(rownames(pcs), batch_df$SAMPID)],
    RIN       = batch_df$SMRIN[match(rownames(pcs), batch_df$SAMPID)],
    Sex       = as.factor(batch_df$SEX[match(rownames(pcs), batch_df$SAMPID)]),
    Age       = as.factor(batch_df$AGE[match(rownames(pcs), batch_df$SAMPID)]),
    Hardy     = as.factor(batch_df$DTHHRDY[match(rownames(pcs), batch_df$SAMPID)])
  )
  
  # Se inicia la matriz para almacenar los valores de R2
  
  # matrix(NA, nrow = 5, ncol = 5): Reserva un espacio en memoria de 5 x 5 
  # relleno temporalmente con valores NA.Y dimnames asigna nombres semánticos
  # a la matriz. Las filas tienen los nombres de las 5 covariables y las 
  # columnas tienen el nombre los componentes (PC1...PC5)
  r2_mat = matrix(NA,
                  nrow = ncol(covariates),
                  ncol = n_pcs,
                  dimnames = list(colnames(covariates), colnames(pcs)))
  
  # Se ajusta el modelo lineal para cada covariable - PC 
  
  # Doble bucle for: Realiza una evaluación exhaustiva de todas las 
  # combinaciones posibles (5 x 5 = 25 modelos lineales independientes).
  for (i in seq_len(ncol(covariates))) {
    for (j in seq_len(n_pcs)) {
      # trait = covariates[[i]] / pc_val = pcs[, j]: Extrae el vector de la 
      # covariable i (variable independiente X) y el vector de coordenadas 
      # del componente j (variable dependiente Y).
      trait = covariates[[i]]
      pc_val = pcs[, j]
      
      # lm() calcula automáticamente la regresión simpre (continuas) o ANOVA
      # (factores)
      
      # fit = lm(pc_val ~ trait): Ajusta el modelo lineal general, Si trait es 
      # numérico, realiza una regresión lineal simple. Si trait es un factor, R 
      # aplica internamente codificación dummy y realiza un análisis de varianza
      # (ANOVA unidireccional), evaluando si las medias de los scores del PC 
      # difieren significativamente entre categorías.
      fit = lm(pc_val ~ trait)
      # summary(fit)$r.squared: Extrae el coeficiente de determinación R^2, el 
      # cual representa la proporción de la variabilidad del componente 
      # principal que es explicada directamente por esa covariable.
      # r2_mat[i, j] = ...: Almacena el valor numérico en su celda 
      # correspondiente dentro de la matriz final.
      r2_mat[i, j] = summary(fit)$r.squared
    }
  }
    

  
  # Se vizualiza el mapa de calor de correlaciones
  library(pheatmap)
  
  pheatmap(r2_mat,
           display_numbers = matrix(sprintf("%.2f", r2_mat), nrow = nrow(r2_mat)),
           fontsize_number = 10,
           color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#DE2D26", "#A50F15"))(50),
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           main = "Covariate - PC Association (R²) - Small Intestine",
           filename = "Gráficos/Intestino/Heatmap_R2_pheatmap_intestino.png", # Guarda directamente
           width = 7,
           height = 5.5)

}

#--------------------Ajuste de la influencia de SMTSISCH -----------------------
# En el pipeline que realicé anteriormente, eliminé la influencia de la
# isquemia, el RIN y el tipo de muerte (Hardy) para hígado y para intestino
# solo eliminé la isquemia, por lo que los resultados entre hígado e intestino
# no eran comparables porque no tenían el mismo tratamiento. Además, tanto el 
# RIN como el tipo de muerte tienen un relación directa con el tiempo de 
# isquemia, al eliminar el efecto de 3 variables tan correlacionadas, hay una 
# alta probabilida de eliminar variabilidad biológica.

# Se transpone la matriz en formato WGCNA a formato tradicional genes x muestras
dat = as.data.frame(t(Liver_log_t_filtered))
dim(dat)


dat[1:3, 1:3]

batch_df = Liver_conf_pheno_filtered
dim(batch_df)

batch_df[1:3,]

# Se verificca que los nombres de las columnas sean correctos comprobando que 
# el contenido y el orden sea idénticos.
identical(batch_df$SAMPID, colnames(dat)) 
## Debe ser TRUE

# El objeto gene_adjust resulta de usar apply() que itera sobre la base de datos
# dat, en las filas (1) la función gene.
gene_adjust =  apply(dat, 1, 
                     function(gene)
                     {
                       # Ajusta un modelo de regresión lineal simple para cada
                       # gen
                       fit = lm(gene ~ batch_df$SMTSISCH)
                       # Extrae el vector de residuos epsilon.
                       xx = fit$residuals
                     }
)


gene_adjust[1:3, 1:3]

# Se transpone de nuevo para guardarlo en formato de WGCNA muestras x genes
dat_adjust = t(gene_adjust)
dim(dat_adjust)

dat_adjust[1:3, 1:3]

# Se verifica el contenido y el orden
identical(colnames(dat_adjust), batch_df$SAMPID)

#saveRDS(dat_adjust, "Bases de datos/Liver_adjust.rds")
#saveRDS(dat_adjust,  "Bases de datos/SmallIntestine_adjust.rds")

#---------------------Visualización después del ajuste--------------------------

###---------------------------------Hígado--------------------------------------
# Se carga la base de datos
# dat_adjust = readRDS("Bases de datos/Liver_adjust.rds")

## PCA plot
if(F)
{
  library(factoextra)
  pca_adjust = prcomp(t(dat_adjust), scale=TRUE)
  p1 = fviz_eig(pca_adjust, addlabels = TRUE, main = "Scree Plot - Liver") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p1)
  
  
  xlab <- paste("PC1","(",round((summary(pca_adjust))$importance[2,1]*100,1),"%)",sep="")
  ylab <- paste("PC2","(",round((summary(pca_adjust))$importance[2,2]*100,1),"%)",sep="")
  
  # Gráfico PCA de isquemia
  SMTSISCH = batch_df$discrete_SMTSISCH
  pca1 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = SMTSISCH)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Ischemic Time (SMTSISCH)", color = "Ischemic time (min)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca1)
  
  # Gráfico PCA de RIN
  RIN = batch_df$discrete_RIN
  pca2 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = RIN)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - RNA Integrity Number (SMRIN)", color = "RIN Range") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca2)
  
  # Gráfico PCA de sexo
  sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female"))
  pca3 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = sex)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Donor Sex", color = "Sex") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca3)
  
  # Gráfico PCA de edad
  age = as.factor(batch_df$AGE)
  pca4 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = age)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Age", color = "Age Range (years)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca4)
  
  # Gráfico PCA de escala de Hardy
  DTHHRDY = as.factor(batch_df$DTHHRDY)
  pca5 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = DTHHRDY)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Hardy Scale (DTHHRDY)", color = "Scale") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca5)
  
  # Guardar los gráficos
  
  # Scree Plot
  ggsave("Gráficos/Hígado/Después de ajuste/ScreePlot_hígado_despues.png",
         plot = p1, width = 7, height = 4, dpi = 600)
  
  # PCA plot of SMTSISCH
  ggsave("Gráficos/Hígado/Después de ajuste/PCA_hígado_isquemia_despues.png",
         plot = pca1, width = 7, height = 4, dpi = 600)
  
  # PCA plot of RIN
  ggsave("Gráficos/Hígado/Después de ajuste/PCA_hígado_RIN_despues.png", 
         plot = pca2, width = 7, height = 4, dpi = 600)
  
  # PCA plot of gender
  ggsave("Gráficos/Hígado/Después de ajuste/PCA_hígado_sexo_despues.png", 
         plot = pca3, width = 7, height = 4, dpi = 600)
  
  # PCA plot of age
  ggsave("Gráficos/Hígado/Después de ajuste/PCA_hígado_edad_despues.png", 
         plot = pca4, width = 7, height = 4, dpi = 600)
  
  # PCA plot of DTHHRDY
  ggsave("Gráficos/Hígado/Después de ajuste/PCA_hígado_hardy_despues.png", 
         plot = pca5, width = 7, height = 4, dpi = 600)
}

## boxplot
if(F)
{
  library(reshape2)
  library(ggplot2)
  dat_adjust[1:3, 1:3]
  dim(dat_adjust) 
  
  dat_adjust_m = data.frame(gene_id = rownames(dat_adjust), dat[, 1:ncol(dat_adjust)])
  dim(dat_adjust_m)
  dat_adjust_m[1:3, 1:3]
  dat_adjust_L = melt(dat_adjust_m, id = "gene_id")
  colnames(dat_adjust_L)[2:3] = c("sample", "exprs")
  dim(dat_adjust_L)
  dat_adjust_L[1:4, ]
  dat_adjust_L$sample = gsub(".", "-", dat_adjust_L$sample, fixed = TRUE)  
  dat_adjust_L[1:4, ]
  
  
  dat_adjust_L$SUBJID = batch_df$SUBJID[match(dat_adjust_L$sample, batch_df$SAMPID)]  
  dat_adjust_L$SMTSISCH = as.factor(batch_df$discrete_SMTSISCH[match(dat_adjust_L$sample, batch_df$SAMPID)])  
  dat_adjust_L[1:5, ] 
  
  boxplot = ggplot(data = dat_adjust_L, aes(x = SUBJID, y = exprs)) +
    geom_boxplot(fill = "#5D9CEC",
                 color = "gray20",
                 width = 0.6,
                 outlier.shape = NA,
                 linewidth = 0.3) +
    coord_cartesian(ylim = c(0, 16)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.5),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(title = "Liver - Expression Distribution by Sample",
         x = "Donor (SUBJID)",
         y = "log2(TPM +1)")
  
  ggsave("Gráficos/Hígado/Después de ajuste/boxplot_hígado_después.png", 
         plot = boxplot, width = 18, height = 6, dpi = 600)
}

## heatmap
if(F)
{
  library(pheatmap)
  # Se hace una normalización por Z-score por gen, haciendo centrado y escalado
  # entre muestras. scale(...) calcula la media y desviación estándar de cada 
  # gen y estandariza los valores a puntuación Z:
  select_dat = t(scale(t(dat_adjust)))
  dim(select_dat)
  select_dat[1:4,1:4]
  
  # Se construye una nueva tabla con la edad, el sexo y el tipo de muerte
  ac = data.frame(
    Age = as.factor(batch_df$AGE),
    Sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female")),
    `Hardy scale`= as.factor(batch_df$DTHHRDY),
    check.names = FALSE
  )
  
  ac[1:3, ]
  dim(ac)
  
  # Se agregan los códigos de las muestras de la columna SAMPID como nombres de 
  # fila de nueva tabla
  rownames(ac) = batch_df$SAMPID
  ac[1:3, ]
  
  # Se comprueba que cada columa esté reconocida como factor
  lapply(ac, function(x){ class(x)})
  
  # Se genera un Heatmap con clustering jerárquico de muestras
  pheatmap(
    mat = select_dat,
    cluster_rows = FALSE, # No agrupar genes para ahorrar memoria
    cluster_cols = TRUE, # Agrupar muestras para evaluar similitud
    show_rownames = FALSE, # Ocultar los nombres de los genes
    show_colnames = FALSE, # Ocultar nombres de muestras
    annotation_col = ac, # Barra de metadatos clínicos, superior
    annotation_legend = TRUE,
    fontsize = 10,
    main = "Sample and metadata alignment (Post-adjust)",
    filename = "Gráficos/Hígado/Después de ajuste/heatmap_higado_postajuste.png",
    width = 10,
    height = 8
  )
}

## Dendograma de agrupamiento jerarquíco
if(F)
{
  # sampleTree es el objeto, se usa hclust(), t(dat) transpone la matriz, dist()
  # calcula la matriz de distancias euclidianas entre todos los pares de
  # muestras en funciones de sus niveles de expresión génica. Finalmente, 
  # hclust() hace el agrupamiento jerárquico mediante el método estándar.
  sampleTree = hclust(dist(t(dat_adjust)), method = "average")
  
  # Guardar el gráfico
  png("Gráficos/Hígado/Después de ajuste/Sample_clustering_dendrogram_higado_despues.png", 
      width = 21, 
      height = 6, 
      units = "in", 
      res = 600)
  
  # Ajusta los márgenes exteriores de la figura (bottom, left, top, right)
  par(mar = c(5, 5, 3, 1))
  
  plot(sampleTree, 
       main = "Sample clustering (Liver)", 
       sub = "", 
       xlab = "",
       cex = 0.35, # Reduce el tamaño de los nombres de muestras
       cex.lab = 1.2, 
       cex.axis = 1.0, 
       cex.main = 1.4)
  dev.off()
}

## Correlación de variables con los componentes principales
if(F)
{
  # Se calculará el coeficiente de determinación (R^2) que es una métrica que 
  # cuantifica la proporción de la varianza total de una variable dependiente
  # que es explicada por una y más variables independientes a través de un
  # modelo de regresión.
  
  # Número de componentes principales a incluir en el análisis 
  n_pcs = 5
  # pca$x: Es la matriz de scores o proyecciones generada por prcomp(). Cada 
  # fila representa una muestra biológica y cada columna un PC. Filtra solo las
  # primeras 5 columnas conservando todas las muestras.
  pcs = pca_adjust$x[, 1:n_pcs]
  
  # Se seleccionan y se preparan las covariables de interés asegurando el orden
  # de las muestras
  
  # Aquí se usa match(rownames(pcs), batch_df$SAMPID) para garantizar que los 
  # nombres de las filas sean los mismos que los nombres de las muestras en la
  # columna SAMPID que tiene estas muestras. 
  # La isquemia y el RIN se conservan como variables continuas y el sexo, la
  # edad y el tipo de muerte se convierten a factores con as.factor()
  covariates = data.frame(
    Ischemia  = batch_df$SMTSISCH[match(rownames(pcs), batch_df$SAMPID)],
    RIN       = batch_df$SMRIN[match(rownames(pcs), batch_df$SAMPID)],
    Sex       = as.factor(batch_df$SEX[match(rownames(pcs), batch_df$SAMPID)]),
    Age       = as.factor(batch_df$AGE[match(rownames(pcs), batch_df$SAMPID)]),
    Hardy     = as.factor(batch_df$DTHHRDY[match(rownames(pcs), batch_df$SAMPID)])
  )
  
  # Se inicia la matriz para almacenar los valores de R2
  
  # matrix(NA, nrow = 5, ncol = 5): Reserva un espacio en memoria de 5 x 5 
  # relleno temporalmente con valores NA.Y dimnames asigna nombres semánticos
  # a la matriz. Las filas tienen los nombres de las 5 covariables y las 
  # columnas tienen el nombre los componentes (PC1...PC5)
  r2_mat = matrix(NA,
                  nrow = ncol(covariates),
                  ncol = n_pcs,
                  dimnames = list(colnames(covariates), colnames(pcs)))
  
  # Se ajusta el modelo lineal para cada covariable - PC 
  
  # Doble bucle for: Realiza una evaluación exhaustiva de todas las 
  # combinaciones posibles (5 x 5 = 25 modelos lineales independientes).
  for (i in seq_len(ncol(covariates))) {
    for (j in seq_len(n_pcs)) {
      # trait = covariates[[i]] / pc_val = pcs[, j]: Extrae el vector de la 
      # covariable i (variable independiente X) y el vector de coordenadas 
      # del componente j (variable dependiente Y).
      trait = covariates[[i]]
      pc_val = pcs[, j]
      
      # lm() calcula automáticamente la regresión simpre (continuas) o ANOVA
      # (factores)
      
      # fit = lm(pc_val ~ trait): Ajusta el modelo lineal general, Si trait es 
      # numérico, realiza una regresión lineal simple. Si trait es un factor, R 
      # aplica internamente codificación dummy y realiza un análisis de varianza
      # (ANOVA unidireccional), evaluando si las medias de los scores del PC 
      # difieren significativamente entre categorías.
      fit = lm(pc_val ~ trait)
      # summary(fit)$r.squared: Extrae el coeficiente de determinación R^2, el 
      # cual representa la proporción de la variabilidad del componente 
      # principal que es explicada directamente por esa covariable.
      # r2_mat[i, j] = ...: Almacena el valor numérico en su celda 
      # correspondiente dentro de la matriz final.
      r2_mat[i, j] = summary(fit)$r.squared
    }
  }
  
  # Se vizualiza el mapa de calor de correlaciones
  library(pheatmap)
  
  pheatmap(r2_mat,
           display_numbers = matrix(sprintf("%.2f", r2_mat), nrow = nrow(r2_mat)),
           fontsize_number = 10,
           color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#DE2D26", "#A50F15"))(50),
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           main = "Covariate - PC Association (R²) - Liver",
           filename = "Gráficos/Hígado/Después de ajuste/Heatmap_R2_pheatmap_higado.png", # Guarda directamente
           width = 7,
           height = 5.5)
}

###------------------------------Intestino--------------------------------------
## PCA plot
if(F)
{
  library(factoextra)
  pca_adjust = prcomp(t(dat_adjust), scale=TRUE)
  p1 = fviz_eig(pca_adjust, addlabels = TRUE, main = "Scree Plot - Intestine") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p1)
  
  
  xlab <- paste("PC1","(",round((summary(pca_adjust))$importance[2,1]*100,1),"%)",sep="")
  ylab <- paste("PC2","(",round((summary(pca_adjust))$importance[2,2]*100,1),"%)",sep="")
  
  # Gráfico PCA de isquemia
  SMTSISCH = batch_df$discrete_SMTSISCH
  pca1 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = SMTSISCH)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Ischemic Time (SMTSISCH)", color = "Ischemic time (min)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca1)
  
  # Gráfico PCA de RIN
  RIN = batch_df$discrete_RIN
  pca2 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = RIN)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - RNA Integrity Number (SMRIN)", color = "RIN Range") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca2)
  
  # Gráfico PCA de sexo
  sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female"))
  pca3 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = sex)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Donor Sex", color = "Sex") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca3)
  
  # Gráfico PCA de edad
  age = as.factor(batch_df$AGE)
  pca4 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = age)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Age", color = "Age Range (years)") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca4)
  
  # Gráfico PCA de escala de Hardy
  DTHHRDY = as.factor(batch_df$DTHHRDY)
  pca5 = ggplot(as.data.frame(pca_adjust$x), aes(x = PC1, y = PC2, color = DTHHRDY)) + 
    geom_point() + stat_ellipse() + xlab(xlab) + ylab(ylab) +
    labs(title = "PCA - Hardy Scale (DTHHRDY)", color = "Scale") +
    # theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(pca5)
  
  # Guardar los gráficos
  
  # Scree Plot
  ggsave("Gráficos/Intestino/Después de ajuste/ScreePlot_intestino_despues.png",
         plot = p1, width = 7, height = 4, dpi = 600)
  
  # PCA plot of SMTSISCH
  ggsave("Gráficos/Intestino/Después de ajuste/PCA_intestino_isquemia_despues.png",
         plot = pca1, width = 7, height = 4, dpi = 600)
  
  # PCA plot of RIN
  ggsave("Gráficos/Intestino/Después de ajuste/PCA_intestino_RIN_despues.png", 
         plot = pca2, width = 7, height = 4, dpi = 600)
  
  # PCA plot of gender
  ggsave("Gráficos/Intestino/Después de ajuste/PCA_intestino_sexo_despues.png", 
         plot = pca3, width = 7, height = 4, dpi = 600)
  
  # PCA plot of age
  ggsave("Gráficos/Intestino/Después de ajuste/PCA_intestino_edad_despues.png", 
         plot = pca4, width = 7, height = 4, dpi = 600)
  
  # PCA plot of DTHHRDY
  ggsave("Gráficos/Intestino/Después de ajuste/PCA_intestino_hardy_despues.png", 
         plot = pca5, width = 7, height = 4, dpi = 600)
}

## boxplot
if(F)
{
  library(reshape2)
  library(ggplot2)
  dat_adjust[1:3, 1:3]
  dim(dat_adjust) 
  
  dat_adjust_m = data.frame(gene_id = rownames(dat_adjust), dat[, 1:ncol(dat_adjust)])
  dim(dat_adjust_m)
  dat_adjust_m[1:3, 1:3]
  dat_adjust_L = melt(dat_adjust_m, id = "gene_id")
  colnames(dat_adjust_L)[2:3] = c("sample", "exprs")
  dim(dat_adjust_L)
  dat_adjust_L[1:4, ]
  dat_adjust_L$sample = gsub(".", "-", dat_adjust_L$sample, fixed = TRUE)  
  dat_adjust_L[1:4, ]
  
  
  dat_adjust_L$SUBJID = batch_df$SUBJID[match(dat_adjust_L$sample, batch_df$SAMPID)]  
  dat_adjust_L$SMTSISCH = as.factor(batch_df$discrete_SMTSISCH[match(dat_adjust_L$sample, batch_df$SAMPID)])  
  dat_adjust_L[1:5, ] 
  
  boxplot = ggplot(data = dat_adjust_L, aes(x = SUBJID, y = exprs)) +
    geom_boxplot(fill = "#5D9CEC",
                 color = "gray20",
                 width = 0.6,
                 outlier.shape = NA,
                 linewidth = 0.3) +
    coord_cartesian(ylim = c(0, 16)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.5),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(title = "Intestine - Expression Distribution by Sample",
         x = "Donor (SUBJID)",
         y = "log2(TPM +1)")
  
  ggsave("Gráficos/Intestino/Después de ajuste/boxplot_intestino_después.png", 
         plot = boxplot, width = 18, height = 6, dpi = 600)
}

## heatmap
if(F)
{
  library(pheatmap)
  # Se hace una normalización por Z-score por gen, haciendo centrado y escalado
  # entre muestras. scale(...) calcula la media y desviación estándar de cada 
  # gen y estandariza los valores a puntuación Z:
  select_dat = t(scale(t(dat_adjust)))
  dim(select_dat)
  select_dat[1:4,1:4]
  
  # Se construye una nueva tabla con la edad, el sexo y el tipo de muerte
  ac = data.frame(
    Age = as.factor(batch_df$AGE),
    Sex = factor(batch_df$SEX, levels = c(1, 2), labels = c("Male", "Female")),
    `Hardy scale`= as.factor(batch_df$DTHHRDY),
    check.names = FALSE
  )
  
  ac[1:3, ]
  dim(ac)
  
  # Se agregan los códigos de las muestras de la columna SAMPID como nombres de 
  # fila de nueva tabla
  rownames(ac) = batch_df$SAMPID
  ac[1:3, ]
  
  # Se comprueba que cada columa esté reconocida como factor
  lapply(ac, function(x){ class(x)})
  
  # Se genera un Heatmap con clustering jerárquico de muestras
  pheatmap(
    mat = select_dat,
    cluster_rows = FALSE, # No agrupar genes para ahorrar memoria
    cluster_cols = TRUE, # Agrupar muestras para evaluar similitud
    show_rownames = FALSE, # Ocultar los nombres de los genes
    show_colnames = FALSE, # Ocultar nombres de muestras
    annotation_col = ac, # Barra de metadatos clínicos, superior
    annotation_legend = TRUE,
    fontsize = 10,
    main = "Sample and metadata alignment (Post-adjust)",
    filename = "Gráficos/Intestino/Después de ajuste/heatmap_intestin_postajuste.png",
    width = 10,
    height = 8
  )
}

## Dendograma de agrupamiento jerarquíco
if(F)
{
  # sampleTree es el objeto, se usa hclust(), t(dat) transpone la matriz, dist()
  # calcula la matriz de distancias euclidianas entre todos los pares de
  # muestras en funciones de sus niveles de expresión génica. Finalmente, 
  # hclust() hace el agrupamiento jerárquico mediante el método estándar.
  sampleTree = hclust(dist(t(dat_adjust)), method = "average")
  
  # Guardar el gráfico
  png("Gráficos/Intestino/Después de ajuste/Sample_clustering_dendrogram_Intestine_despues.png", 
      width = 21, 
      height = 6, 
      units = "in", 
      res = 600)
  
  # Ajusta los márgenes exteriores de la figura (bottom, left, top, right)
  par(mar = c(5, 5, 3, 1))
  
  plot(sampleTree, 
       main = "Sample clustering (Intestine)", 
       sub = "", 
       xlab = "",
       cex = 0.35, # Reduce el tamaño de los nombres de muestras
       cex.lab = 1.2, 
       cex.axis = 1.0, 
       cex.main = 1.4)
  dev.off()
}

## Correlación de variables con los componentes principales
if(F)
{
  # Se calculará el coeficiente de determinación (R^2) que es una métrica que 
  # cuantifica la proporción de la varianza total de una variable dependiente
  # que es explicada por una y más variables independientes a través de un
  # modelo de regresión.
  
  # Número de componentes principales a incluir en el análisis 
  n_pcs = 5
  # pca$x: Es la matriz de scores o proyecciones generada por prcomp(). Cada 
  # fila representa una muestra biológica y cada columna un PC. Filtra solo las
  # primeras 5 columnas conservando todas las muestras.
  pcs = pca_adjust$x[, 1:n_pcs]
  
  # Se seleccionan y se preparan las covariables de interés asegurando el orden
  # de las muestras
  
  # Aquí se usa match(rownames(pcs), batch_df$SAMPID) para garantizar que los 
  # nombres de las filas sean los mismos que los nombres de las muestras en la
  # columna SAMPID que tiene estas muestras. 
  # La isquemia y el RIN se conservan como variables continuas y el sexo, la
  # edad y el tipo de muerte se convierten a factores con as.factor()
  covariates = data.frame(
    Ischemia  = batch_df$SMTSISCH[match(rownames(pcs), batch_df$SAMPID)],
    RIN       = batch_df$SMRIN[match(rownames(pcs), batch_df$SAMPID)],
    Sex       = as.factor(batch_df$SEX[match(rownames(pcs), batch_df$SAMPID)]),
    Age       = as.factor(batch_df$AGE[match(rownames(pcs), batch_df$SAMPID)]),
    Hardy     = as.factor(batch_df$DTHHRDY[match(rownames(pcs), batch_df$SAMPID)])
  )
  
  # Se inicia la matriz para almacenar los valores de R2
  
  # matrix(NA, nrow = 5, ncol = 5): Reserva un espacio en memoria de 5 x 5 
  # relleno temporalmente con valores NA.Y dimnames asigna nombres semánticos
  # a la matriz. Las filas tienen los nombres de las 5 covariables y las 
  # columnas tienen el nombre los componentes (PC1...PC5)
  r2_mat = matrix(NA,
                  nrow = ncol(covariates),
                  ncol = n_pcs,
                  dimnames = list(colnames(covariates), colnames(pcs)))
  
  # Se ajusta el modelo lineal para cada covariable - PC 
  
  # Doble bucle for: Realiza una evaluación exhaustiva de todas las 
  # combinaciones posibles (5 x 5 = 25 modelos lineales independientes).
  for (i in seq_len(ncol(covariates))) {
    for (j in seq_len(n_pcs)) {
      # trait = covariates[[i]] / pc_val = pcs[, j]: Extrae el vector de la 
      # covariable i (variable independiente X) y el vector de coordenadas 
      # del componente j (variable dependiente Y).
      trait = covariates[[i]]
      pc_val = pcs[, j]
      
      # lm() calcula automáticamente la regresión simpre (continuas) o ANOVA
      # (factores)
      
      # fit = lm(pc_val ~ trait): Ajusta el modelo lineal general, Si trait es 
      # numérico, realiza una regresión lineal simple. Si trait es un factor, R 
      # aplica internamente codificación dummy y realiza un análisis de varianza
      # (ANOVA unidireccional), evaluando si las medias de los scores del PC 
      # difieren significativamente entre categorías.
      fit = lm(pc_val ~ trait)
      # summary(fit)$r.squared: Extrae el coeficiente de determinación R^2, el 
      # cual representa la proporción de la variabilidad del componente 
      # principal que es explicada directamente por esa covariable.
      # r2_mat[i, j] = ...: Almacena el valor numérico en su celda 
      # correspondiente dentro de la matriz final.
      r2_mat[i, j] = summary(fit)$r.squared
    }
  }
  
  # Se vizualiza el mapa de calor de correlaciones
  library(pheatmap)
    
  pheatmap(r2_mat,
           display_numbers = matrix(sprintf("%.2f", r2_mat), nrow = nrow(r2_mat)),
            fontsize_number = 10,
            color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#DE2D26", "#A50F15"))(50),
            cluster_rows = FALSE,
            cluster_cols = FALSE,
            main = "Covariate - PC Association (R²) - Small Intestine",
            filename = "Gráficos/Intestino/Después de ajuste/Heatmap_R2_pheatmap_intestino.png", # Guarda directamente
            width = 7,
            height = 5.5)
}

