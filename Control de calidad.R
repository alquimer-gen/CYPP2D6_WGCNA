# ==============================================================================
#                           Control de calidad
# ==============================================================================

# ----------------------Formación de bases de datos-----------------------------

# Se tienen los siguientes archivos:
# GTEx_Analysis_v11_Annotations_SampleAttributesDD.xlsx que describe las
# columnas del archivo GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt.

# GTEx_Analysis_v11_Annotations_SubjectPhenotypesDD.xlsx que describe todas las 
# columnas de datos de fenotipo, sin embargo en el archivo 
# GTEx_Analysis_v11_Annotations_SubjectPhenotypesDD.xlsx solo hay 4 disponibles.

library(tidyverse)
library(data.table)

# Se establece el directorio de trabajo.
getwd()
setwd("C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2")

# A partir de la base GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt se
# debe crear la base SampleCon que debe contener 1 columna de ID (SAMPID), y 5 columnas
# de información que las muestras que debe incluir:

# STMS - Tipo de tejido de donde se tomó la muestra.
# STMSD - Tipo de tejido más detallado de donde se obtuvo la muestra.
# SMTSISCH - Tiempo de isquemia de cada muestra.
# SMRIN - Número de integridad de RNA (RIN)
# SMNABTCH - ID del batch de aislamiendo de ácidos nucleicos

# Realmente no se menciona cuáles fueron los datos extraidos pero se trabajaran
# con estos 5.

# Primero se carga la base de datos *SampleAttributesDS:

confounder_completo <- read.delim(
  "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt",
  stringsAsFactors = FALSE
)

# Se revisan los nombres de las columnas y que los datos se hayan importado

dim(confounder_completo)
colnames(confounder_completo)
head(confounder_completo, 3)

# Se ve que en la columna SMTSISCH hay NAs, se revisa cuántos hay en total

table(is.na(confounder_completo$SMTSISCH))

# FALSE  TRUE 
# 46266  1965
# Solo hay 1965 NAs (TRUE)

# Se crea un vector para seleccionar solo las columnas de interés
colum_interest <- c("SAMPID", "SMTS", "SMTSD", "SMTSISCH", "SMRIN", "SMNABTCH")

# Se comprueba que todas las columnas están en la base
colum_interest %in% colnames(confounder_completo) # TRUE en todas

# Se crea la base solo con las columnas deseadas
SampleCon <- confounder_completo[,colum_interest]

# Se inspecciona
dim(SampleCon) #48231     6(columnas)
head(SampleCon) # Muestra las primeras 6 filas con los nombres de las columnas.

# Se guarda
write.csv(SampleCon, "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/Confounder.csv")

# Se cargan las bases de datos de expresión de hígado y de intestino delgado

# Se usará fread() ya hace automáticamente la descompresión .gz. Se salta 2
# líneas antes de iniciar con los datos

library(data.table)

exp_liver <- fread(
  "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/gene_tpm_v11_liver.gct.gz",
  skip = 2,
  data.table = FALSE # Devuelve data.frame estándar, más manipulable
)

exp_intestine <- fread(
  "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/gene_tpm_v11_small_intestine_terminal_ileum.gct.gz",
  skip = 2,
  data.table = FALSE
)


# ----------------------------Lectura de datos----------------------------------
SamplePheo = read.delim(
  "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver_Intestine v2/Bases de datos/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt", 
  header = TRUE,
  stringsAsFactors = FALSE)
dim(SamplePheo) 
## 981 samples
## 1 columna de ID de donador
## 3 columnas de fenotipo 
SamplePheo[1:3, ]

# Se extraen las muestras presentes en las matrices de expresión, se omiten las 
# columnas 1 y 2 (Name y Description)

samples_liver_exp = colnames(exp_liver)[-(1:2)]
samples_intestine_exp = colnames(exp_intestine)[-(1:2)]

# ---------------------Extraer muestras con RIN >= 6----------------------------
table(SampleCon$SMTS) 
## 598 muestras de hígado
## 432 muestras de intestino delgado

# Se filtran los metadatos para conservar solo las muestras de cada tejido con
# expresión

# Se crea LiverCon que contiene todas las filas de SampleCon que coinciden en la
# columna SAMPID dentro del vecto samples_liver_exp y se deja el espacio después
# de la coma para seleccionar todas las columnas.

LiverCon = SampleCon[SampleCon$SAMPID %in% samples_liver_exp, ]
dim(LiverCon)
# 262 muestras   6 columnas, 1 de SAMPID y el resto de Variables, se pasó de 598
# muestras a solo 262.

SmallIntestineCon = SampleCon[SampleCon$SAMPID %in% samples_intestine_exp, ]
dim(SmallIntestineCon)
# 207 muestas 6 columnas. Se pasó de 432 a solo 207.

# Luego se extraen las muestras con RIN >= 6

# Se usa subset porque los datos de LiverCon que no cumplen con la condición de
# SMRIN >= 6 y son NA los cuenta como FALSE y los elimina, ya que si no se hace
# así se generan columnas con NAs

LiverCon = subset(LiverCon, SMRIN >= 6)
dim(LiverCon)
# 214 muestras  6 columnas

SmallIntestineCon = subset(SmallIntestineCon, SMRIN >= 6)
dim(SmallIntestineCon)
# 195 muestras 6 columnas

library(stringr)
# Se genera el identificador del donante, SUBJID

# Se genera la columna SUBJID dentro de LiverCon sapply itera cada elemento del
# vector de texto LiverCon$SAMPID y aplica la función ida cada muestra. Duvuelve
# el resultado en un vector simple del mismo tamaño.

# str_split() divide la cadena de texto por el caracter indicado (-), luego 
# unlist() convierte la lista generada por str_split en un vector tipo c() con 
# cada parte como un elemento de la cadena, luego la usar [1:2] se seleccionan
# los dos primeros elementos dentro del vector c() y paste(..., collapse = "-")
# vuelve a unir esos elementos en uno solo usando el guión, pasando de 
# GTEX-111FC-1226-SM-HAV27 a GTEX-111FC.

LiverCon$SUBJID = sapply(LiverCon$SAMPID, function(id) {
  paste(unlist(str_split(id, "-"))[1:2], collapse = "-")
})
dim(LiverCon)
# 214   7

SmallIntestineCon$SUBJID = sapply(SmallIntestineCon$SAMPID, function(id) {
  paste(unlist(str_split(id, "-"))[1:2], collapse = "-")
})
dim(SmallIntestineCon)
# 195 7 

# Se integran ambas bases de datos tanto clínica como fenotipo

# Se usa merge() para combinar datos mediante dos o más columnas comunes en 
# tablas. En este caso mediante SUBJID. Merge tiene una función por defecto
# tipo inner_join donde solo combina las filas que aparecen en ambas columnas, 
# si falta alguna no se toma en cuenta. 
# En este caso busca la fila de LiverCon dentro de SamplePheo por el valor de 
# SUBJID y si la encuentra copia todas las columna de ambas bases.

Liver_conf_pheno = merge(LiverCon, SamplePheo, by = "SUBJID")
dim(Liver_conf_pheno)
# 214 10
head(Liver_conf_pheno)

SmallIntestine_conf_pheno = merge(SmallIntestineCon, SamplePheo, by = "SUBJID")
dim(SmallIntestine_conf_pheno)
# 195 10
head(SmallIntestine_conf_pheno)

# Se filtran las muestras dentro de exp_liver/intestine que pasaron los filtros
# Se conservan las columnas de genes 1 y 2 más las muestras que pasaron el RIN

exp_liver = exp_liver[, c(colnames(exp_liver)[1:2], Liver_conf_pheno$SAMPID)]
dim(exp_liver)
# 74628   216 columnas, 2 de genes y el resto de las muestras
colnames(exp_liver)
exp_intestine = exp_intestine[, c(colnames(exp_intestine)[1:2], SmallIntestine_conf_pheno$SAMPID)]
dim(exp_intestine)
# 74628   197 columnas, 2 de genes y el resto de las muestras
colnames(exp_intestine)

# Se confirma que las muestras sean idénticas en las bases, debe dar TRUE
identical(colnames(exp_liver)[-(1:2)], Liver_conf_pheno$SAMPID) #TRUE
identical(colnames(exp_intestine)[-(1:2)], SmallIntestine_conf_pheno$SAMPID) #TRUE

#------Gráfico de densidad de RIN y valor de SMSTISCH y RIN discretos-----------
library(ggplot2)

## Muestras de hígado
# fivenum() calcula el resumen de cinco números de Tukey (Tukey's five-number 
# summary) para un vector numérico. Devuelve en orden:
# 1-mínimo, 2-primer cuartil, 3-mediana, 4-tercer cuartil y 5-Máximo 

fivenum(Liver_conf_pheno$SMTSISCH)
# rango 45.0 - 1468.0
fivenum(Liver_conf_pheno$SMRIN) 
# rango 6-9.8

# Para exportar y guardar un gráfico con ggsave se debe asignar a un objeto, 
# por eso se hace diferente del código inicial.

# Se asigna la base de datos y luego con aes() se asigna SMRIN como la variable
# continua en el eje x.
density_plot_rin = ggplot(Liver_conf_pheno, aes(x = SMRIN)) +
  # geom_density() calcula y traza la desidad de kernel, generando una curva de 
  # distribución suavizada continua.
  geom_density(color = "black", # Define color de la línea del borde
               fill = "gray", # Rellena el área bajo la curva
               alpha = 0.7) + # Ajusta la opacidad del relleno al 70%
    theme_classic() + # Aplica el tema clásico limpio
  # Modifica las etiquetas del texto  
  labs(title = "Liver Samples RIN distribution", # Título superior principal
         x = "RNA Integrity Number (SMRIN)", # Etiqueta eje horizotal
         y = "Density") + # Etiqueta eje vertical
  # Modifica la propiedad visual del título
  theme(plot.title = element_text(hjust = 0.5)) # Centra horizontalmente el
# texto en el centro.

# El gráfico representa la distribución de probabilidad continua de una variable
# numérica calculada mediante estimación de densidad tipo kernel (Kernel Density 
# Estimation, KDE).
# En el eje y Densidad de probabilidad relativa en cada punto del eje X. No 
# indica el número exacto de muestras, sino la probabilidad relativa de observar
# muestras alrededor de ese valor. El área total bajo la curva siempre es igual 
# a 1.

print(density_plot_rin)

ggsave("Gráficos/Liver_RIN_density.png", # Ruta relativa y nombre del archivo
       plot = density_plot_rin, # especifica el objeto
       width = 6, # Ancho de imagen (pulgadas)
       height = 4, # altura de imagen (pulgadas)
       dpi = 600) # Resolución 600 puntos por pulgada

# Esta parte se hace parar transformar las variables numéricas SMTSISCH y SMRIN
# en variables categóricas discretas y ordenadas (en rangos).
# Sirve para colorear y trazar elipses en gráficos de dispersión, por ejemplo, 
# En los PCA que se hacen más adelante. Ayuda a la detección visual de efectos 
# técnicos. 

# Se usa seq() para crear una secuencia separada por el número que se indique, 
# en el rango dado. El rango se elige a partir del paso previo cuando se 
# calculó fivenumber() para cada variable continua.
break1 = seq(0, 1500, by = 300)
# Se crea un vector para eriquetar los rangos que se crearon anteriormente.
labels1 = c("1-300", "301-600", "601-900", "901-1200", "1201-1500")
# Divide un vector continuo en intervarlos de corte según los puntos definidos,
# en este caso en break1. Divide las filas de SMTSISCH en los vectores de 
# break1.
discrete_SMTSISCH = cut(Liver_conf_pheno$SMTSISCH, breaks = break1,
                        # Se asignan los nombres a cada categoría dados por 
                        # labels1, right define la apertura de los intervalos,
                        # son cerrados por la izquierda y abiertos por la 
                        # derecha.
                        labels = labels1, right = F, 
                        # ordered_result genera un factor ordinal para 
                        # determinar una jerarquía en los intervalos.
                        # include.lowest fuerza a que el valor más bajo se
                        # incluya en el intervalo más pequeño.
                        ordered_result = T, include.lowest=T)  
table(discrete_SMTSISCH)

# 1-300   301-600   601-900  901-1200 1201-1500 
# 65        43        45        39        22 

# El factor creado se guarda como una columna en la base
Liver_conf_pheno$discrete_SMTSISCH = discrete_SMTSISCH
Liver_conf_pheno[1:3, ]

# Se aplica el procedimiento anterior a RIN
break2 = seq(6, 10, by = 1)
labels2 = c("6-7", "7-8", "8-9", "9-10")
discrete_RIN = cut(Liver_conf_pheno$SMRIN, breaks = break2,    
                   labels = labels2, right = F,             
                   ordered_result = T, include.lowest=T)  
table(discrete_RIN)

# 6-7  7-8  8-9   9-10 
# 127   48   28   11

Liver_conf_pheno$discrete_RIN = discrete_RIN
Liver_conf_pheno[1:3, ]

## Muestras de intestino delgado
fivenum(SmallIntestine_conf_pheno$SMTSISCH) 
# rango 84.0-1682.0
fivenum(SmallIntestine_conf_pheno$SMRIN) 
# rango 6-9.7

density_plot_rin = ggplot(SmallIntestine_conf_pheno, aes(x = SMRIN)) +
  geom_density(color = "black", fill = "gray", alpha = 0.7) +
  theme_classic() +
  labs(title = "Small Intestine Samples RIN distribution",
       x = "RNA Integrity Number (SMRIN)",
       y = "Density") +
  theme(plot.title = element_text(hjust = 0.5))

print(density_plot_rin)

ggsave("Gráficos/Intestine_RIN_density.png",
       plot = density_plot_rin,
       width = 6,
       height = 4,
       dpi = 600)

break1 = seq(0, 1800, by = 300)
labels1 = c("1-300", "301-600", "601-900", "901-1200", "1201-1500", "1501-1800")
discrete_SMTSISCH = cut(SmallIntestine_conf_pheno$SMTSISCH, breaks = break1,    
                        labels = labels1, right = F,             
                        ordered_result = T, include.lowest=T) 
table(discrete_SMTSISCH)
# 1-300   301-600   601-900  901-1200 1201-1500 
# 65        43        45        39        22 

SmallIntestine_conf_pheno$discrete_SMTSISCH = discrete_SMTSISCH
SmallIntestine_conf_pheno[1:3, ]

break2 = seq(6, 10, by = 1)
labels2 = c("6-7", "7-8", "8-9", "9-10")
discrete_RIN = cut(SmallIntestine_conf_pheno$SMRIN, breaks = break2,    
                   labels = labels2, right = F,             
                   ordered_result = T, include.lowest=T)
table(discrete_RIN)
# 6-7  7-8  8-9 9-10 
# 56   85   53    1

SmallIntestine_conf_pheno$discrete_RIN = discrete_RIN
SmallIntestine_conf_pheno[1:3, ]

# Se guardan las bases de datos

# saveRDS(SmallIntestine_conf_pheno, "Bases de datos/SmallIntestineAnn.rds")
# write.csv(SmallIntestine_conf_pheno, "Bases de datos/SmallIntestineAnn.csv", row.names = F)

### NOTA
## Al momento de preprocesar los datos de hígado, se eliminó una muestra, la 
## o5YT y la base de datos resultante se guargó como Liver_conf_pheno_filtered
#saveRDS(Liver_conf_pheno_filtered,  "Bases de datos/LiverAnn.rds")
#write.csv(Liver_conf_pheno_filtered,  "Bases de datos/LiverAnn.csv", row.names = F)


#-------------------------Media y SD de la edad---------------------------------
calcular_edad_agrupada = function(df, age_col = "AGE", tipo_marca = "discreta") {
  # 1. Extraer frecuencias por rango
  tabla_freq = table(df[[age_col]])
  rangos     = names(tabla_freq)
  fi         = as.numeric(tabla_freq)
  N          = sum(fi)
  
  # 2. Definir marcas de clase (xi)
  if (tipo_marca == "discreta") {
    # Punto medio con edades enteras: (20 + 29) / 2 = 24.5
    marcas_ref = c("20-29" = 24.5, "30-39" = 34.5, "40-49" = 44.5, 
                   "50-59" = 54.5, "60-69" = 64.5, "70-79" = 74.5)
  } else {
    # Intervalo continuo [20, 30): (20 + 30) / 2 = 25.0
    marcas_ref = c("20-29" = 25.0, "30-39" = 35.0, "40-49" = 45.0, 
                   "50-59" = 55.0, "60-69" = 65.0, "70-79" = 75.0)
  }
  
  xi = marcas_ref[rangos]
  
  # Validación de rangos no contemplados
  if(any(is.na(xi))) {
    stop("Existen rangos de edad en los datos que no coinciden con las marcas de clase definidas.")
  }
  
  # 3. Cálculo de la Media agrupada
  media = sum(fi * xi) / N
  
  # 4. Cálculo de la Varianza y Desviación Estándar muestral (N - 1)
  varianza = sum(fi * (xi - media)^2) / (N - 1)
  desv_est = sqrt(varianza)
  
  # 5. Generar tabla de desglose
  desglose = data.frame(
    Rango_Edad = rangos,
    Marca_Clase_xi = xi,
    Frecuencia_fi = fi,
    Porcentaje = round((fi / N) * 100, 2),
    fi_por_xi = fi * xi,
    fi_por_diff2 = fi * (xi - media)^2,
    stringsAsFactors = FALSE
  )
  
  # 6. Salida consolidada
  resumen = list(
    N               = N,
    Media           = round(media, 2),
    Desv_Estandar   = round(desv_est, 2),
    Texto_Tabla1    = paste0(round(media, 1), " ± ", round(desv_est, 1)),
    Tabla_Desglose  = desglose
  )
  
  return(resumen)
}

# Para hígado
res_higado = calcular_edad_agrupada(LiverAnn, age_col = "AGE")
cat("Edad (Media +/- SD)", res_higado$Texto_Tabla1, "\n\n")
# Edad (Media +/- SD) 54.7 ± 10.8

# Para intestino
res_intestino = calcular_edad_agrupada(SmallIntestineAnn, age_col = "AGE")
cat("Edad (Media +/- SD)", res_intestino$Texto_Tabla1, "\n\n")
# Edad (Media +/- SD) 46.9 ± 13.7



#---------------Lectura de los datos de expresión génica------------------------
# Los datos se seleccionaron a partir de la matriz de expresión, por lo que
# estos pasos no se realizan como tal, solo haré la comprobación de la suma de
# TPM para cada matriz y convertiré la primera columna para convertirla en
# nombre de fila.

## Muestras de hígado

# Se crea la matriz de hígado en la que se seleccionan las columnas de los datos
# de expresión usando como referencia la columna de SAMPID de la base
# Liver_conf_pheno en la que están las muestras seleccionadas con el ID completo
Liver_tpm = as.data.frame(exp_liver[, Liver_conf_pheno$SAMPID])
# Luego se le asigna como nombre de fila la columna Name de base de datos de ex-
# presión para que queden asentados los nombres del gen.
rownames(Liver_tpm) = exp_liver$Name

# Se verifica que estén alineadas correctamente se comparan los nombres de las 
# columbas de la matriz de expresión con los nombres de las filas de la columna
# SAMPID de la base Liver_conf_pheno que tiene todas las muestras seleccionadas
# se usa == para que la prueba de coincidencia sea exacta. Debe ser TRUE por
# cada muestra, hay 214 muestras.
table(colnames(Liver_tpm) == Liver_conf_pheno$SAMPID) # TRUE 214
dim(Liver_tpm) # 74628   214
# Se comprueba la suma de TPM de cada gen en la matriz
tpm_sum = apply(Liver_tpm, 1, sum)
head(tpm_sum)
summary(tpm_sum)
# Min.       1st Qu.    Median      Mean       3rd Qu.      Max. 
# 0.000e+00  4.000e-01  4.000e+00   2.868e+03  7.860e+01    1.210e+07
table(tpm_sum == 0)
# FALSE  TRUE 
# 67725  6903

# Distribución visual

png("Gráficos/Suma de TPM en hígado antes de filtrado.png", 
    width = 6, 
    height = 4, 
    units = "in", 
    res = 600)

hist(log10(tpm_sum + 1), 
     main = "TPM sum distribution by gene in liver", 
     xlab = "log10(sum TPM + 1)", 
     col = "gray",
     border = "white")
dev.off()

## Muestras de intestino
Intestine_tpm = as.data.frame(exp_intestine[, SmallIntestine_conf_pheno$SAMPID])
rownames(Intestine_tpm) = exp_intestine$Name
table(colnames(Intestine_tpm) == SmallIntestine_conf_pheno$SAMPID) # TRUE 195
dim(Intestine_tpm) # 74628   195


tpm_sum = apply(Intestine_tpm, 1, sum)
head(tpm_sum)
summary(tpm_sum)
# Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
# 0.0       0.9      10.7    2613.0     202.5 8562876.6
table(tpm_sum == 0)
# FALSE  TRUE 
# 69072  5556

# Distribución visual
png("Gráficos/Suma de TPM en intestino antes de filtrado.png", 
    width = 6, 
    height = 4, 
    units = "in", 
    res = 600)

hist(log10(tpm_sum + 1), 
     main = "TPM sum distribution by gene in intestine", 
     xlab = "log10(sum TPM + 1)", 
     col = "gray",
     border = "white")
dev.off()

#---------------Cálculo de la expresión media de los genes----------------------
Livermean = apply(Liver_tpm, 1, mean) 
SmallIntestinemean = apply(Intestine_tpm, 1, mean)

quantile(Livermean)
#           0%          25%          50%          75%         100% 
# 0.000000e+00 1.866626e-03 1.867486e-02 3.671394e-01 5.654742e+04
quantile(SmallIntestinemean)
# 0%           25%           50%         75%          100% 
# 0.000000e+00 4.747719e-03 5.510113e-02 1.038523e+00 4.391219e+04
hist(SmallIntestinemean)
hist(Livermean)

# saveRDS(Intestine_tpm, "Bases de datos/Original_SmallIntestine_tpm.rds")
# saveRDS(Liver_tpm, "Bases de datos/Original_Liver_tpm.rds")
