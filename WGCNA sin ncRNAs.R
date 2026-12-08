#===============================================================================
#                    Preparación de las bases de expresión
#===============================================================================

## En esta sección se partirá de las bases de datos tratadas tanto de hígado
# como de intestino (Liver_adjust.rds y SmallIntestine_adjust.rds) para filtrar
# solo los genes codificantes de proteínas y hacer el WGCNA correspondiente 
# para cada uno.

# Se obtienen solo los genes codificantes

ENSEMBL_Description = read.table("Bases de datos/ENSEMBL_Description.txt", 
                                 header = T, 
                                 sep = "\t",
                                 quote = "",
                                 comment.char = "",
                                 stringsAsFactors = FALSE)

table(ENSEMBL_Description$gene_type)
# 20116 protein coding genes

protein_coding_gcv47 = ENSEMBL_Description$ENSEMBL_ID[ENSEMBL_Description$gene_type == "protein_coding"]
protein_coding_gcv47 = unique(na.omit(protein_coding_gcv47))
length(protein_coding_gcv47) # 20116

#-----------------------------------Hígado--------------------------------------

Liver_exprs = readRDS("Bases de datos/Liver_adjust.rds")
dim(Liver_exprs)
# 24745   213
Liver_exprs[1:3, 1:4]

# Se filtran las filas con genes codificantes
Liver_coding_exprs = Liver_exprs[rownames(Liver_exprs) %in% protein_coding_gcv47, ]
dim(Liver_coding_exprs)
# 15863 genes   213 muestras
Liver_coding_exprs[1:3, 1:4]

cyp2d6_id = ENSEMBL_Description$ENSEMBL_ID[ENSEMBL_Description$Name == "CYP2D6"]
cyp2d6_id # ENSG00000100197.23

saveRDS(Liver_coding_exprs, file = "Bases de datos/Liver_adjust_coding.rds")


#-----------------------Preparando paquetes y funciones------------------------

library(WGCNA)
library(reshape2)
library(stringr)

# The following setting is important, do not omit.
options(stringsAsFactors = FALSE)
# Allow multi-threading within WGCNA. This helps speed up certain calculations. 
# At present this call is necessary. 
# Any error here may be ignored but you may want to update WGCNA if you see one. 
# Caution: skip this line if you run RStudio or other third-party R environments. 
# See note above.
enableWGCNAThreads()

#------------------------------Tomar soft threshold-----------------------------

Liver_coding_exprs <- readRDS("Bases de datos/Liver_adjust_coding.rds")
dim(Liver_coding_exprs) 
##   15863   genes, 213   muestras  (formato transcriptómico)
Liver_coding_exprs[1:3, 1:4]
Liver_coding_exprs = t(Liver_coding_exprs) # Formato WGCNA, muestras en filas

Liver_coding_exprs[1:3, 1:3]

LiverAnn <- readRDS("Bases de datos/LiverAnn.rds")
dim(LiverAnn)  
## 213 muestras 12 columnas

head(LiverAnn)

# Se comprueba que está CYP2D6
cyp2d6_id = grep("^ENSG00000100197", colnames(Liver_coding_exprs), value = TRUE)
cyp2d6_id # ENSG00000100197.23
which(colnames(Liver_coding_exprs) == cyp2d6_id) # 15220

if(F)
{
  ## bicor,unsigned
  # Choose a set of soft-thresholding powers
  powers = c(c(1:10), seq(from = 12, to=20, by=2))
  # Call the network topology analysis function
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  sft = pickSoftThreshold(Liver_coding_exprs, 
                          powerVector = powers, 
                          networkType = networkType,
                          corFnc = corType,  
                          corOptions = list(maxPOutliers = 0.1), 
                          verbose = 5, 
                          RsquaredCut = 0.8)
  saveRDS(sft, file = "WGCNA/Higado_codificantes/unsigned_bicor_sft.rds")
}

sft = readRDS("WGCNA/Higado_codificantes/unsigned_bicor_sft.rds")
sft$powerEstimate	# 5

# Plot the results:
png(filename = "WGCNA/Higado_codificantes/scale_free_topology_livercoding.png",
    width = 9,
    height = 9,
    units = "in",
    res = 600)

par(mfrow = c(1,2), mar = c(5, 5, 4, 2))
cex1 <- 0.9

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", 
     ylab = "Scale Free Topology Model Fit,signed R^2",
     type = "n",
     main = "Scale independence")

text(sft$fitIndices[,1], 
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers, 
     cex = cex1, 
     col = "red")

# this line corresponds to using an R^2 cut-off of h
abline(h = 0.80, col = "red", lty = 2) 
# Mean connectivity as a function of the soft-thresholding power

plot(sft$fitIndices[, 1], 
     sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", 
     ylab = "Mean Connectivity", 
     type = "n",
     main = "Mean connectivity")

text(sft$fitIndices[, 1], 
     sft$fitIndices[, 5], 
     labels = powers, 
     cex = cex1, 
     col = "red")

dev.off()

#-----------------------Construcción de red por bloques-------------------------

if(F)
{
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  power = 5 # Se coloca el valor elegido en el paso anterior
  # Revisar la carpeta donde se guardará
  getwd()
  setwd("WGCNA/Higado_codificantes")
  bwnet = blockwiseModules(Liver_coding_exprs, # La base de datos final 
                           # Se elige un tamaño que permite hacer el cálculo de
                           # todos los genes a la vez
                           maxBlockSize = 30000,
                           # Potencia de soft threshold
                           power = power, 
                           maxPOutliers = maxPOutliers,
                           networkType = networkType,
                           # Usa bicor que es más resistente a outliers
                           corType = corType,
                           # Calcula la TOM
                           TOMType = networkType,
                           # Tamaño mínimo del módulo
                           minModuleSize = 20,
                           # Umbral de fusión de módulos, se fusionan aquellos 
                           # con una r>= 0.9 o 1 - 0.1 = 0.9
                           mergeCutHeight = 0.1,
                           # Es el valor p para transferir genes entre módulos
                           # después de la partición inicial. El valor 0
                           # desactiva la reasignación y respeta la asignación
                           # del arbol jerárquico.
                           reassignThreshold = 0,
                           # Número de hilos usados en el cálculo
                           nThreads = 8,
                           # Controla la sensibilidad del algoritmo Dynamic
                           # Tree Cut, 4 es la máxima sensibilidad produciendo
                           # módulos más pequeños y compactos.
                           deepSplit = 4,
                           # Asigna etiquetas numéricas a los módulos, el 0
                           # es para los genes no coexpresados.
                           numericLabels = TRUE,
                           # Guarda la TOM directo a disco ahorrando RAM y 
                           # permitiendo exportar a Cytoscape.
                           saveTOMs = T,
                           saveTOMFileBase = "bicor_unsigned_TOM-blockwise",
                           verbose = 3)
  saveRDS(bwnet, file = "unsigned_bicor_bwnet.rds")
}

bwnet = readRDS("WGCNA/Higado_codificantes/unsigned_bicor_bwnet.rds")

moduleLabels = bwnet$colors

table(moduleLabels)

# Relabel blockwise modules
bwLabels = matchLabels(bwnet$colors, moduleLabels)

# Convert labels to colors for plotting
bwModuleColors = labels2colors(bwLabels)

table(bwModuleColors)

#-------------------------Correr después de WGCNA-------------------------------

# Extracción de módulos
get_CYP2D6_moduleinfo <- function(net, original_matrix)
{
  moduleLabels = net$colors
  gene_name = colnames(original_matrix)
  
  # Se hace búsqueda robusta por coincidencia de patrín sin la versió decimal
  CYP2D6_ind = grep("^ENSG00000100197", gene_name)
  
  # Validar que el gen existe en la red
  if(length(CYP2D6_ind) == 0) {
    stop("El gen no fue encontrado en la matriz de expresión")
  }
  
  CYP2D6_moduleID = moduleLabels[CYP2D6_ind]
  
  CYP2D6_module = labels2colors(CYP2D6_moduleID)
  
  # Conteo directo de genes asignados al módulo
  CYP2D6_moduleGene_num = sum(moduleLabels == CYP2D6_moduleID)
  
  CYP2D6 = data.frame(
    gene           = c("CYP2D6"),
    ind            = c(CYP2D6_ind),
    moduleID       = c(CYP2D6_moduleID),
    moduleColor    = c(CYP2D6_module),
    moduleGene_num = c(CYP2D6_moduleGene_num),
    stringsAsFactors = FALSE
  )
  
  return(CYP2D6)
}

## extract exp matrix of modules
get_CYP2D6_module_matrix <- function(original_matrix = Liver_coding_exprs, net = bwnet, 
                                     moduleinfo = CYP2D6)
{
  original_matrix = as.matrix(original_matrix)
  moduleLabels = net$colors
  module_exprs_list = list()
  for(i in 1:dim(moduleinfo)[1])
  {
    module_exprs_list[[i]] = original_matrix[, moduleLabels == moduleinfo$moduleID[i]];
    names(module_exprs_list)[i] = moduleinfo$gene[i];
  }
  
  return(module_exprs_list)
}

# Plot the dendrogram and the module colors underneath

CYP2D6 = get_CYP2D6_moduleinfo(net = bwnet, 
                               original_matrix = Liver_coding_exprs)

CYP2D6
#                      gene     ind   moduleID   moduleColor   moduleGene_num
# ENSG00000100197.23 CYP2D6   15220          4        yellow              994




#----------------------------------Visualización--------------------------------

if(F)
{
  png("WGCNA/Higado_codificantes/Liver_coding_yellow_dendogram.png",
      width = 6.5,
      height = 1.95,
      units = "in",
      res = 600,
      pointsize = 9)
  
  par(cex.main = 1.0, cex.lab = 0.85, cex.axis = 0.8)
  
  plotDendroAndColors(bwnet$dendrograms[[1]],
                      bwModuleColors[bwnet$blockGenes[[1]]],
                      "Module colors",
                      main = "Gene dendrogram and module colors of Liver tissue dataset",
                      dendroLabels = FALSE,
                      hang = 0.03,
                      addGuide = TRUE,
                      guideHang = 0.05,
                      cex.colorLabels = 0.8,
                      marAll = c(0.4, 4.2, 1.8, 0.04))
  
  dev.off()
  
  
  MEs = bwnet$MEs
  dim(MEs) # 213 muestras 107 módulos
  
  MEs_col = MEs
  colnames(MEs_col) = paste0("ME", 
                             labels2colors(as.numeric(str_replace_all(colnames(MEs),"ME","")))
  )
  MEs_col = orderMEs(MEs_col)
  
  # marDendro/marHeatmap 
  png("WGCNA/Higado_codificantes/eigengene_network_liver.png", width = 26, height = 9, units = "in", res = 600)
  
  plotEigengeneNetworks(MEs_col, 
                        "Eigengene adjacency heatmap of Liver tissue dataset", 
                        marDendro = c(3,4,2,4),
                        marHeatmap = c(3,8,2,6), 
                        plotDendrograms = T, 
                        xLabelsAngle = 90)
  dev.off()
  
  # Se selecciona el color del módulo donde está CYP2D6 y luego se seleccionan
  # todos los genes que corresponden a ese módulo
  CYP2D6_module       = CYP2D6$moduleColor[1]
  cyp2d6_genes_module = (bwModuleColors == CYP2D6_module)
  
  # Luego se extrae la sub matriz de expresión (muestras x genes) y el Eigengene
  matrix_module = Liver_coding_exprs[, cyp2d6_genes_module]
  ME = MEs_col[, paste("ME", CYP2D6_module, sep = "")]
  
  # Para guardar ambos paneles
  png("WGCNA/Higado_codificantes/perfil_expresion_yellow_higado.png",
      width = 10,
      height = 7,
      units = "in",
      res = 600)
  
  # Se configura el lienzo vertical alineado
  par(mfrow = c(2,1), mar = c(0, 4.1, 4, 2.05))
  
  plotMat(t(scale(matrix_module)), # En código original se usa Liver_coding_exprs y 
          # se grafican todos los genes, aquí se cambio solo a los genes del
          # módulo donde está CYP2D6.
          nrgcols = 30, 
          rlabels = F,
          rcols = CYP2D6_module,
          main = paste("Module", CYP2D6_module, "(CYP2D6) - Expression Profile"), 
          cex.main = 2)
  
  par(mar = c(2, 2.3, 0.5, 0.8))
  
  barplot(ME, 
          col = CYP2D6_module,
          main = "", cex.main = 2,
          ylab = "Eigengene expression", 
          xlab = "Samples")
  dev.off()
  
}

#---------------------------Calcular kME de los genes---------------------------

if(F)
{
  # Define el porcentaje máximo (10%) de muestras extremas que la correlación
  # bivariada de peso medio (bicor) puede neutralizar en los extremos de la 
  # distribución por cada gen.
  maxPOutliers = 0.1
  # Se debe usar el valor de soft threshold que se usó para el cálculo de la TOM,
  # se guarda en la variable power.
  power = power
  
  
  # Se construye la matriz completa 
  
  # bicor(...) se usa para calcular la correlación robusta de todos los genes
  # contra todos los genes de la matriz de expresión usada.
  # ^power eleva ese valor a la potencia beta para penalizar las conexiones
  # débiles y resaltar las fuertes.
  # abs(...) se usa para obtener el valor absoluto. Ya que se eligió una red
  # unsigned que trata igual correlaciones fuertes y débiles.
  
  connect = abs(bicor(Liver_coding_exprs, maxPOutliers = maxPOutliers , nThreads = 10)^power)
  
  # Como en el paso anterior, los módulos son asignados con números y luego
  # estos número se convierten a colores.
  bwModuleColors = labels2colors(bwnet$colors)
  
  # La función es intramodularConnectivity(adjMat, colors) y lo que hace es
  # tomar todas la matriz de adyacencia global (connect) y las etiquetas de
  # módulo (bwModuleColors) para calcular el grado de conección de cada gen.
  # Genera un dataframe con fila por gen y da las métricas:
  
  # kTotal = conectividad total
  # kWithin = conectividad intramodular
  # kOut = conectividad extramodular
  # kDiff = Diferencia de conectividad
  
  # Si kDiff > 0 el gen está más integrado a su propio módulo que a la red, y si
  # es negativo, el gen actúa como conector intramodular.
  
  Alldegrees = intramodularConnectivity(connect, bwModuleColors)
  
  head(Alldegrees)
  
  # Guardar la base
  saveRDS(Alldegrees, file = "WGCNA/Higado_codificantes/Alldegrees.rds")
  
  # signedkME() calcula la correlación entre el perfil de expresión de cada gen
  # individual y el ME de cada módulo. Se hace sobre toda la matriz (Liver_coding_exprs)
  # y usa la matriz de eigengenes (MEs_col) ordenados por color y usa la
  # correlación bicor.
  AllKME = signedKME(Liver_coding_exprs, MEs_col, corFnc = "bicor")
  
  dim(AllKME) 
  # 15863 genes 107 módulos
  
  AllKME[1:3, 1:3]
  
  saveRDS(AllKME, "WGCNA/Higado_codificantes/AllKME_higado.rds")
}

#-----------------Obtener información de los módulos de interés-----------------

#### Se agrega la descripción de los módulos

# Se carga una tabla de referencia que mapea los identificadores de Emsenbl con
# sus nombres comunes (gene symbols)

ENSEMBL_Description = read.table("Bases de datos/ENSEMBL_Description.txt", 
                                 header = T, 
                                 sep = "\t",
                                 quote = "",
                                 comment.char = "",
                                 stringsAsFactors = FALSE)
head(ENSEMBL_Description)

# Se cuentan cuantos genes fueron agrupados en el módulo, en este caso debe ser
# el azul 
table(bwModuleColors == CYP2D6_module)
# FALSE  TRUE 
# 23387  994 genes en el módulo yellow 

# Se filtra y extrae el nombre de los genes del módulo de interés, en este caso
# el yellow a partir de las columnas de expresión.
ModuleGeneName = colnames(Liver_coding_exprs)[bwModuleColors == CYP2D6_module]
length(ModuleGeneName)  
## 994 genes

head(ModuleGeneName)

# Operador lógico de validación. Comprueba cuántos de los genes del módulo están
# presentes en el archivo de anotación.
table(ModuleGeneName %in% ENSEMBL_Description$ENSEMBL)
# FALSE 
# 994 

# match(ModuleGeneName, ENSEMBL_Description$ENSEMBL): Paso crítico de indexación. 
# Devuelve la posición exacta de cada gen del módulo dentro de la tabla de 
# descripciones. Garantiza que la descripción asignada corresponda de forma 
# estricta e idéntica al orden de ModuleGeneName. [, 3] Extrae la tercera 
# columna del archivo de texto, correspondiente a la descripción del gen (nombre).
Description = ENSEMBL_Description[match(ModuleGeneName, ENSEMBL_Description$ENSEMBL_ID), 3]
head(Description, 40)

# sapply(...) + str_split(gene, '[.]'): Remueve la versión decimal del 
# identificador Ensembl (por ejemplo, transforma ENSG00000100197.15 en 
# ENSG00000100197). Esto es indispensable para cruzar posteriormente estos genes
# con bases de datos como DAVID, Ensembl Biomart, STRING o g:Profiler, que 
# rechazan versiones con punto decimal.
library(stringr)
standard_ENSEMBL = sapply(ModuleGeneName, 
                          function(gene)
                          {unlist(str_split(gene, '[.]'))[1]}
) 

# ENSEMBL_df = data.frame(...): Genera un data frame de correspondencias con el
# identificador original (gene_id), el identificador limpio (standard_ENSEMBL) 
# y su función biológica (Description).
ENSEMBL_df = data.frame(gene_id = ModuleGeneName, standard_ENSEMBL, Description)
head(ENSEMBL_df)

# identical(...): Control de calidad para validar que las etiquetas de fila 
# coinciden exactamente con la columna gene_id
identical(rownames(ENSEMBL_df), as.character(ENSEMBL_df$gene_id)) 
## Debe ser TRUE


## Agregar la conectividad de los genes para los módulos de interés

Alldegrees = readRDS("WGCNA/Higado_codificantes/Alldegrees.rds")
dim(Alldegrees) 
## 15863  genes 
##     4 columnas

head(Alldegrees)

# Alinea las filas de Alldegrees con el orden exacto de los genes del módulo de
# interés
ModuleGene_degrees = Alldegrees[match(ModuleGeneName, rownames(Alldegrees)), "kWithin"]
length(ModuleGene_degrees) 
## 994 genes

## Agregar kME para los módulos de interés

AllKME = readRDS("WGCNA/Higado_codificantes/AllKME_higado.rds")

# Extrae la columna de conectividad intramodular (kIN). Mide la fuerza y 
# cantidad de conexiones que cada gen tiene exclusivamente con sus compañeros
# dentro del módulo 
ModuleGene_KME = AllKME[match(ModuleGeneName, rownames(AllKME)), 
                        which("kMEyellow" ==  colnames(AllKME))]

length(ModuleGene_KME) 
## 994 genes

# Evalúa cuántos genes superan el umbral canónico de correlación kME > 0.80
table(abs(ModuleGene_KME) > 0.8) 
## 129 genes |KME| > 0.8


# Construye una tabla unificada con:
# Identificadores de gen (con y sin versión).
# Descripción funcional.
# Membresía modular (kME).
# Conectividad intramodular (kIN / KIN).
module_geneinfo = data.frame(gene_id = ENSEMBL_df$gene_id,
                             ENSEMBL = ENSEMBL_df$standard_ENSEMBL,
                             Description = ENSEMBL_df$Description,
                             kME = ModuleGene_KME,
                             KIN = ModuleGene_degrees
                             #ensembl_symbol = ENSEMBL_df$ensembl_symbol,
                             #ensembl_entrezid = ENSEMBL_df$ensembl_entrezid,
                             #KIN = ModuleGene_degree$kWithin,
                             #MMturquoise = ModuleGene_geneModuleMembership,
                             #p.MMturquoise = ModuleGene_MMPvalue
                             #GS.Liver = ModuleGene_GS.Liver,
                             #GSPvalue.Liver = ModuleGene_GSPvalue,
)

# Ordena las filas de mayor a menor según su valor de $k_{ME}$. Los genes 
# ubicados en la parte superior son los principales impulsores o marcadores 
# representativos del módulo.
module_geneinfo = module_geneinfo[order(module_geneinfo$kME, decreasing = T), ]                     
head(module_geneinfo)

dim(module_geneinfo)  
## 994 genes

# Calcula el resumen de cinco números de Tukey sobre los valores absolutos de 
# kME
fivenum(abs(module_geneinfo$kME)) 
# rango 0.2125383-0.9323865

# Aplica el filtro estándar de centralidad (kME > 0.80) para aislar únicamente a
# los genes centrales (hub genes). Estos genes constituyen los nodos de mayor 
# relevancia biológica y regulatoria dentro del módulo.
module_hubgene_info = module_geneinfo[abs(module_geneinfo$kME) > 0.8, ] 
## |kME| > 0.8 regard to be hub genes

dim(module_hubgene_info) 
# 129 gen

# Liberar espacio 
rm(connect)

# Guardado de los datos
saveRDS(module_geneinfo, "WGCNA/Higado_codificantes/yellow_geneinfo.rds")
write.csv(module_geneinfo, "WGCNA/Higado_codificantes/yellow_geneinfo.csv", row.names = F)

saveRDS(module_hubgene_info,  "WGCNA/Higado_codificantes/yellow_hubgene_info.rds")
write.csv(module_hubgene_info,  "WGCNA/Higado_codificantes/yellow_hubgene_info.csv", row.names = F)

#----------------------Importar módulos de interés a Cytoscape------------------

## Se extrae la matriz TOM para los módulos de interés
library(WGCNA)
library(tidyverse)

bwnet = readRDS("WGCNA/Higado_codificantes/unsigned_bicor_bwnet.rds")

moduleLabels = bwnet$colors

Liver_coding_exprs <- readRDS("Bases de datos/Liver_adjust_coding.rds")
dim(Liver_coding_exprs) 
##   15863   genes, 213   muestras  (formato transcriptómico)
Liver_coding_exprs[1:3, 1:4]
Liver_coding_exprs = t(Liver_coding_exprs) # Formato WGCNA, muestras en filas

Liver_coding_exprs[1:3, 1:3]


# matchLabels(...): Estandariza la indexación numérica de los módulos para 
# garantizar concordancia.
bwLabels = matchLabels(bwnet$colors, moduleLabels) 
# labels2colors(...): Convierte los números de los módulos (0, 1, 2...) en sus 
# nombres de color canónicos de WGCNA
bwModuleColors = labels2colors(bwLabels) 
table(bwModuleColors)

if(F)
{
  # Se crea un entorno para cargar la matriz
  tom_env = new.env()
  load("WGCNA/Higado_codificantes/bicor_unsigned_TOM-blockwise-block.1.RData", envir = tom_env)
  # Se crea la matriz TOM
  TOM = as.matrix(tom_env$TOM)
  # Se elimina el entorno y se libera memoria
  rm(tom_env)
  gc()
  # Select module
  select_module = "yellow" 
  select_module_flag = as.vector(bwModuleColors == select_module)
  modTOM = TOM[select_module_flag, select_module_flag]
  saveRDS(modTOM, file = "WGCNA/Higado_codificantes/yellow_TOM.rds")
}

## Obtener la matriz de todos los genes y los valores de peso de interacción
## > 0.02

# Carga en memoria la submatriz TOM exclusiva del módulo yellow (1358 x 1358)
modTOM = readRDS("WGCNA/Higado_codificantes/yellow_TOM.rds")
dim(modTOM) 
# 994 genes
modTOM[1:3, 1:3]

select_module = "yellow" 
select_module_flag = as.vector(bwModuleColors == select_module)

# Extrae los identificadores Ensembl con versión decimal de las columnas de la 
# matriz de expresión.
select_modgene = colnames(Liver_coding_exprs)[select_module_flag]

# str_split(x, '[.]'): Remueve la versión decimal para dejar el código limpio ,
# almacenándolo en el data frame ENSEMBL.
ENSEMBL = sapply(select_modgene, function(x){unlist(str_split(x, '[.]'))[1]})

ENSEMBL = as.data.frame(ENSEMBL)
head(ENSEMBL)

# Carga la tabla anotada construida en el paso anterior (que contiene símbolos 
# de genes, descripciones, kME y kIN).
yellow_geneinfo = readRDS("WGCNA/Higado_codificantes/yellow_geneinfo.rds")
head(yellow_geneinfo)

# match(rownames(ENSEMBL), yellow_geneinfo$gene_id): Alinea fila por fila la 
# descripción o símbolo génico con el orden exacto de los genes en modTOM.
# elect_modDescription: Vector con los nombres legibles (símbolos génicos como 
# CYP2D6, ALB, etc.) que servirán de etiqueta visual en Cytoscape.
select_modDescription = yellow_geneinfo$Description[match(rownames(ENSEMBL),
                                                        yellow_geneinfo$gene_id)]
# La función genera dos archivos de texto delimitados por tabuladores en el 
# directorio de trabajo:
cyt = exportNetworkToCytoscape(modTOM,
                               edgeFile = paste("WGCNA/Higado_codificantes/CytoscapeInput-edges-", paste(select_module, collapse="-"), ".txt", sep=""),
                               nodeFile = paste("WGCNA/Higado_codificantes/CytoscapeInput-nodes-", paste(select_module, collapse="-"), ".txt", sep=""),
                               weighted = TRUE,
                               threshold = 0.05,
                               nodeNames = select_modgene,
                               altNodeNames = select_modDescription,
                               nodeAttr = bwModuleColors[select_module_flag])




#----------------------------------Intestino------------------------------------

Intestine_exprs = readRDS("Bases de datos/SmallIntestine_adjust.rds")
dim(Intestine_exprs)
# 28799   195
Intestine_exprs[1:3, 1:4]

# Se filtran las filas con genes codificantes
Intestine_coding_exprs = Intestine_exprs[rownames(Intestine_exprs) %in% protein_coding_gcv47, ]
dim(Intestine_coding_exprs)
# 16711 genes   195 muestras
Intestine_coding_exprs[1:3, 1:4]

cyp2d6_id = ENSEMBL_Description$ENSEMBL_ID[ENSEMBL_Description$Name == "CYP2D6"]
cyp2d6_id # ENSG00000100197.23

saveRDS(Intestine_coding_exprs, file = "Bases de datos/Intestine_adjust_coding.rds")


#-----------------------Preparando paquetes y funciones------------------------

library(WGCNA)
library(reshape2)
library(stringr)

# The following setting is important, do not omit.
options(stringsAsFactors = FALSE)
# Allow multi-threading within WGCNA. This helps speed up certain calculations. 
# At present this call is necessary. 
# Any error here may be ignored but you may want to update WGCNA if you see one. 
# Caution: skip this line if you run RStudio or other third-party R environments. 
# See note above.
enableWGCNAThreads()

#------------------------------Tomar soft threshold-----------------------------

Intestine_coding_exprs <- readRDS("Bases de datos/Intestine_adjust_coding.rds")
dim(Intestine_coding_exprs) 
##   16711   genes, 195   muestras  (formato transcriptómico)
Intestine_coding_exprs[1:3, 1:4]
Intestine_coding_exprs = t(Intestine_coding_exprs) # Formato WGCNA, muestras en filas

Intestine_coding_exprs[1:3, 1:3]

IntestineAnn <- readRDS("Bases de datos/SmallIntestineAnn.rds")
dim(IntestineAnn)  
## 195 muestras 12 columnas

head(IntestineAnn)

# Se comprueba que está CYP2D6
cyp2d6_id = grep("^ENSG00000100197", colnames(Intestine_coding_exprs), value = TRUE)
cyp2d6_id # ENSG00000100197.23
which(colnames(Intestine_coding_exprs) == cyp2d6_id) # 16019

if(F)
{
  ## bicor,unsigned
  # Choose a set of soft-thresholding powers
  powers = c(c(1:10), seq(from = 12, to=20, by=2))
  # Call the network topology analysis function
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  sft = pickSoftThreshold(Intestine_coding_exprs, 
                          powerVector = powers, 
                          networkType = networkType,
                          corFnc = corType,  
                          corOptions = list(maxPOutliers = 0.1), 
                          verbose = 5, 
                          RsquaredCut = 0.8)
  saveRDS(sft, file = "WGCNA/Intestino_codificantes/unsigned_bicor_sft.rds")
}

sft = readRDS("WGCNA/Intestino_codificantes/unsigned_bicor_sft.rds")
sft$powerEstimate	# 7

# Plot the results:
png(filename = "WGCNA/Intestino_codificantes/scale_free_topology_intestinecoding.png",
    width = 9,
    height = 9,
    units = "in",
    res = 600)

par(mfrow = c(1,2), mar = c(5, 5, 4, 2))
cex1 <- 0.9

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", 
     ylab = "Scale Free Topology Model Fit,signed R^2",
     type = "n",
     main = "Scale independence")

text(sft$fitIndices[,1], 
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers, 
     cex = cex1, 
     col = "red")

# this line corresponds to using an R^2 cut-off of h
abline(h = 0.80, col = "red", lty = 2) 

axis(side = 2, at = 0.8, labels = "0.8")

# Mean connectivity as a function of the soft-thresholding power

plot(sft$fitIndices[, 1], 
     sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", 
     ylab = "Mean Connectivity", 
     type = "n",
     main = "Mean connectivity")

text(sft$fitIndices[, 1], 
     sft$fitIndices[, 5], 
     labels = powers, 
     cex = cex1, 
     col = "red")

dev.off()

#-----------------------Construcción de red por bloques-------------------------

if(F)
{
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  power = 7 # Se coloca el valor elegido en el paso anterior
  # Revisar la carpeta donde se guardará
  getwd()
  setwd("WGCNA/Intestino_codificantes")
  bwnet = blockwiseModules(Intestine_coding_exprs, # La base de datos final 
                           # Se elige un tamaño que permite hacer el cálculo de
                           # todos los genes a la vez
                           maxBlockSize = 30000,
                           # Potencia de soft threshold
                           power = power, 
                           maxPOutliers = maxPOutliers,
                           networkType = networkType,
                           # Usa bicor que es más resistente a outliers
                           corType = corType,
                           # Calcula la TOM
                           TOMType = networkType,
                           # Tamaño mínimo del módulo
                           minModuleSize = 20,
                           # Umbral de fusión de módulos, se fusionan aquellos 
                           # con una r>= 0.9 o 1 - 0.1 = 0.9
                           mergeCutHeight = 0.1,
                           # Es el valor p para transferir genes entre módulos
                           # después de la partición inicial. El valor 0
                           # desactiva la reasignación y respeta la asignación
                           # del arbol jerárquico.
                           reassignThreshold = 0,
                           # Número de hilos usados en el cálculo
                           nThreads = 8,
                           # Controla la sensibilidad del algoritmo Dynamic
                           # Tree Cut, 4 es la máxima sensibilidad produciendo
                           # módulos más pequeños y compactos.
                           deepSplit = 4,
                           # Asigna etiquetas numéricas a los módulos, el 0
                           # es para los genes no coexpresados.
                           numericLabels = TRUE,
                           # Guarda la TOM directo a disco ahorrando RAM y 
                           # permitiendo exportar a Cytoscape.
                           saveTOMs = T,
                           saveTOMFileBase = "bicor_unsigned_TOM-blockwise",
                           verbose = 3)
  saveRDS(bwnet, file = "unsigned_bicor_bwnet.rds")
}

bwnet = readRDS("WGCNA/Intestino_codificantes/unsigned_bicor_bwnet.rds")

moduleLabels = bwnet$colors

table(moduleLabels)

# Relabel blockwise modules
bwLabels = matchLabels(bwnet$colors, moduleLabels)

# Convert labels to colors for plotting
bwModuleColors = labels2colors(bwLabels)

table(bwModuleColors)

#-------------------------Correr después de WGCNA-------------------------------

# Extracción de módulos
get_CYP2D6_moduleinfo <- function(net, original_matrix)
{
  moduleLabels = net$colors
  gene_name = colnames(original_matrix)
  
  # Se hace búsqueda robusta por coincidencia de patrín sin la versió decimal
  CYP2D6_ind = grep("^ENSG00000100197", gene_name)
  
  # Validar que el gen existe en la red
  if(length(CYP2D6_ind) == 0) {
    stop("El gen no fue encontrado en la matriz de expresión")
  }
  
  CYP2D6_moduleID = moduleLabels[CYP2D6_ind]
  
  CYP2D6_module = labels2colors(CYP2D6_moduleID)
  
  # Conteo directo de genes asignados al módulo
  CYP2D6_moduleGene_num = sum(moduleLabels == CYP2D6_moduleID)
  
  CYP2D6 = data.frame(
    gene           = c("CYP2D6"),
    ind            = c(CYP2D6_ind),
    moduleID       = c(CYP2D6_moduleID),
    moduleColor    = c(CYP2D6_module),
    moduleGene_num = c(CYP2D6_moduleGene_num),
    stringsAsFactors = FALSE
  )
  
  return(CYP2D6)
}

## extract exp matrix of modules
get_CYP2D6_module_matrix <- function(original_matrix = Intestine_coding_exprs, net = bwnet, 
                                     moduleinfo = CYP2D6)
{
  original_matrix = as.matrix(original_matrix)
  moduleLabels = net$colors
  module_exprs_list = list()
  for(i in 1:dim(moduleinfo)[1])
  {
    module_exprs_list[[i]] = original_matrix[, moduleLabels == moduleinfo$moduleID[i]];
    names(module_exprs_list)[i] = moduleinfo$gene[i];
  }
  
  return(module_exprs_list)
}

# Plot the dendrogram and the module colors underneath

CYP2D6 = get_CYP2D6_moduleinfo(net = bwnet, 
                               original_matrix = Intestine_coding_exprs)

CYP2D6
#                      gene     ind   moduleID   moduleColor   moduleGene_num
# ENSG00000100197.23 CYP2D6   16019          2          blue             3819




#----------------------------------Visualización--------------------------------

if(F)
{
  png("WGCNA/Intestino_codificantes/SmallIntestine_coding_blue_dendogram.png",
      width = 6.5,
      height = 1.95,
      units = "in",
      res = 600,
      pointsize = 9)
  
  par(cex.main = 1.0, cex.lab = 0.85, cex.axis = 0.8)
  
  plotDendroAndColors(bwnet$dendrograms[[1]],
                      bwModuleColors[bwnet$blockGenes[[1]]],
                      "Module colors",
                      main = "Gene dendrogram and module colors of Liver tissue dataset",
                      dendroLabels = FALSE,
                      hang = 0.03,
                      addGuide = TRUE,
                      guideHang = 0.05,
                      cex.colorLabels = 0.8,
                      marAll = c(0.4, 4.2, 1.8, 0.04))
  
  dev.off()
  
  
  MEs = bwnet$MEs
  dim(MEs) # 195 muestras 37 módulos
  
  MEs_col = MEs
  colnames(MEs_col) = paste0("ME", 
                             labels2colors(as.numeric(str_replace_all(colnames(MEs),"ME","")))
  )
  MEs_col = orderMEs(MEs_col)
  
  # marDendro/marHeatmap 
  png("WGCNA/Intestino_codificantes/eigengene_network_Intestine.png", width = 26, height = 9, units = "in", res = 600)
  
  plotEigengeneNetworks(MEs_col, 
                        "Eigengene adjacency heatmap of Intestine tissue dataset", 
                        marDendro = c(3,5,2,5),
                        marHeatmap = c(3,8,2,6), 
                        plotDendrograms = T, 
                        xLabelsAngle = 90)
  dev.off()
  
  # Se selecciona el color del módulo donde está CYP2D6 y luego se seleccionan
  # todos los genes que corresponden a ese módulo
  CYP2D6_module       = CYP2D6$moduleColor[1]
  cyp2d6_genes_module = (bwModuleColors == CYP2D6_module)
  
  # Luego se extrae la sub matriz de expresión (muestras x genes) y el Eigengene
  matrix_module = Intestine_coding_exprs[, cyp2d6_genes_module]
  ME = MEs_col[, paste("ME", CYP2D6_module, sep = "")]
  
  # Para guardar ambos paneles
  png("WGCNA/Intestino_codificantes/perfil_expresion_blue_Intestino.png",
      width = 10,
      height = 7,
      units = "in",
      res = 600)
  
  # Se configura el lienzo vertical alineado
  par(mfrow = c(2,1), mar = c(0, 4.1, 4, 2.05))
  
  plotMat(t(scale(matrix_module)), # En código original se usa Intestine_coding_exprs y 
          # se grafican todos los genes, aquí se cambio solo a los genes del
          # módulo donde está CYP2D6.
          nrgcols = 30, 
          rlabels = F,
          rcols = CYP2D6_module,
          main = paste("Module", CYP2D6_module, "(CYP2D6) - Expression Profile"), 
          cex.main = 2)
  
  par(mar = c(2, 2.3, 0.5, 0.8))
  
  barplot(ME, 
          col = CYP2D6_module,
          main = "", cex.main = 2,
          ylab = "Eigengene expression", 
          xlab = "Samples")
  dev.off()
  
}

#---------------------------Calcular kME de los genes---------------------------

if(F)
{
  # Define el porcentaje máximo (10%) de muestras extremas que la correlación
  # bivariada de peso medio (bicor) puede neutralizar en los extremos de la 
  # distribución por cada gen.
  maxPOutliers = 0.1
  # Se debe usar el valor de soft threshold que se usó para el cálculo de la TOM,
  # se guarda en la variable power.
  power = 7
  
  
  # Se construye la matriz completa 
  
  # bicor(...) se usa para calcular la correlación robusta de todos los genes
  # contra todos los genes de la matriz de expresión usada.
  # ^power eleva ese valor a la potencia beta para penalizar las conexiones
  # débiles y resaltar las fuertes.
  # abs(...) se usa para obtener el valor absoluto. Ya que se eligió una red
  # unsigned que trata igual correlaciones fuertes y débiles.
  
  connect = abs(bicor(Intestine_coding_exprs, maxPOutliers = maxPOutliers , nThreads = 10)^power)
  
  # Como en el paso anterior, los módulos son asignados con números y luego
  # estos número se convierten a colores.
  bwModuleColors = labels2colors(bwnet$colors)
  
  # La función es intramodularConnectivity(adjMat, colors) y lo que hace es
  # tomar todas la matriz de adyacencia global (connect) y las etiquetas de
  # módulo (bwModuleColors) para calcular el grado de conección de cada gen.
  # Genera un dataframe con fila por gen y da las métricas:
  
  # kTotal = conectividad total
  # kWithin = conectividad intramodular
  # kOut = conectividad extramodular
  # kDiff = Diferencia de conectividad
  
  # Si kDiff > 0 el gen está más integrado a su propio módulo que a la red, y si
  # es negativo, el gen actúa como conector intramodular.
  
  Alldegrees = intramodularConnectivity(connect, bwModuleColors)
  
  head(Alldegrees)
  
  # Guardar la base
  saveRDS(Alldegrees, file = "WGCNA/Intestino_codificantes/Alldegrees.rds")
  
  # signedkME() calcula la correlación entre el perfil de expresión de cada gen
  # individual y el ME de cada módulo. Se hace sobre toda la matriz (Intestine_coding_exprs)
  # y usa la matriz de eigengenes (MEs_col) ordenados por color y usa la
  # correlación bicor.
  AllKME = signedKME(Intestine_coding_exprs, MEs_col, corFnc = "bicor")
  
  dim(AllKME) 
  # 16711 genes 37 módulos
  
  AllKME[1:3, 1:3]
  
  saveRDS(AllKME, "WGCNA/Intestino_codificantes/AllKME_Intestino.rds")
}

#-----------------Obtener información de los módulos de interés-----------------

#### Se agrega la descripción de los módulos

# Se carga una tabla de referencia que mapea los identificadores de Emsenbl con
# sus nombres comunes (gene symbols)

ENSEMBL_Description = read.table("Bases de datos/ENSEMBL_Description.txt", 
                                 header = T, 
                                 sep = "\t",
                                 quote = "",
                                 comment.char = "",
                                 stringsAsFactors = FALSE)
head(ENSEMBL_Description)

# Se cuentan cuantos genes fueron agrupados en el módulo, en este caso debe ser
# el azul 
table(bwModuleColors == CYP2D6_module)
# FALSE  TRUE 
# 23387  3819 genes en el módulo blue 

# Se filtra y extrae el nombre de los genes del módulo de interés, en este caso
# el blue a partir de las columnas de expresión.
ModuleGeneName = colnames(Intestine_coding_exprs)[bwModuleColors == CYP2D6_module]
length(ModuleGeneName)  
## 3819 genes

head(ModuleGeneName)

# Operador lógico de validación. Comprueba cuántos de los genes del módulo están
# presentes en el archivo de anotación.
table(ModuleGeneName %in% ENSEMBL_Description$ENSEMBL)
# FALSE 
# 3819 

# match(ModuleGeneName, ENSEMBL_Description$ENSEMBL): Paso crítico de indexación. 
# Devuelve la posición exacta de cada gen del módulo dentro de la tabla de 
# descripciones. Garantiza que la descripción asignada corresponda de forma 
# estricta e idéntica al orden de ModuleGeneName. [, 3] Extrae la tercera 
# columna del archivo de texto, correspondiente a la descripción del gen (nombre).
Description = ENSEMBL_Description[match(ModuleGeneName, ENSEMBL_Description$ENSEMBL_ID), 3]
head(Description, 40)

# sapply(...) + str_split(gene, '[.]'): Remueve la versión decimal del 
# identificador Ensembl (por ejemplo, transforma ENSG00000100197.15 en 
# ENSG00000100197). Esto es indispensable para cruzar posteriormente estos genes
# con bases de datos como DAVID, Ensembl Biomart, STRING o g:Profiler, que 
# rechazan versiones con punto decimal.
library(stringr)
standard_ENSEMBL = sapply(ModuleGeneName, 
                          function(gene)
                          {unlist(str_split(gene, '[.]'))[1]}
) 

# ENSEMBL_df = data.frame(...): Genera un data frame de correspondencias con el
# identificador original (gene_id), el identificador limpio (standard_ENSEMBL) 
# y su función biológica (Description).
ENSEMBL_df = data.frame(gene_id = ModuleGeneName, standard_ENSEMBL, Description)
head(ENSEMBL_df)

# identical(...): Control de calidad para validar que las etiquetas de fila 
# coinciden exactamente con la columna gene_id
identical(rownames(ENSEMBL_df), as.character(ENSEMBL_df$gene_id)) 
## Debe ser TRUE


## Agregar la conectividad de los genes para los módulos de interés

Alldegrees = readRDS("WGCNA/Intestino_codificantes/Alldegrees.rds")
dim(Alldegrees) 
## 16711  genes 
##     4 columnas

head(Alldegrees)

# Alinea las filas de Alldegrees con el orden exacto de los genes del módulo de
# interés
ModuleGene_degrees = Alldegrees[match(ModuleGeneName, rownames(Alldegrees)), "kWithin"]
length(ModuleGene_degrees) 
## 3819 genes

## Agregar kME para los módulos de interés

AllKME = readRDS("WGCNA/Intestino_codificantes/AllKME_Intestino.rds")

# Extrae la columna de conectividad intramodular (kIN). Mide la fuerza y 
# cantidad de conexiones que cada gen tiene exclusivamente con sus compañeros
# dentro del módulo 
ModuleGene_KME = AllKME[match(ModuleGeneName, rownames(AllKME)), 
                        which("kMEblue" ==  colnames(AllKME))]

length(ModuleGene_KME) 
## 3819 genes

# Evalúa cuántos genes superan el umbral canónico de correlación kME > 0.80
table(abs(ModuleGene_KME) > 0.8) 
## 1331 genes |KME| > 0.8


# Construye una tabla unificada con:
# Identificadores de gen (con y sin versión).
# Descripción funcional.
# Membresía modular (kME).
# Conectividad intramodular (kIN / KIN).
module_geneinfo = data.frame(gene_id = ENSEMBL_df$gene_id,
                             ENSEMBL = ENSEMBL_df$standard_ENSEMBL,
                             Description = ENSEMBL_df$Description,
                             kME = ModuleGene_KME,
                             KIN = ModuleGene_degrees
                             #ensembl_symbol = ENSEMBL_df$ensembl_symbol,
                             #ensembl_entrezid = ENSEMBL_df$ensembl_entrezid,
                             #KIN = ModuleGene_degree$kWithin,
                             #MMturquoise = ModuleGene_geneModuleMembership,
                             #p.MMturquoise = ModuleGene_MMPvalue
                             #GS.Intestine = ModuleGene_GS.Intestine,
                             #GSPvalue.Intestine = ModuleGene_GSPvalue,
)

# Ordena las filas de mayor a menor según su valor de $k_{ME}$. Los genes 
# ubicados en la parte superior son los principales impulsores o marcadores 
# representativos del módulo.
module_geneinfo = module_geneinfo[order(module_geneinfo$kME, decreasing = T), ]                     
head(module_geneinfo)

dim(module_geneinfo)  
## 3819 genes

# Calcula el resumen de cinco números de Tukey sobre los valores absolutos de 
# kME
fivenum(abs(module_geneinfo$kME)) 
# rango 0.2998435 - 0.9796402

# Aplica el filtro estándar de centralidad (kME > 0.80) para aislar únicamente a
# los genes centrales (hub genes). Estos genes constituyen los nodos de mayor 
# relevancia biológica y regulatoria dentro del módulo.
module_hubgene_info = module_geneinfo[abs(module_geneinfo$kME) > 0.8, ] 
## |kME| > 0.8 regard to be hub genes

dim(module_hubgene_info) 
# 1331 genes

# Liberar espacio 
rm(connect)

# Guardado de los datos
saveRDS(module_geneinfo, "WGCNA/Intestino_codificantes/blue_geneinfo.rds")
write.csv(module_geneinfo, "WGCNA/Intestino_codificantes/blue_geneinfo.csv", row.names = F)

saveRDS(module_hubgene_info,  "WGCNA/Intestino_codificantes/blue_hubgene_info.rds")
write.csv(module_hubgene_info,  "WGCNA/Intestino_codificantes/blue_hubgene_info.csv", row.names = F)

#----------------------Importar módulos de interés a Cytoscape------------------
library(WGCNA)
library(tidyverse)

Intestine_coding_exprs <- readRDS("Bases de datos/Intestine_adjust_coding.rds")
dim(Intestine_coding_exprs) 
##   16711   genes, 195   muestras  (formato transcriptómico)
Intestine_coding_exprs[1:3, 1:4]
Intestine_coding_exprs = t(Intestine_coding_exprs) # Formato WGCNA, muestras en filas

Intestine_coding_exprs[1:3, 1:3]

bwnet = readRDS("WGCNA/Intestino_codificantes/unsigned_bicor_bwnet.rds")

moduleLabels = bwnet$colors

## Se extrae la matriz TOM para los módulos de interés

# matchLabels(...): Estandariza la indexación numérica de los módulos para 
# garantizar concordancia.
bwLabels = matchLabels(bwnet$colors, moduleLabels) 
# labels2colors(...): Convierte los números de los módulos (0, 1, 2...) en sus 
# nombres de color canónicos de WGCNA
bwModuleColors = labels2colors(bwLabels) 
table(bwModuleColors)

if(F)
{
  # Se crea un entorno para cargar la matriz
  tom_env = new.env()
  load("WGCNA/Intestino_codificantes/bicor_unsigned_TOM-blockwise-block.1.RData", envir = tom_env)
  # Se crea la matriz TOM
  TOM = as.matrix(tom_env$TOM)
  # Se elimina el entorno y se libera memoria
  rm(tom_env)
  gc()
  # Select module
  select_module = "blue" 
  select_module_flag = as.vector(bwModuleColors == select_module)
  modTOM = TOM[select_module_flag, select_module_flag]
  saveRDS(modTOM, file = "WGCNA/Intestino_codificantes/blue_TOM.rds")
}

## Obtener la matriz de todos los genes y los valores de peso de interacción
## > 0.02

# Carga en memoria la submatriz TOM exclusiva del módulo blue (1358 x 1358)
modTOM = readRDS("WGCNA/Intestino_codificantes/blue_TOM.rds")
dim(modTOM) 
# 3819 genes
modTOM[1:3, 1:3]

select_module = "blue" 
select_module_flag = as.vector(bwModuleColors == select_module)

# Extrae los identificadores Ensembl con versión decimal de las columnas de la 
# matriz de expresión.
select_modgene = colnames(Intestine_coding_exprs)[select_module_flag]

# str_split(x, '[.]'): Remueve la versión decimal para dejar el código limpio ,
# almacenándolo en el data frame ENSEMBL.
ENSEMBL = sapply(select_modgene, function(x){unlist(str_split(x, '[.]'))[1]})

ENSEMBL = as.data.frame(ENSEMBL)
head(ENSEMBL)

# Carga la tabla anotada construida en el paso anterior (que contiene símbolos 
# de genes, descripciones, kME y kIN).
blue_geneinfo = readRDS("WGCNA/Intestino_codificantes/blue_geneinfo.rds")
head(blue_geneinfo)

# match(rownames(ENSEMBL), blue_geneinfo$gene_id): Alinea fila por fila la 
# descripción o símbolo génico con el orden exacto de los genes en modTOM.
# elect_modDescription: Vector con los nombres legibles (símbolos génicos como 
# CYP2D6, ALB, etc.) que servirán de etiqueta visual en Cytoscape.
select_modDescription = blue_geneinfo$Description[match(rownames(ENSEMBL),
                                                          blue_geneinfo$gene_id)]
# La función genera dos archivos de texto delimitados por tabuladores en el 
# directorio de trabajo:
cyt = exportNetworkToCytoscape(modTOM,
                               edgeFile = paste("WGCNA/Intestino_codificantes/CytoscapeInput-edges-", paste(select_module, collapse="-"), ".txt", sep=""),
                               nodeFile = paste("WGCNA/Intestino_codificantes/CytoscapeInput-nodes-", paste(select_module, collapse="-"), ".txt", sep=""),
                               weighted = TRUE,
                               threshold = 0.05,
                               nodeNames = select_modgene,
                               altNodeNames = select_modDescription,
                               nodeAttr = bwModuleColors[select_module_flag])

# Se modificará el valor de 0.191 que da 30 genes que interactúan con CYPP2D6
# y se usará el valor 0.1465 que da 50 genes. 

