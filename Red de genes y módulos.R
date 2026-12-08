#===============================================================================
#       Construcción de la red de genes e identificación de módulos
#===============================================================================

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

###---------------------------Muestras de hígado--------------------------------
#------------------------------Tomar soft threshold-----------------------------

Liver_exprs <- readRDS("Bases de datos/Liver_adjust.rds")
dim(Liver_exprs) 
##   24745   genes, 213   muestras  (formato transcriptómico)

Liver_exprs[1:3, 1:4]
Liver_exprs = t(Liver_exprs) # Formato WGCNA, muestras en filas

Liver_exprs[1:3, 1:3]

LiverAnn <- readRDS("Bases de datos/LiverAnn.rds")
dim(LiverAnn)  
## 213 muestras 12 columnas

head(LiverAnn)

# Se comprueba que está CYP2D6
cyp2d6_id = grep("^ENSG00000100197", colnames(Liver_exprs), value = TRUE)
cyp2d6_id # ENSG00000100197.23
which(colnames(Liver_exprs) == cyp2d6_id) # 23820

if(F)
{
  ## bicor,unsigned
  # Choose a set of soft-thresholding powers
  powers = c(c(1:10), seq(from = 12, to=20, by=2))
  # Call the network topology analysis function
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  sft = pickSoftThreshold(Liver_exprs, 
                          powerVector = powers, 
                          networkType = networkType,
                          corFnc = corType,  
                          corOptions = list(maxPOutliers = 0.1), 
                          verbose = 5, 
                          RsquaredCut = 0.8)
  saveRDS(sft, file = "WGCNA/Higado/unsigned_bicor_sft.rds")
}

sft = readRDS("WGCNA/Higado/unsigned_bicor_sft.rds")
sft$powerEstimate	# 3

# Plot the results:
png(filename = "WGCNA/Higado/scale_free_topology_liverall.png",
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
  power = 3 # Se coloca el valor elegido en el paso anterior
  # Revisar la carpeta donde se guardará
  getwd()
  setwd("WGCNA/Higado")
  bwnet = blockwiseModules(Liver_exprs, # La base de datos final 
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

bwnet = readRDS("WGCNA/Higado/unsigned_bicor_bwnet.rds")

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
get_CYP2D6_module_matrix <- function(original_matrix = Liver_exprs, net = bwnet, 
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
                                       original_matrix = Liver_exprs)

CYP2D6
#                    gene    ind    moduleID  moduleColor    moduleGene_num
# ENSG00000100197.23 CYP2D6  23820  2         blue           1358


#----------------------------------Visualización--------------------------------

if(F)
{
  png("WGCNA/Higado/Liver_all_blue_dendogram.png",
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
  dim(MEs) # 213 muestras 142 módulos
  
  MEs_col = MEs
  colnames(MEs_col) = paste0("ME", 
                             labels2colors(as.numeric(str_replace_all(colnames(MEs),"ME","")))
  )
  MEs_col = orderMEs(MEs_col)
  
  # marDendro/marHeatmap 
  png("Higado/eigengene_network_liver.png", width = 26, height = 9, units = "in", res = 600)
  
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
  matrix_module = Liver_exprs[, cyp2d6_genes_module]
  ME = MEs_col[, paste("ME", CYP2D6_module, sep = "")]
  
  # Para guardar ambos paneles
  png("WGCNA/Higado/perfil_expresion_blue_higado.png",
      width = 10,
      height = 7,
      units = "in",
      res = 600)
  
  # Se configura el lienzo vertical alineado
  par(mfrow = c(2,1), mar = c(0, 4.1, 4, 2.05))
  
  plotMat(t(scale(matrix_module)), # En código original se usa Liver_exprs y 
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
  
  connect = abs(bicor(Liver_exprs, maxPOutliers = maxPOutliers , nThreads = 10)^power)
  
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
  saveRDS(Alldegrees, file = "WGCNA/Higado/Alldegrees.rds")
  
  # signedkME() calcula la correlación entre el perfil de expresión de cada gen
  # individual y el ME de cada módulo. Se hace sobre toda la matriz (Liver_exprs)
  # y usa la matriz de eigengenes (MEs_col) ordenados por color y usa la
  # correlación bicor.
  AllKME = signedKME(Liver_exprs, MEs_col, corFnc = "bicor")
  
  dim(AllKME) 
  #24745 genes 142 módulos
  
  AllKME[1:3, 1:3]
  
  saveRDS(AllKME, "WGCNA/Higado/AllKME_higado.rds")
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
# 23387  1358 

# Se filtra y extrae el nombre de los genes del módulo de interés, en este caso
# el blue a partir de las columnas de expresión.
ModuleGeneName = colnames(Liver_exprs)[bwModuleColors == CYP2D6_module]
length(ModuleGeneName)  
## 1358 genes

head(ModuleGeneName)

# Operador lógico de validación. Comprueba cuántos de los genes del módulo están
# presentes en el archivo de anotación.
table(ModuleGeneName %in% ENSEMBL_Description$ENSEMBL)
# FALSE 
# 1358 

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

Alldegrees = readRDS("Alldegrees.rds")
dim(Alldegrees) 
## 24745  genes 
##     4 columnas

head(Alldegrees)

# Alinea las filas de Alldegrees con el orden exacto de los genes del módulo de
# interés
ModuleGene_degrees = Alldegrees[match(ModuleGeneName, rownames(Alldegrees)), "kWithin"]
length(ModuleGene_degrees) 
## 1358 genes

## Agregar kME para los módulos de interés

AllKME = readRDS("Bases de datos/AllKME.rds")

# Extrae la columna de conectividad intramodular (kIN). Mide la fuerza y 
# cantidad de conexiones que cada gen tiene exclusivamente con sus compañeros
# dentro del módulo 
ModuleGene_KME = AllKME[match(ModuleGeneName, rownames(AllKME)), 
                        which("kMEblue" ==  colnames(AllKME))]

length(ModuleGene_KME) 
## 1358 genes

# Evalúa cuántos genes superan el umbral canónico de correlación kME > 0.80
table(abs(ModuleGene_KME) > 0.8) 
## 177 genes |KME| > 0.8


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
## 1358 genes

# Calcula el resumen de cinco números de Tukey sobre los valores absolutos de 
# kME
fivenum(abs(module_geneinfo$kME)) 
# rango 0.2831200-0.9504560

# Aplica el filtro estándar de centralidad (kME > 0.80) para aislar únicamente a
# los genes centrales (hub genes). Estos genes constituyen los nodos de mayor 
# relevancia biológica y regulatoria dentro del módulo.
module_hubgene_info = module_geneinfo[abs(module_geneinfo$kME) > 0.8, ] 
## |kME| > 0.8 regard to be hub genes

dim(module_hubgene_info) 
# 177 genes

# Liberar espacio 
rm(connect)

# Guardado de los datos
# saveRDS(module_geneinfo, "WGCNA/Higado/blue_geneinfo.rds")
# write.csv(module_geneinfo, "WGCNA/Higado/blue_geneinfo.csv", row.names = F)
# 
# saveRDS(module_hubgene_info,  "WGCNA/Higado/blue_hubgene_info.rds")
# write.csv(module_hubgene_info,  "WGCNA/Higado/blue_hubgene_info.csv", row.names = F)

#----------------------Importar módulos de interés a Cytoscape------------------

## Se extrae la matriz TOM para los módulos de interés
library(WGCNA)
library(tidyverse)

bwnet = readRDS("WGCNA/Higado/unsigned_bicor_bwnet.rds")

moduleLabels = bwnet$colors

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
  load("WGCNA/Higado/bicor_unsigned_TOM-blockwise-block.1.RData", envir = tom_env)
  # Se crea la matriz TOM
  TOM = as.matrix(tom_env$TOM)
  # Se elimina el entorno y se libera memoria
  rm(tom_env)
  gc()
  # Select module
  select_module = "blue" 
  select_module_flag = as.vector(bwModuleColors == select_module)
  modTOM = TOM[select_module_flag, select_module_flag]
  saveRDS(modTOM, file = "WGCNA/Higado/blue_TOM.rds")
}

## Obtener la matriz de todos los genes y los valores de peso de interacción
## > 0.02

# Carga en memoria la submatriz TOM exclusiva del módulo blue (1358 x 1358)
modTOM = readRDS("WGCNA/Higado/blue_TOM.rds")
dim(modTOM) 
# 1358 genes
modTOM[1:3, 1:3]

select_module = "blue" 
select_module_flag = as.vector(bwModuleColors == select_module)

# Extrae los identificadores Ensembl con versión decimal de las columnas de la 
# matriz de expresión.

Liver_exprs <- readRDS("Bases de datos/Liver_adjust.rds")
dim(Liver_exprs) 
##   24745   genes, 213   muestras  (formato transcriptómico)

Liver_exprs[1:3, 1:4]
Liver_exprs = t(Liver_exprs) # Formato WGCNA, muestras en filas

Liver_exprs[1:3, 1:3]

select_modgene = colnames(Liver_exprs)[select_module_flag]

# str_split(x, '[.]'): Remueve la versión decimal para dejar el código limpio ,
# almacenándolo en el data frame ENSEMBL.
ENSEMBL = sapply(select_modgene, function(x){unlist(str_split(x, '[.]'))[1]})

ENSEMBL = as.data.frame(ENSEMBL)
head(ENSEMBL)

# Carga la tabla anotada construida en el paso anterior (que contiene símbolos 
# de genes, descripciones, kME y kIN).
blue_geneinfo = readRDS("WGCNA/Higado/blue_geneinfo.rds")
head(blue_geneinfo)

# match(rownames(ENSEMBL), blue_geneinfo$gene_id): Alinea fila por fila la 
# descripción o símbolo génico con el orden exacto de los genes en modTOM.
# elect_modDescription: Vector con los nombres legibles (símbolos génicos como 
# CYP2D6, ALB, etc.) que servirán de etiqueta visual en Cytoscape.
select_modDescription = blue_geneinfo$Description[match(rownames(ENSEMBL),
                                                        blue_geneinfo$gene_id)]


# Estableces un valor para que pasen 50 lncRNAs y TFs (nodos)
# La función genera dos archivos de texto delimitados por tabuladores en el 
# directorio de trabajo:
cyt = exportNetworkToCytoscape(modTOM,
                               edgeFile = paste("WGCNA/Higado/CytoscapeInput-edges-", paste(select_module, collapse="-"), ".txt", sep=""),
                               nodeFile = paste("WGCNA/Higado/CytoscapeInput-nodes-", paste(select_module, collapse="-"), ".txt", sep=""),
                               weighted = TRUE,
                               # Se probará el valor del artículo para extraer
                               # todos los genes y al final se filtrarán los 
                               # requeridos
                               threshold= 0.05,
                               nodeNames = select_modgene,
                               altNodeNames = select_modDescription,
                               nodeAttr = bwModuleColors[select_module_flag])
# En esta exportación, se usó el valor mínimo de 0.02 de threshold y pasan todos
# los genes, de todos los genes que pasan solo 9 TFs y 12 lncRNAs interactuán
# con CYP2D6, que forma una red de máximo 22 nodos.  Si el valor de threshold se
# aumenta este valor no sube más, solo baja. 


###-------------------------Muestras de intestino-------------------------------
#------------------------------Tomar soft threshold-----------------------------

Intestine_exprs <- readRDS("Bases de datos/SmallIntestine_adjust.rds")
dim(Intestine_exprs) 
##   28799   genes, 195   muestras  (formato transcriptómico)

Intestine_exprs[1:3, 1:4]
Intestine_exprs = t(Intestine_exprs) # Formato WGCNA, muestras en filas

Intestine_exprs[1:3, 1:3]

IntestineAnn <- readRDS("Bases de datos/SmallIntestineAnn.rds")
dim(IntestineAnn)  
## 195 muestras 12 columnas

head(IntestineAnn)

# Se comprueba que está CYP2D6
cyp2d6_id = grep("^ENSG00000100197", colnames(Intestine_exprs), value = TRUE)
cyp2d6_id # ENSG00000100197.23
which(colnames(Intestine_exprs) == cyp2d6_id) # 27718

if(F)
{
  ## bicor,unsigned
  # Choose a set of soft-thresholding powers
  powers = c(c(1:10), seq(from = 12, to=20, by=2))
  # Call the network topology analysis function
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  sft = pickSoftThreshold(Intestine_exprs, 
                          powerVector = powers, 
                          networkType = networkType,
                          corFnc = corType,  
                          corOptions = list(maxPOutliers = 0.1), 
                          verbose = 5, 
                          RsquaredCut = 0.8)
  saveRDS(sft, file = "WGCNA/Intestino/unsigned_bicor_sft.rds")
}

sft = readRDS("WGCNA/Intestino/unsigned_bicor_sft.rds")
sft$powerEstimate	# 6

# Plot the results:
png(filename = "WGCNA/Intestino/scale_free_topology_intestineall.png",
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



sizeGrWindow(9, 5)
par(mfrow = c(1,2))
cex1 = 0.9


#-----------------------Construcción de red por bloques-------------------------

if(F)
{
  corType = "bicor"
  networkType = "unsigned"
  maxPOutliers = 0.1
  power = 6 # Se coloca el valor elegido en el paso anterior
  # Revisar la carpeta donde se guardará
  getwd()
  setwd("WGCNA/Intestino")
  bwnet = blockwiseModules(Intestine_exprs, # La base de datos final 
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
  saveRDS(bwnet, file = "Intestino/unsigned_bicor_bwnet.rds")
}

bwnet = readRDS("WGCNA/Intestino/unsigned_bicor_bwnet.rds")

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
get_CYP2D6_module_matrix <- function(original_matrix = Intestine_exprs, net = bwnet, 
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
                               original_matrix = Intestine_exprs)

CYP2D6
#                     gene    ind    moduleID  moduleColor    moduleGene_num
# ENSG00000100197.23  CYP2D6  27718  1         turquoise      6184


#----------------------------------Visualización--------------------------------

if(F)
{
  png("WGCNA/Intestino/SmallIntestine_all_tuquoise_dendogram.png",
      width = 6.5,
      height = 1.95,
      units = "in",
      res = 600,
      pointsize = 9)
  
  par(cex.main = 1.0, cex.lab = 0.85, cex.axis = 0.8)
  
  plotDendroAndColors(bwnet$dendrograms[[1]],
                      bwModuleColors[bwnet$blockGenes[[1]]],
                      "Module colors",
                      main = "Gene dendrogram and module colors of Small Intestine tissue dataset",
                      dendroLabels = FALSE,
                      hang = 0.03,
                      addGuide = TRUE,
                      guideHang = 0.05,
                      cex.colorLabels = 0.8,
                      marAll = c(0.4, 4.2, 1.8, 0.04))
  
  dev.off()
  
  
  MEs = bwnet$MEs
  dim(MEs) # 195 muestras 45 módulos
  
  MEs_col = MEs
  colnames(MEs_col) = paste0("ME", 
                             labels2colors(as.numeric(str_replace_all(colnames(MEs),"ME","")))
  )
  MEs_col = orderMEs(MEs_col)
  
  # marDendro/marHeatmap 
  png("Intestino/eigengene_network_intestine.png", width = 24, height = 12, units = "in", res = 600)
  
  plotEigengeneNetworks(MEs_col, 
                        "Eigengene adjacency heatmap of Liver tissue dataset", 
                        marDendro = c(3,4,2,4),
                        marHeatmap = c(3,7,2,5), 
                        plotDendrograms = T, 
                        xLabelsAngle = 90)
  dev.off()
  
  # Se selecciona el color del módulo donde está CYP2D6 y luego se seleccionan
  # todos los genes que corresponden a ese módulo
  CYP2D6_module       = CYP2D6$moduleColor[1] #turquoise
  cyp2d6_genes_module = (bwModuleColors == CYP2D6_module)
  
  # Luego se extrae la sub matriz de expresión (muestras x genes) y el Eigengene
  matrix_module = Intestine_exprs[, cyp2d6_genes_module]
  ME = MEs_col[, paste("ME", CYP2D6_module, sep = "")]
  
  # Para guardar ambos paneles
  png("Intestino/perfil_expresion_turquoise_intestino.png",
      width = 10,
      height = 7,
      units = "in",
      res = 600)
  
  # Se configura el lienzo vertical alineado
  par(mfrow = c(2,1), mar = c(0, 4.1, 4, 2.05))
  
  plotMat(t(scale(matrix_module)), # En código original se usa Liver_exprs y 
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
  
  connect = abs(bicor(Intestine_exprs, maxPOutliers = maxPOutliers , nThreads = 10)^power)
  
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
  
  saveRDS(Alldegrees, file = "WGCNA/Intestino/Alldegress.rdshe")
  
  # signedkME() calcula la correlación entre el perfil de expresión de cada gen
  # individual y el ME de cada módulo. Se hace sobre toda la matriz (Liver_exprs)
  # y usa la matriz de eigengenes (MEs_col) ordenados por color y usa la
  # correlación bicor.
  AllKME = signedKME(Intestine_exprs, MEs_col, corFnc = "bicor")
  
  dim(AllKME) 
  #28799 genes 45 módulos
  
  AllKME[1:3, 1:3]
  
  saveRDS(AllKME, "Intestino/AllKME_intestino.rds")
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
# 22615  6184 

# Se filtra y extrae el nombre de los genes del módulo de interés, en este caso
# el blue a partir de las columnas de expresión.
ModuleGeneName = colnames(Intestine_exprs)[bwModuleColors == CYP2D6_module]
length(ModuleGeneName)  
## 6184 genes

head(ModuleGeneName)

# Operador lógico de validación. Comprueba cuántos de los genes del módulo están
# presentes en el archivo de anotación.
table(ModuleGeneName %in% ENSEMBL_Description$ENSEMBL)
# FALSE 
# 6184 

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

Alldegrees = readRDS("Alldegrees.rds")
dim(Alldegrees) 
## 28799  genes 
##     4 columnas

head(Alldegrees)

# Alinea las filas de Alldegrees con el orden exacto de los genes del módulo de
# interés
ModuleGene_degrees = Alldegrees[match(ModuleGeneName, rownames(Alldegrees)), "kWithin"]
length(ModuleGene_degrees) 
## 6184 genes

## Agregar kME para los módulos de interés

AllKME = readRDS("WGCNA/Intestino/AllKME_intestino.rds")

# Extrae la columna de conectividad intramodular (kIN). Mide la fuerza y 
# cantidad de conexiones que cada gen tiene exclusivamente con sus compañeros
# dentro del módulo.
ModuleGene_KME = AllKME[match(ModuleGeneName, rownames(AllKME)), 
                        which("kMEturquoise" ==  colnames(AllKME))]

length(ModuleGene_KME) 
## 6184 genes

# Evalúa cuántos genes superan el umbral canónico de correlación kME > 0.80
table(abs(ModuleGene_KME) > 0.8) 
## 1717 genes |KME| > 0.8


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
## 6184 genes

# Calcula el resumen de cinco números de Tukey sobre los valores absolutos de 
# kME
fivenum(abs(module_geneinfo$kME)) 
# rango 0.2998228-0.9790193

# Aplica el filtro estándar de centralidad (kME > 0.80) para aislar únicamente a
# los genes centrales (hub genes). Estos genes constituyen los nodos de mayor 
# relevancia biológica y regulatoria dentro del módulo.
module_hubgene_info = module_geneinfo[abs(module_geneinfo$kME) > 0.8, ] 
## |kME| > 0.8 regard to be hub genes

dim(module_hubgene_info) 
# 1717 genes

# Liberar espacio 
rm(connect)

# Guardado de los datos
# saveRDS(module_geneinfo, "WGCNA/Intestino/turquoise_geneinfo.rds")
# write.csv(module_geneinfo, "WGCNA/Intestino/turquoise_geneinfo.csv", row.names = F)
# # 
# saveRDS(module_hubgene_info,  "WGCNA/Intestino/turquoise_hubgene_info.rds")
# write.csv(module_hubgene_info,  "WGCNA/Intestino/turquoise_hubgene_info.csv", row.names = F)

#----------------------Importar módulos de interés a Cytoscape------------------

## Se extrae la matriz TOM para los módulos de interés
library(WGCNA)
library(tidyverse)

Intestine_exprs <- readRDS("Bases de datos/SmallIntestine_adjust.rds")
dim(Intestine_exprs) 
##   28799   genes, 195   muestras  (formato transcriptómico)

Intestine_exprs[1:3, 1:4]
Intestine_exprs = t(Intestine_exprs) # Formato WGCNA, muestras en filas

Intestine_exprs[1:3, 1:3]

bwnet = readRDS("WGCNA/Intestino/unsigned_bicor_bwnet.rds")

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
  load("WGCNA/Intestino/bicor_unsigned_TOM-blockwise-block.1.RData", envir = tom_env)
  # Se crea la matriz TOM
  TOM = as.matrix(tom_env$TOM)
  # Se elimina el entorno y se libera memoria
  rm(tom_env)
  gc()
  # Select module
  select_module = "turquoise" 
  select_module_flag = as.vector(bwModuleColors == select_module)
  modTOM = TOM[select_module_flag, select_module_flag]
  saveRDS(modTOM, file = "WGCNA/Intestino/turquoise_TOM.rds")
}

## Obtener la matriz de todos los genes y los valores de peso de interacción
## > 0.02

# Carga en memoria la submatriz TOM exclusiva del módulo blue (1358 x 1358)
modTOM = readRDS("WGCNA/Intestino/turquoise_TOM.rds")
dim(modTOM) 
# 6184 genes
modTOM[1:3, 1:3]

select_module = "turquoise" 
select_module_flag = as.vector(bwModuleColors == select_module)

# Extrae los identificadores Ensembl con versión decimal de las columnas de la 
# matriz de expresión.
select_modgene = colnames(Intestine_exprs)[select_module_flag]

# str_split(x, '[.]'): Remueve la versión decimal para dejar el código limpio ,
# almacenándolo en el data frame ENSEMBL.
ENSEMBL = sapply(select_modgene, function(x){unlist(str_split(x, '[.]'))[1]})

ENSEMBL = as.data.frame(ENSEMBL)
head(ENSEMBL)

# Carga la tabla anotada construida en el paso anterior (que contiene símbolos 
# de genes, descripciones, kME y kIN).
turquoise_geneinfo = readRDS("WGCNA/Intestino/turquoise_geneinfo.rds")
head(turquoise_geneinfo)

# match(rownames(ENSEMBL), blue_geneinfo$gene_id): Alinea fila por fila la 
# descripción o símbolo génico con el orden exacto de los genes en modTOM.
# elect_modDescription: Vector con los nombres legibles (símbolos génicos como 
# CYP2D6, ALB, etc.) que servirán de etiqueta visual en Cytoscape.
select_modDescription = turquoise_geneinfo$Description[match(rownames(ENSEMBL),
                                                        turquoise_geneinfo$gene_id)]
# La función genera dos archivos de texto delimitados por tabuladores en el 
# directorio de trabajo:
cyt = exportNetworkToCytoscape(modTOM,
                               edgeFile = paste("WGCNA/Intestino/CytoscapeInput-edges-", paste(select_module, collapse="-"), ".txt", sep=""),
                               nodeFile = paste("WGCNA/Intestino/CytoscapeInput-nodes-", paste(select_module, collapse="-"), ".txt", sep=""),
                               weighted = TRUE,
                               # Se prueba este valor para ajustar al artículo.
                               threshold = 0.05,
                               nodeNames = select_modgene,
                               altNodeNames = select_modDescription,
                               nodeAttr = bwModuleColors[select_module_flag])



### Se comprobará cuáles son los genes que se comparten con hígado, esto se hace
# para ver si se puede generar la figura 6 que compara los genes en común dentro
# de hígado e intestino con todos los genes (codificantes y ncRNAs). El anterior
# es 0.2635. No funcionó, se modificará para que sean 50 genes, se eligió 0.245. 

# Se extraen los reguladores de hígado
genes_higado_21 = df_liver_all$Gene

# Se verifica cuantos de esos genes están en el módulo de intestino (turquoise).

genes_comunes_modulo = intersect(genes_higado_21, select_modDescription)
cat("Genes de hígado presentes en el módulo de intestino:", length(genes_comunes_modulo), "\n")
print(genes_comunes_modulo)

# Se consulta que peso TOM tienen los genes compartidos con CYP2D6 en intestino
# Se busca en la matriz completa de TOM antes de filtrar
cyp2d6_ensembl = rownames(CYP2D6)
cyp2d6_symbol = CYP2D6$gene

cyp2d6_idx_intestino = which(select_modDescription %in% c(cyp2d6_symbol, cyp2d6_ensembl))

cat("Índice de CYP2D6 en el módulo de intestino:", cyp2d6_idx_intestino, "\n")
select_modDescription[cyp2d6_idx_intestino]
# Se comprueba que es CYP2D

pesos_con_cyp2d6 = modTOM[cyp2d6_idx_intestino, match(genes_comunes_modulo, select_modDescription)]
names(pesos_con_cyp2d6) = genes_comunes_modulo

# Se ven los pesos ordenados de mayor a menor
sort(pesos_con_cyp2d6, decreasing = TRUE)

#  GATA6-AS1          LBX2         NR1H3         CEBPZ 
# 0.17469640    0.15780777    0.12096017    0.08405216 

# Esto indica que se requiere un valor de corte mínimo de 0.084 para que entren
# los 4 genes, se probará y se anotará cuantos salen. Si se usa 0.084 pasan 107 
# TFs por lo que no se puede usar. Con un valor de 0.12 pasan 104 TFs, por lo
# que no se puede usar. Si se usa 0.1578 como corte, pasan 63 TFs pero 174
# lncRNAs por lo que no se puede usar. Y finalmente, si se usa 0.1746 como corte
# pasan 51 TF y 110 lncRNAs por lo que tampoco se puede usar, por lo tanto se 
# busca que la red se reduzca a lo 50 principales.
