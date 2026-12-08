#===============================================================================
#          selección de 2 lncRNAs y su interacción con los TFs
#===============================================================================
#### En esta sección se buscarán los 2 TFs con mayor varianza explicada para 
# CYP2D6 en la regresión múltiple por pasos y se calcularán todas las aristas 
# con los TFs con los que se relacionan así como su valor de weight. Solo se 
# hará para los grupos 1 y 2 porque son los que que tienen lncRNAs y TFs.

# Se cargan las bases de datos a usar

humanTF = read.table(file = "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver/Anotacion/Homo_sapiens_TF.txt",
                     sep = "\t",
                     header = T)
dim(humanTF)
# 1659 
head(humanTF)


Gencode_lncRNA = read.csv("Bases de datos/lncRNA_v47.csv", header = T)
dim(Gencode_lncRNA) 
## 35068 3
head(Gencode_lncRNA)


#---------------------------------Hígado----------------------------------------
# Se cargan las aristas y los nodos totales del módulo
CytoscapeInput_edges_blue = read.table("WGCNA/Higado/CytoscapeInput-edges-blue.txt", header = T)
CytoscapeInput_nodes_blue = read.table("WGCNA/Higado/CytoscapeInput-nodes-blue.txt", sep = "\t", header = T)


dim(CytoscapeInput_edges_blue) 
## 629879        6

head(CytoscapeInput_edges_blue)

dim(CytoscapeInput_nodes_blue) 
## 1358 3

head(CytoscapeInput_nodes_blue)

# Se extraen los términos de búsqueda de los lncRNAs de interés
CASC19_info = CytoscapeInput_nodes_blue[match("CASC19", CytoscapeInput_nodes_blue$altName), ] 
CASC19_info
#              nodeName    altName     nodeAttr.nodesPresent...
# 608 ENSG00000254166.5     CASC19                         blue

ABCC6P1_info = CytoscapeInput_nodes_blue[match("ABCC6P1", CytoscapeInput_nodes_blue$altName), ] 
ABCC6P1_info

#              nodeName    altName     nodeAttr.nodesPresent...
#1029 ENSG00000291057.2    ABCC6P1                         blue

# Se carga la base de datos que tiene todos los TFs del módulo
blueallgene_TF = readRDS("WGCNA/Higado/blueallgene_TF.rds")
dim(blueallgene_TF)

# Se extraen todas las aristas de los TFs con los demás genes que incluyen 
# genes de proteínas codificantes y los lncRNAs

TF_all_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blueallgene_TF$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blueallgene_TF$gene_id), ]
dim(TF_all_edges)  
## 56601 edges with above TFs

head(TF_all_edges)

TF_edgesall_gene = c(TF_all_edges$fromNode, TF_all_edges$toNode)
length(TF_edgesall_gene) 
## 113202

head(TF_edgesall_gene)
TF_edgesall_gene_uniq = unique(TF_edgesall_gene)
length(TF_edgesall_gene_uniq) 
## 1358 genes 


# Se calculan cuantos TFs tienen interacción con CASC19
CASC19_TF_edges = TF_all_edges[(TF_all_edges$fromNode %in% CASC19_info$nodeName) | (TF_all_edges$toNode %in% CASC19_info$nodeName), ]
dim(CASC19_TF_edges) 
## 30 TFs

# Se ordenan de mayor a menor peso
CASC19_TF_edges = CASC19_TF_edges[order(CASC19_TF_edges$weight, decreasing = T), ]
head(CASC19_TF_edges)

# Se calculan cuantos TFs tienen interacción con ABCC6P1
ABCC6P1_TF_edges = TF_all_edges[(TF_all_edges$fromNode %in% ABCC6P1_info$nodeName) | (TF_all_edges$toNode %in% ABCC6P1_info$nodeName), ]
dim(ABCC6P1_TF_edges) 
## 65 TFs

# Se ordenan de mayor a menor peso
ABCC6P1_TF_edges = ABCC6P1_TF_edges[order(ABCC6P1_TF_edges$weight, decreasing = T), ]
head(ABCC6P1_TF_edges)

### Se intercambiarán las filas para que los lncRNAs siempre estén de un lado

CASC19_id = CASC19_info$nodeName
ABCC6P1_id = ABCC6P1_info$nodeName

# Se identifica en que filas los lncRNAs están en toNode en lugar de fromNode
swap_id_CASC19 = CASC19_TF_edges$toNode == CASC19_id
swap_id_ABCC6P1 = ABCC6P1_TF_edges$toNode == ABCC6P1_id

# Se crea la referencia

CASC19 = CASC19_TF_edges

# Se intercambian de lugar
# Se intercambian las filas que CYP2D6 siempre quede en fromNode
CASC19$fromNode[swap_id_CASC19] = CASC19_TF_edges$toNode[swap_id_CASC19]
CASC19$toNode[swap_id_CASC19] = CASC19_TF_edges$fromNode[swap_id_CASC19]
CASC19$fromAltName[swap_id_CASC19] = CASC19_TF_edges$toAltName[swap_id_CASC19]
CASC19$toAltName[swap_id_CASC19] = CASC19_TF_edges$fromAltName[swap_id_CASC19]
CASC19

ABCC6P1 = ABCC6P1_TF_edges

ABCC6P1$fromNode[swap_id_ABCC6P1] = ABCC6P1_TF_edges$toNode[swap_id_ABCC6P1]
ABCC6P1$toNode[swap_id_ABCC6P1] = ABCC6P1_TF_edges$fromNode[swap_id_ABCC6P1]
ABCC6P1$fromAltName[swap_id_ABCC6P1] = ABCC6P1_TF_edges$toAltName[swap_id_ABCC6P1]
ABCC6P1$toAltName[swap_id_ABCC6P1] = ABCC6P1_TF_edges$fromAltName[swap_id_ABCC6P1]
ABCC6P1

lncRNA_TFs_liver = rbind(CASC19, ABCC6P1)
head(lncRNA_TFs_liver)
table(lncRNA_TFs_liver$fromAltName)
# ABCC6P1  CASC19 
# 65       30


lncRNA_TFs_liver = lncRNA_TFs_liver[, -4]
head(lncRNA_TFs_liver)

# Se guarda la base de datos
write.csv(lncRNA_TFs_liver, "Bases de datos/lncRNAs_TFs_edges_blue_liver_complete.csv",
          row.names = FALSE)


#-----------------------------------Intestino-----------------------------------
# Se cargan las aristas y los nodos totales del módulo
CytoscapeInput_edges_turquoise = read.table("WGCNA/Intestino/CytoscapeInput-edges-turquoise.txt", header = T)
CytoscapeInput_nodes_turquoise = read.table("WGCNA/Intestino/CytoscapeInput-nodes-turquoise.txt", sep = "\t", header = T)

dim(CytoscapeInput_edges_turquoise) 
## 11608536        6

head(CytoscapeInput_edges_turquoise)

dim(CytoscapeInput_nodes_turquoise) 
## 6184 3

head(CytoscapeInput_nodes_turquoise)

# Se extraen los términos de búsqueda de los lncRNAs de interés
LCIIAR_info = CytoscapeInput_nodes_turquoise[match("LCIIAR", CytoscapeInput_nodes_turquoise$altName), ] 
LCIIAR_info
#               nodeName    altName     nodeAttr.nodesPresent...
# 4195 ENSG00000254166.5     LCIIAR                    turquoise

EHMT2AS1_info = CytoscapeInput_nodes_turquoise[match("EHMT2-AS1", CytoscapeInput_nodes_turquoise$altName), ] 
EHMT2AS1_info

#               nodeName      altName     nodeAttr.nodesPresent...
# 1967 ENSG00000291057.2    EHMT2-AS1                    turquoise

# Se carga la base de datos que tiene todos los TFs del módulo
turquoiseallgene_TF = readRDS("WGCNA/Intestino/turquoiseallgene_TF.rds")
dim(turquoiseallgene_TF)
# 388

# Se extraen todas las aristas de los TFs con los demás genes que incluyen 
# genes de proteínas codificantes y los lncRNAs

TF_all_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoiseallgene_TF$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoiseallgene_TF$gene_id), ]
dim(TF_all_edges)  
## 1450179 edges with above TFs

head(TF_all_edges)

TF_edgesall_gene = c(TF_all_edges$fromNode, TF_all_edges$toNode)
length(TF_edgesall_gene) 
## 2900358

head(TF_edgesall_gene)
TF_edgesall_gene_uniq = unique(TF_edgesall_gene)
length(TF_edgesall_gene_uniq) 
## 6184 genes 


# Se calculan cuantos TFs tienen interacción con CASC19
LCIIAR_TF_edges = TF_all_edges[(TF_all_edges$fromNode %in% LCIIAR_info$nodeName) | (TF_all_edges$toNode %in% LCIIAR_info$nodeName), ]
dim(LCIIAR_TF_edges) 
## 386 TFs

# Se ordenan de mayor a menor peso
LCIIAR_TF_edges = LCIIAR_TF_edges[order(LCIIAR_TF_edges$weight, decreasing = T), ]
head(LCIIAR_TF_edges)

# Se calculan cuantos TFs tienen interacción con ABCC6P1
EHMT2AS1_TF_edges = TF_all_edges[(TF_all_edges$fromNode %in% EHMT2AS1_info$nodeName) | (TF_all_edges$toNode %in% EHMT2AS1_info$nodeName), ]
dim(EHMT2AS1_TF_edges) 
## 387 TFs

# Se ordenan de mayor a menor peso
EHMT2AS1_TF_edges = EHMT2AS1_TF_edges[order(EHMT2AS1_TF_edges$weight, decreasing = T), ]
head(EHMT2AS1_TF_edges)

### Se intercambiarán las filas para que los lncRNAs siempre estén de un lado

LCIIAR_id = LCIIAR_info$nodeName
EHMT2AS1_id = EHMT2AS1_info$nodeName

# Se identifica en que filas los lncRNAs están en toNode en lugar de fromNode
swap_id_LCIIAR = LCIIAR_TF_edges$toNode == LCIIAR_id
swap_id_EHMT2AS1 = EHMT2AS1_TF_edges$toNode == EHMT2AS1_id

# Se  crea la  referencia

LCIIAR = LCIIAR_TF_edges

# Se intercambian las filas que CYP2D6 siempre quede en fromNode
LCIIAR$fromNode[swap_id_LCIIAR] = LCIIAR_TF_edges$toNode[swap_id_LCIIAR]
LCIIAR$toNode[swap_id_LCIIAR] = LCIIAR_TF_edges$fromNode[swap_id_LCIIAR]
LCIIAR$fromAltName[swap_id_LCIIAR] = LCIIAR_TF_edges$toAltName[swap_id_LCIIAR]
LCIIAR$toAltName[swap_id_LCIIAR] = LCIIAR_TF_edges$fromAltName[swap_id_LCIIAR]
head(LCIIAR, 10)

EHMT2AS1 = EHMT2AS1_TF_edges

EHMT2AS1$fromNode[swap_id_EHMT2AS1] = EHMT2AS1_TF_edges$toNode[swap_id_EHMT2AS1]
EHMT2AS1$toNode[swap_id_EHMT2AS1] = EHMT2AS1_TF_edges$fromNode[swap_id_EHMT2AS1]
EHMT2AS1$fromAltName[swap_id_EHMT2AS1] = EHMT2AS1_TF_edges$toAltName[swap_id_EHMT2AS1]
EHMT2AS1$toAltName[swap_id_EHMT2AS1] = EHMT2AS1_TF_edges$fromAltName[swap_id_EHMT2AS1]
head(EHMT2AS1, 10)

lncRNA_TFs_intestine = rbind(LCIIAR, EHMT2AS1)
head(lncRNA_TFs_intestine)
table(lncRNA_TFs_intestine$fromAltName)
# EHMT2-AS1    LCIIAR 
# 387          386 

lncRNA_TFs_intestine = lncRNA_TFs_intestine[, -4]
head(lncRNA_TFs_intestine)

# Se guarda la base de datos
write.csv(lncRNA_TFs_intestine, "Bases de datos/lncRNAs_TFs_edges_turquoise_intestine_complete.csv",
          row.names = FALSE)
