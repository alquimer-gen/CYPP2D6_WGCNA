#===============================================================================
#                Creación de las tablas suplementarias 1

# En este script se hace el cálculo para la prueba t entre todos los TFs y los
# lncRNA para hígado e intestino completo. Además, se genera la tabla final 
# para Cytoscape tanto de nodos como de aristas para hígado e intestino.
#===============================================================================
### Para el grupo 1 de hígado completo

#------------------------------------Hígado-------------------------------------
#---------------------------Organización de la tabla----------------------------
CYP2D6_TF_lncRNA_edgesall = readRDS("WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.rds")
dim(CYP2D6_TF_lncRNA_edgesall)
# 320   6

table(CYP2D6_TF_lncRNA_edgesall$toNode)

cyp2d6_id = "ENSG00000100197.23"

# Se identifica en que filas CYP2D6 está en toNode en lugar de fromNode
swap_id = CYP2D6_TF_lncRNA_edgesall$toNode == cyp2d6_id

# Se crea la copia para la tabla S1
Tabla_S1 = CYP2D6_TF_lncRNA_edgesall

# Se intercambian las filas que CYP2D6 siempre quede en fromNode
Tabla_S1$fromNode[swap_id] = CYP2D6_TF_lncRNA_edgesall$toNode[swap_id]
Tabla_S1$toNode[swap_id] = CYP2D6_TF_lncRNA_edgesall$fromNode[swap_id]
Tabla_S1$fromAltName[swap_id] = CYP2D6_TF_lncRNA_edgesall$toAltName[swap_id]
Tabla_S1$toAltName[swap_id] = CYP2D6_TF_lncRNA_edgesall$fromAltName[swap_id]

# Se carga la tabla de nodos
CYP2D6_nodes = readRDS("WGCNA/Higado/blueallgene_TF_lncRNA.rds")
dim(CYP2D6_nodes)
# 320   7

# Se agregan las anotaciones de tipos de genes
Tabla_S1$Type = CYP2D6_nodes$type[
  match(Tabla_S1$toNode, CYP2D6_nodes$gene_id)
]

head(Tabla_S1)

# Se ordena de mayor a menor weight

Tabla_S1 = Tabla_S1[order(Tabla_S1$weight, decreasing = TRUE), ]
rownames(Tabla_S1) = NULL
# Se elimina la columna de direction
colnames(Tabla_S1)
Tabla_S1 = Tabla_S1[, -4]

head(Tabla_S1)

# Se guarda la tabla
saveRDS(Tabla_S1, "Bases de datos/Tabla_S1_TF_lncRNA_completo_higado.rds")
write.csv(Tabla_S1, 
          file = "Bases de datos/Tabla_S1_TF_lncRNA_completo_higado.csv",
          row.names = FALSE)

# Se hace la prueba t
# Se extraen los pesos por TF y lncRNA
table(Tabla_S1$Type)
# humanTF  lncRNA 
# 56       264 

weight_TF = Tabla_S1$weight[Tabla_S1$Type == "humanTF"]
weight_lncRNA = Tabla_S1$weight[Tabla_S1$Type == "lncRNA"]

length(weight_TF) #56
length(weight_lncRNA) # 264

mean_TF = mean(weight_TF, na.rm = TRUE)
sd_TF = sd(weight_TF, na.rm = TRUE)

mean_lncRNA = mean(weight_lncRNA, na.rm = TRUE)
sd_lncRNA = sd(weight_lncRNA, na.rm = TRUE)

t_student = t.test(weight_TF, weight_lncRNA, var.equal = TRUE)
t_student

# data:  weight_TF and weight_lncRNA
# t = 4.1342, df = 318, p-value = 4.562e-05
# alternative hypothesis: true difference in means is not equal to 0
# 95 percent confidence interval:
#   0.007421091 0.020898348
# sample estimates:
#   mean of TF     mean of lncRNA 
# 0.08566614       0.07150642 

t_welch = t.test(weight_TF, weight_lncRNA, var.equal = FALSE)
t_welch

# data:  weight_TF and weight_lncRNA
# t = 3.5765, df = 70.638, p-value = 0.0006335
# alternative hypothesis: true difference in means is not equal to 0
# 95 percent confidence interval:
#   0.006264839 0.022054600
# sample estimates:
#   mean of TF    mean of lncRNA 
# 0.08566614      0.07150642 

### Se crea la red para Cytoscape (aristas y nodos)

# Cargar las aristas, este archivo ya está ordenado de mayor a menor por weight
Tabla_S1 = readRDS("Bases de datos/Tabla_S1_TF_lncRNA_completo_higado.rds")

# Se determina la distribución de los datos
Tabla_S1_filtered = Tabla_S1[Tabla_S1$weight > 0.1, ] 
table(Tabla_S1_filtered$Type)
# humanTF    lncRNA 
# 14         20 

summary(Tabla_S1_filtered$weight)

# Se carga la base de nodos con el peso anotado 
CYP2D6_nodes = read.table(file = "WGCNA/Higado/CYP2D6_TF_lncRNA_nodesweight_blueall.txt",
                          sep = "\t",
                          header = TRUE
                          )

dim(CYP2D6_nodes) # 321   8

# Se filtran los nodos seleccionados

nodes = unique(c(Tabla_S1_filtered$fromNode, Tabla_S1_filtered$toNode))
length(nodes) # 35

CYP2D6_nodes_filtered = CYP2D6_nodes[CYP2D6_nodes$gene_id %in% nodes, ]
dim(CYP2D6_nodes_filtered)
# 35  8

table(CYP2D6_nodes_filtered$type)
# CYP2D6    humanTF    lncRNA 
# 1         14         20 

# Se guardan las tablas

write.table(Tabla_S1_filtered,
            file = "WGCNA/Higado/Aristas_final_blueall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

write.table(CYP2D6_nodes_filtered,
            file = "WGCNA/Higado/Nodos_final_blueall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


### Para el grupo 2 de intestino completo
#-----------------------------------Intestino-----------------------------------
#---------------------------Organización de la tabla----------------------------
CYP2D6_TF_lncRNA_edgesall = readRDS("WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.rds")
dim(CYP2D6_TF_lncRNA_edgesall)
# 2227   6

cyp2d6_id = "ENSG00000100197.23"

# Se identifica en que filas CYP2D6 está en toNode en lugar de fromNode
swap_id = CYP2D6_TF_lncRNA_edgesall$toNode == cyp2d6_id

# Se crea la copia para la tabla S1
Tabla_S1 = CYP2D6_TF_lncRNA_edgesall

# Se intercambian las filas que CYP2D6 siempre quede en fromNode
Tabla_S1$fromNode[swap_id] = CYP2D6_TF_lncRNA_edgesall$toNode[swap_id]
Tabla_S1$toNode[swap_id] = CYP2D6_TF_lncRNA_edgesall$fromNode[swap_id]
Tabla_S1$fromAltName[swap_id] = CYP2D6_TF_lncRNA_edgesall$toAltName[swap_id]
Tabla_S1$toAltName[swap_id] = CYP2D6_TF_lncRNA_edgesall$fromAltName[swap_id]

head(Tabla_S1)
# Se carga la tabla de nodos
CYP2D6_nodes = readRDS("WGCNA/Intestino/turquoiseallgene_TF_lncRNA_CYP2D6.rds")
dim(CYP2D6_nodes)
# 2228   7

# Se agregan las anotaciones de tipos de genes
Tabla_S1$Type = CYP2D6_nodes$type[
  match(Tabla_S1$toNode, CYP2D6_nodes$gene_id)
]

head(Tabla_S1)

# Se ordena de mayor a menor weight

Tabla_S1 = Tabla_S1[order(Tabla_S1$weight, decreasing = TRUE), ]
rownames(Tabla_S1) = NULL
# Se elimina la columna de direction
colnames(Tabla_S1)
Tabla_S1 = Tabla_S1[, -4]

head(Tabla_S1)

# Se guarda la tabla
saveRDS(Tabla_S1, "Bases de datos/Tabla_S1_TF_lncRNA_completo_intestino.rds")
write.csv(Tabla_S1, 
          file = "Bases de datos/Tabla_S1_TF_lncRNA_completo_intestino.csv",
          row.names = FALSE)

# Se hace la prueba t
# Se extraen los pesos por TF y lncRNA
table(Tabla_S1$Type)
# humanTF  lncRNA   miRNA
# 384      1841         2

weight_TF = Tabla_S1$weight[Tabla_S1$Type == "humanTF"]
weight_lncRNA = Tabla_S1$weight[Tabla_S1$Type == "lncRNA"]

length(weight_TF) # 384
length(weight_lncRNA) #1841

mean_TF = mean(weight_TF, na.rm = TRUE)
sd_TF = sd(weight_TF, na.rm = TRUE)

mean_lncRNA = mean(weight_lncRNA, na.rm = TRUE)
sd_lncRNA = sd(weight_lncRNA, na.rm = TRUE)

# Se usa el valor de var.equal = TRUE porque los datos están normalizados.
t_student = t.test(weight_TF, weight_lncRNA, var.equal = TRUE)
t_student

# data:  weight_TF and weight_lncRNA
# t = 3.066, df = 2223, p-value = 0.002195
# alternative hypothesis: true difference in means is not equal to 0
# 95 percent confidence interval:
#   0.002559986 0.011646392
# sample estimates:
#   mean of TF    mean of lncRNA 
# 0.1281386       0.1210354 

t_welch = t.test(weight_TF, weight_lncRNA, var.equal = FALSE)
t_welch

# data:  weight_TF and weight_lncRNA
# t = 2.6587, df = 491.07, p-value = 0.008099
# alternative hypothesis: true difference in means is not equal to 0
# 95 percent confidence interval:
#   0.00185395 0.01235243
# sample estimates:
#   mean of TF    mean of lncRNA 
# 0.1281386       0.1210354 

### Se crea la red para Cytoscape (aristas y nodos)

# Cargar las aristas, este archivo ya está ordenado de mayor a menor por weight
Tabla_S1 = readRDS("Bases de datos/Tabla_S1_TF_lncRNA_completo_intestino.rds")
dim(Tabla_S1)
# 2225    6

# Se determina la distribución de los datos
Tabla_S1_filtered = Tabla_S1[Tabla_S1$weight > 0.245, ] 
table(Tabla_S1_filtered$Type)
# humanTF    lncRNA 
# 21         29 

summary(Tabla_S1_filtered$weight)

# Se carga la base de nodos con el peso anotado 
CYP2D6_nodes = read.table(file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_nodesweight_turquoiseall.txt",
                          sep = "\t",
                          header = TRUE
)

dim(CYP2D6_nodes) # 2226    8

# Se filtran los nodos seleccionados

nodes = unique(c(Tabla_S1_filtered$fromNode, Tabla_S1_filtered$toNode))
length(nodes) # 51

CYP2D6_nodes_filtered = CYP2D6_nodes[CYP2D6_nodes$gene_id %in% nodes, ]
dim(CYP2D6_nodes_filtered)
# 51  8

table(CYP2D6_nodes_filtered$type)
# CYP2D6    humanTF    lncRNA 
# 1         21         29 

# Se guardan las tablas

write.table(Tabla_S1_filtered,
            file = "WGCNA/Intestino/Aristas_final_turquoiseall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

write.table(CYP2D6_nodes_filtered,
            file = "WGCNA/Intestino/Nodos_final_tuquoiseall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)
