#===============================================================================
#                Creación de las tablas suplementarias 1

# En este script solo se genera la tabla final para Cytoscape tanto de nodos 
# como de aristas para hígado e intestino solo con los genes codificantes. 
#===============================================================================
### Para el grupo 2 de hígado codificantes
#------------------------------------Hígado-------------------------------------
#---------------------------Organización de la tabla----------------------------
CYP2D6_TF_lncRNA_edgesall = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.rds")
dim(CYP2D6_TF_lncRNA_edgesall)
# 8   6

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
CYP2D6_nodes = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds")
dim(CYP2D6_nodes)
# 9   7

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
saveRDS(Tabla_S1, "Bases de datos/Tabla_S1_TF_lncRNA_codificantes_higado.rds")
write.csv(Tabla_S1, 
          file = "Bases de datos/Tabla_S1_TF_lncRNA_codificantes_higado.csv",
          row.names = FALSE)

### Se crea la red para Cytoscape (aristas y nodos) 
# A esta tabla no se le puede hacer el filtrado por 0.1 ya los valores de weight
# son menores a 0.1., se puede decir que el filtro queda en 0.05 por lo que 
# no se modifica la tabla, solo se guarda para saber que es la versión final.

summary(Tabla_S1$weight)

# Se carga la base de nodos con el peso anotado 
CYP2D6_nodes = read.table(file = "WGCNA/Higado_codificantes/CYP2D6_TF_nodesweight_yellowall.txt",
                          sep = "\t",
                          header = TRUE
)

dim(CYP2D6_nodes) # 9   8
table(CYP2D6_nodes$type)
# CYP2D6    humanTF   
# 1         8       

# Se guardan las tablas

write.table(Tabla_S1,
            file = "WGCNA/Higado_codificantes/Aristas_final_yellowall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

write.table(CYP2D6_nodes,
            file = "WGCNA/Higado_codificantes/Nodos_final_yellowall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


### Para el grupo 4 de intestino codificantes
#-----------------------------------Intestino-----------------------------------
#---------------------------Organización de la tabla----------------------------
CYP2D6_TF_lncRNA_edgesall = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.rds")
dim(CYP2D6_TF_lncRNA_edgesall)
# 353   6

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
CYP2D6_nodes = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_bluewall.rds")
dim(CYP2D6_nodes)
# 354   7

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


dim(Tabla_S1)
# 353    6

# Se guarda la tabla
saveRDS(Tabla_S1, "Bases de datos/Tabla_S1_TF_lncRNA_codificantes_intestino.rds")
write.csv(Tabla_S1, 
          file = "Bases de datos/Tabla_S1_TF_lncRNA_codificantes_intestino.csv",
          row.names = FALSE)


# Se determina la distribución de los datos
Tabla_S1_filtered = Tabla_S1[Tabla_S1$weight > 0.15, ] 
table(Tabla_S1_filtered$Type)
# humanTF 
# 50        

summary(Tabla_S1_filtered$weight)

# Se carga la base de nodos con el peso anotado 
CYP2D6_nodes = read.table(file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodesweight_blueall.txt",
                          sep = "\t",
                          header = TRUE
)

dim(CYP2D6_nodes) # 354    8

# Se filtran los nodos seleccionados

nodes = unique(c(Tabla_S1_filtered$fromNode, Tabla_S1_filtered$toNode))
length(nodes) # 51

CYP2D6_nodes_filtered = CYP2D6_nodes[CYP2D6_nodes$gene_id %in% nodes, ]
dim(CYP2D6_nodes_filtered)
# 51  8

table(CYP2D6_nodes_filtered$type)
# CYP2D6    humanTF  
# 1         50          

# Se guardan las tablas

write.table(Tabla_S1_filtered,
            file = "WGCNA/Intestino_codificantes/Aristas_final_blueall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

write.table(CYP2D6_nodes_filtered,
            file = "WGCNA/Intestino_codificantes/Nodos_final_blueall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)
