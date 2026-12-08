#===============================================================================
#                       Anotación de genes codificantes
#===============================================================================
#------------------------ Preparación de los datos -----------------------------

animalTFDB_humanTF = read.table(file = "C:/Users/leoba/OneDrive/Documents/Doctorado en Ciencias en Biotecnologia/CYP2D6 WGCNA/GTEx Liver/Anotacion/Homo_sapiens_TF.txt",
                                sep = "\t",
                                header = T)

dim(animalTFDB_humanTF)
## 1659 TFs

head(animalTFDB_humanTF)

table(animalTFDB_humanTF$Species)
# 1659 human TFs
# 
# TFcheckpoint_humanTF = read.csv("Bases de datos/TFcheckpoint_humanTF.csv", header = T, row.names = 1)
# dim(TFcheckpoint_humanTF) 
# ## 748  54
# 
# # Se confirma que todos están presentes en humanos TaxID = 9606
# table(TFcheckpoint_humanTF$Entrez.Taxa.ID) 
# TFcheckpoint_humanTF[1:3, 1:3]
# 
# # Se hizo todo esto, pero al final se decidió no usar la base filtrada con 
# # evidencia experimental porque en los siguientes pasos no se obtenía ningún TF,
# # por lo que se descarta todo este paso.
# intersect_humanTF = intersect(TFcheckpoint_humanTF$Associated.Gene.Name, animalTFDB_humanTF$Symbol)
# length(intersect_humanTF) 
# ## 721 same TFs

# Se decide usar la base de datos de animalTFDB completa.
humanTF = animalTFDB_humanTF



#----------------------------------Hígado---------------------------------------
# Carga de los datos a anotar

yellow_geneinfo = readRDS("Enriquecimiento/Higado_codificantes/yellow_geneinfo_ID_transform.rds") 
dim(yellow_geneinfo) 
## 994 genes

head(yellow_geneinfo)
fivenum(abs(yellow_geneinfo$kME)) # 0.2125383 - 0.9323865

yellow_hubgeneinfo = readRDS("WGCNA/Higado_codificantes/yellow_hubgene_info.rds")
dim(yellow_hubgeneinfo) 
## 129 genes

head(yellow_hubgeneinfo)
yellow_hubgeneinfo = yellow_geneinfo[match(yellow_hubgeneinfo$gene_id, yellow_geneinfo$gene_id),]
dim(yellow_hubgeneinfo) 
# 129 genes

head(yellow_hubgeneinfo)

# Se verifica que el valor mínimo sea de 0.8 como el punto de corte establecido.
min(abs(yellow_hubgeneinfo$kME)) # 0.8000613



CytoscapeInput_edges_yellow = read.table("WGCNA/Higado_codificantes/CytoscapeInput-edges-yellow.txt", header = T)
CytoscapeInput_nodes_yellow = read.table("WGCNA/Higado_codificantes/CytoscapeInput-nodes-yellow.txt", sep = "\t", header = T)


dim(CytoscapeInput_edges_yellow) 
## 125071        6

head(CytoscapeInput_edges_yellow)
dim(CytoscapeInput_nodes_yellow) 
## 985 3

head(CytoscapeInput_nodes_yellow)
fivenum(CytoscapeInput_edges_yellow$weight) 
## 0.05-0.17006584

CYP2D6_info = CytoscapeInput_nodes_yellow[match("CYP2D6", CytoscapeInput_nodes_yellow$altName), ] 
CYP2D6_info
#               nodeName      altName     nodeAttr.nodesPresent...
# 958 ENSG00000100197.23       CYP2D6                       yellow



#----------------- get genes directly co-expressed with CY2D6 ------------------
# Para todos los genes
yellow_allgene_edges = CytoscapeInput_edges_yellow[(CytoscapeInput_edges_yellow$fromNode %in% yellow_geneinfo$gene_id) | (CytoscapeInput_edges_yellow$toNode %in% yellow_geneinfo$gene_id), ]
dim(yellow_allgene_edges)  
## 125071 edges

head(yellow_allgene_edges)

saveRDS(yellow_allgene_edges, file = "WGCNA/Higado_codificantes/yellow_allgene_edges.rds")
write.csv(yellow_allgene_edges, file ="WGCNA/Higado_codificantes/yellow_allgene_edges.csv", row.names = F)

# Encontrar todos los genes que interactúan con CYP2D6
CYP2D6_allgene_edges = yellow_allgene_edges[(yellow_allgene_edges$fromNode %in% CYP2D6_info$nodeName) | (yellow_allgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_allgene_edges) 
# 161 genes


# Se ordenan de mayor a menor por weight
CYP2D6_allgene_edges = CYP2D6_allgene_edges[order(CYP2D6_allgene_edges$weight, decreasing = T), ]
head(CYP2D6_allgene_edges)


if(F)
{
  saveRDS(CYP2D6_allgene_edges, file = "WGCNA/Higado_codificantes/CYP2D6_allgene_edges_yellow.rds")
  write.csv(CYP2D6_allgene_edges, file =  "WGCNA/Higado_codificantes/CYP2D6_allgene_edges_yellow.csv", row.names = F)
}



# Para los HUBgenes
yellow_hubgene_edges = CytoscapeInput_edges_yellow[(CytoscapeInput_edges_yellow$fromNode %in% yellow_hubgeneinfo$gene_id) | (CytoscapeInput_edges_yellow$toNode %in% yellow_hubgeneinfo$gene_id), ]
dim(yellow_hubgene_edges)  
## 119123 edges

head(yellow_hubgene_edges)

saveRDS(yellow_hubgene_edges, file = "WGCNA/Higado_codificantes/yellow_hubgene_edges.rds")
write.csv(yellow_hubgene_edges, file ="WGCNA/Higado_codificantes/yellow_hubgene_edges.csv", row.names = F)

CYP2D6_hubgene_edges = yellow_hubgene_edges[(yellow_hubgene_edges$fromNode %in% CYP2D6_info$nodeName) | (yellow_hubgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_hubgene_edges) 
# 129 genes

CYP2D6_hubgene_edges = CYP2D6_hubgene_edges[order(CYP2D6_hubgene_edges$weight, decreasing = T), ]
head(CYP2D6_hubgene_edges)


if(F)
{
  saveRDS(CYP2D6_hubgene_edges, file = "WGCNA/Higado_codificantes/CYP2D6_hubgene_edges_yellow.rds")
  write.csv(CYP2D6_hubgene_edges, file =  "WGCNA/Higado_codificantes/CYP2D6_hubgene_edges_yellow.csv", row.names = F)
}

#------------------------------Obtener todos los TFs----------------------------
# Para todos los genes
table(yellow_geneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 59 TFs

TF = intersect(yellow_geneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# [1] "CEBPZ"    "TAX1BP1"  "YBX1"     "SSRP1"    "ZFP91"    "LYAR"     "NFKB1"    "MIS18BP1"
# [9] "PHTF1"    "TTF1"     "NR2C2"    "ZFP69B"   "ZNF668"   "ZNF407"   "MBD2"     "TOX4"    
# [17] "STAT1"    "ZNF143"   "ZNF724"   "ZNF765"   "ZSCAN12"  "TET2"     "HHEX"     "POU5F1B" 
# [25] "ARID5A"   "ZNF808"   "CRX"      "ZNF581"   "CREB3L4"  "ZNF615"   "ZNF334"   "ZNF280D" 
# [33] "RHOXF1"   "ZNF763"   "ZNF254"   "ZNF546"   "GTF2IRD2" "CREBRF"   "ZNF789"   "TBX6"    
# [41] "THAP3"    "IKZF5"    "ZNF514"   "HESX1"    "EBF4"     "ZNF511"   "RERE"     "NFIB"    
# [49] "ATOH7"    "ZNF577"   "GLI4"     "RCOR3"    "ZNF224"   "MLXIPL"   "ZNF358"   "ZNF18"   
# [57] "NR1H3"    "ZNF76"    "ZBTB48"  

yellowallgene_TF = yellow_geneinfo[match(TF, yellow_geneinfo$org.Hs.eg.db_Symbol), ]
yellowallgene_TF$type = rep("humanTF", nrow(yellowallgene_TF))
dim(yellowallgene_TF) 
# 59 7

head(yellowallgene_TF)

saveRDS(yellowallgene_TF, file = "WGCNA/Higado_codificantes/yellowallgene_TF.rds")
write.csv(yellowallgene_TF, file = "WGCNA/Higado_codificantes/yellowallgene_TF.csv", row.names = F)


# Se extraen las aristas de los TFs
TF_all_edges = CytoscapeInput_edges_yellow[(CytoscapeInput_edges_yellow$fromNode %in% yellowallgene_TF$gene_id) | (CytoscapeInput_edges_yellow$toNode %in% yellowallgene_TF$gene_id), ]
dim(TF_all_edges)  
## 12095 edges with above TFs

head(TF_all_edges)

TF_edgesall_gene = c(TF_all_edges$fromNode, TF_all_edges$toNode)
length(TF_edgesall_gene) 
## 24190

head(TF_edgesall_gene)
TF_edges_geneall_uniq = unique(TF_edgesall_gene)
length(TF_edges_geneall_uniq) 
## 901 genes with above TFs


# TFs que interactúan con CYP2D6.
CYP2D6_TF_edgesall = TF_all_edges[(TF_all_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edgesall) 
## 8 TFs

# Se ordenan de mayor a menor weight
CYP2D6_TF_edgesall = CYP2D6_TF_edgesall[order(CYP2D6_TF_edgesall$weight, decreasing = T), ]
head(CYP2D6_TF_edgesall)

# Se generan los nodos
CYP2D6_TF_nodesall_ids = unique(ifelse(
  CYP2D6_TF_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode))
length(CYP2D6_TF_nodesall_ids)
# 8 nodos

CYP2D6_TF_nodesall = yellow_geneinfo[match(CYP2D6_TF_nodesall_ids, yellow_geneinfo$gene_id), ]
CYP2D6_TF_nodesall$type = rep("humanTF", nrow(CYP2D6_TF_nodesall))
dim(CYP2D6_TF_nodesall) 
# 8 7

# Se extrae la fila donde está CYP2D6
CYP2D6 = yellow_geneinfo[match(c("CYP2D6"), yellow_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"
CYP2D6

# Se une la base de los TFs con CYP2D6 para los nodos
CYP2D6_TF_nodesall = rbind(CYP2D6, CYP2D6_TF_nodesall)
head(CYP2D6_TF_nodesall)
dim(CYP2D6_TF_nodesall) 
## 9 genes

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


if(F)
{
  # Se guardan las aristas
  saveRDS(CYP2D6_TF_edgesall, file = "WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.rds")
  write.csv(CYP2D6_TF_edgesall, file = "WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.csv", row.names = F)
  write.table(CYP2D6_TF_edgesall,
              file =  "WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
  
  
  # Se guardan los nodos
  saveRDS(CYP2D6_TF_nodesall, file = "WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds")
  write.csv(CYP2D6_TF_nodesall, file = "WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.csv", row.names = F)
  write.table(CYP2D6_TF_nodesall,
              file =  "WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
}




### Para los HUBgenes
table(yellow_hubgeneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 5 TFs

TF = intersect(yellow_hubgeneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# "CEBPZ"   "TAX1BP1" "NR1H3"   "ZNF76"   "ZBTB48" 

yellowhubgene_TF = yellow_hubgeneinfo[match(TF, yellow_hubgeneinfo$org.Hs.eg.db_Symbol), ]
yellowhubgene_TF$type = rep("humanTF", nrow(yellowhubgene_TF))
dim(yellowhubgene_TF) 
# 5 7

head(yellowhubgene_TF)

saveRDS(yellowhubgene_TF, file = "WGCNA/Higado_codificantes/yellowhubgene_TF.rds")
write.csv(yellowhubgene_TF, file = "WGCNA/Higado_codificantes/yellowhubgene_TF.csv", row.names = F)



TF_edges = CytoscapeInput_edges_yellow[(CytoscapeInput_edges_yellow$fromNode %in% yellowhubgene_TF$gene_id) | (CytoscapeInput_edges_yellow$toNode %in% yellowhubgene_TF$gene_id), ]
dim(TF_edges)  
## 4933 edges with above TFs

head(TF_edges)

TF_edges_gene = c(TF_edges$fromNode, TF_edges$toNode)
length(TF_edges_gene) 
## 9866

head(TF_edges_gene)
TF_edges_gene_uniq = unique(TF_edges_gene)
length(TF_edges_gene_uniq) 
## 994 genes with above TFs

CYP2D6_TF_edges = TF_edges[(TF_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edges) 
## 5 TFs

CYP2D6_TF_edges = CYP2D6_TF_edges[order(CYP2D6_TF_edges$weight, decreasing = T), ]
head(CYP2D6_TF_edges)



### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


if(F)
{
  saveRDS(CYP2D6_TF_edges, file = "WGCNA/Higado_codificantes/CYP2D6_TF_edegs_yellow.rds")
  write.csv(CYP2D6_TF_edges, file = "WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellow.csv", row.names = F)
}

## A partir de aquí se hacía la unión con los dataset de de lncRNAs y miRNAs pero
# en este caso esos dataset no existen porque aquí se analizaron solo los
# genes codificantes de proteínas.

### Para todos los genes

# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
CYP2D6_TF_nodesall = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds")

dim(CYP2D6_TF_nodesall)
# 9 genes

CYP2D6_TF_edgesall = read.table("WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellowall.txt",
                             sep = "\t",
                             header = TRUE)
dim(CYP2D6_TF_edgesall)
# 8 aristas

nodes_liver_weight = CYP2D6_TF_nodesall

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se identifica al regulador en cada arista sin importar su posición
edge_regulator_ids = ifelse(
  CYP2D6_TF_edgesall$fromNode == cyp2d6_id,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode
)

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_edgesall$weight[
  match(nodes_liver_weight$gene_id, edge_regulator_ids)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_edgesall$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight))
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Higado_codificantes/CYP2D6_TF_nodesweight_yellowall.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)


# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edgesall$weight)
# Min.      1st Qu.   Median    Mean      3rd Qu.    Max. 
# 0.05958   0.06129   0.07022   0.07118   0.07465    0.09722  


# Para los HUBgenes
dim(CYP2D6_TF_edges)
# 5 aristas

if(F)
{
  write.table(CYP2D6_TF_edges,
              file =  "WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellow.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
}

# Se extrae la fila donde está CYP2D6
CYP2D6 = yellow_geneinfo[match(c("CYP2D6"), yellow_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
dim(yellowhubgene_TF) 
## 5 genes
## 5 TFs


# Se une la base de los TFs con CYP2D6 para los nodos
yellowhubgene_TF_CYP2D6 = rbind(CYP2D6, yellowhubgene_TF)
head(yellowhubgene_TF_CYP2D6)
dim(yellowhubgene_TF_CYP2D6) 
## 6 genes


saveRDS(yellowhubgene_TF_CYP2D6, file = "WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.rds")
write.csv(yellowhubgene_TF_CYP2D6, file =  "WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.csv", row.names = F)
write.table(yellowhubgene_TF_CYP2D6,
            file = "WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
yellowhubgene_TF_CYP2D6 = read.table(file = "WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.txt",
                                          sep = "\t",
                                          header = TRUE)
dim(yellowhubgene_TF_CYP2D6)
# 6 genes

CYP2D6_TF_edges = read.table("WGCNA/Higado_codificantes/CYP2D6_TF_edges_yellow.txt",
                                    sep = "\t",
                                    header = TRUE)
dim(CYP2D6_TF_edges)
# 5 aristas

nodes_liver_weight = yellowhubgene_TF_CYP2D6

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_edges$weight[
  match(nodes_liver_weight$gene_id, CYP2D6_TF_edges$fromNode)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_edges$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight))
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Higado_codificantes/CYP2D6_TF_nodesweight_yellow.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)





# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edges$weight)
# Min.      1st Qu.   Median    Mean      3rd Qu.    Max. 
# 0.05958   0.06004   0.07408   0.07345   0.07634    0.09722  
 

#---------------------Anotación de todos los tipos de genes---------------------
# Para todos los genes
CYP2D6_TF_nodesall = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds")

dim(CYP2D6_TF_nodesall) 
# 9 TFs

head(CYP2D6_TF_nodesall)


library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid)) 
## 9 genes have entrezid


GO = enrichGO(gene = CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 270


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# "NR1H3"   "TAX1BP1" "LYAR"    "CYP2D6"  "ZNF358"  "ZNF76"   "ZBTB48"  "CEBPZ"  


KEGG = enrichKEGG(gene = CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 12

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 4 genes 

KEGG_geneID_uniq 
# "ZNF76"   "CYP2D6"  "NR1H3"   "TAX1BP1"

# Aquí no se hace una selección estratificada de TFs debido a que la red por si
# misma se hizo más pequeña.




# Para los HUBgenes
yellowhubgene_TF = readRDS("WGCNA/Higado_codificantes/yellowhubgene_TF.rds")

dim(yellowhubgene_TF) 
# 5 TFs

head(yellowhubgene_TF)





library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(yellowhubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 6 genes have entrezid


GO = enrichGO(gene = yellowhubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 234


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# "NR1H3"   "TAX1BP1" "CYP2D6"  "ZNF76"   "ZBTB48"  "CEBPZ" 


KEGG = enrichKEGG(gene = yellowhubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 12

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 4 genes 

KEGG_geneID_uniq 
# "ZNF76"   "CYP2D6"  "NR1H3"   "TAX1BP1"

# Aquí no se hace una selección estratificada de TFs debido a que la red por si
# misma se hizo más pequeña.


#-------------------------Obtener la matriz de expresión------------------------
### Para todos los genes
# Se carga la base que tiene incluido a CYP2D6
CYP2D6_TF_nodesall = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds")
dim(CYP2D6_TF_nodesall) 
## 9  genes 
table(CYP2D6_TF_nodesall$type)
## 8 TFs
## 1 CYP2D6



head(CYP2D6_TF_nodesall)

Liver_coding_exprs = readRDS("Bases de datos/Liver_adjust_coding.rds")
dim(Liver_coding_exprs) 
## 15863 213

Liver_coding_exprs[1:3, 1:3]
Liver_coding_exprs = t(Liver_coding_exprs) 
Liver_coding_exprs[1:3, 1:3]



### Para los genes HUB
# Se carga la base que tiene incluido a CYP2D6
yellowhubgene_TF_CYP2D6 = readRDS("WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.rds")
dim(yellowhubgene_TF_CYP2D6) 
## 6  genes 
table(yellowhubgene_TF_CYP2D6$type)
## 5 TFs
## 1 CYP2D6



head(yellowhubgene_TF_CYP2D6)

Liver_coding_exprs = readRDS("Bases de datos/Liver_adjust_coding.rds")
dim(Liver_coding_exprs) 
## 15863 213

Liver_coding_exprs[1:3, 1:3]
Liver_coding_exprs = t(Liver_coding_exprs) 
Liver_coding_exprs[1:3, 1:3]


#------------- get all genes exp matrix co-expressed with CYP2D6 ---------------
### Para todos los genes
TF_gene = CYP2D6_TF_nodesall[CYP2D6_TF_nodesall$type == "humanTF", ]
TF_gene 
## 8 TFs

yellowallgene_TF_exprs = Liver_coding_exprs[, match(TF_gene$gene_id, colnames(Liver_coding_exprs))]
dim(yellowallgene_TF_exprs) 
## 213 8

yellowallgene_TF_exprs[1:3, ]
colnames(yellowallgene_TF_exprs)
colnames(yellowallgene_TF_exprs) = yellowallgene_TF_CYP2D6$Description[match(colnames(yellowallgene_TF_exprs),   
                                                                             yellowallgene_TF_CYP2D6$gene_id)] 
colnames(yellowallgene_TF_exprs)

# "NR1H3"   "ZNF76"   "ZBTB48"  "ZNF18"   "ZNF358"  "LYAR"    "CEBPZ"   "TAX1BP1"


CYP2D6_gene = yellowallgene_TF_CYP2D6[yellowallgene_TF_CYP2D6$Description == "CYP2D6", ]
CYP2D6_gene 

yellow_CYP2D6_exprs = Liver_coding_exprs[, match(CYP2D6_gene$gene_id, colnames(Liver_coding_exprs))]
length(yellow_CYP2D6_exprs) 
## 213
head(yellow_CYP2D6_exprs)

yellow_CYP2D6_exprs = data.frame(yellow_CYP2D6_exprs) 
head(yellow_CYP2D6_exprs)

colnames(yellow_CYP2D6_exprs) = "CYP2D6"
head(yellow_CYP2D6_exprs)

### integration of exp matrix
yellowallgene_TF_CYP2D6_exprs = cbind(CYP2D6 = yellow_CYP2D6_exprs,
                                      yellowallgene_TF_exprs)





dim(yellowallgene_TF_CYP2D6_exprs)  
## 213 9


colnames(yellowallgene_TF_CYP2D6_exprs)

# "CYP2D6"  "NR1H3"   "ZNF76"   "ZBTB48"  "ZNF18"   "ZNF358"  "LYAR"    "CEBPZ"   "TAX1BP1"

saveRDS(yellowallgene_TF_CYP2D6_exprs, file = "Bases de datos/yellowallgene_TF_CYP2D6_exprs_liver_coding.rds")


### Para los HUBgenes
TF_gene = yellowhubgene_TF_CYP2D6[yellowhubgene_TF_CYP2D6$type == "humanTF", ]
TF_gene 
## 5 TFs

yellowhubgene_TF_exprs = Liver_coding_exprs[, match(TF_gene$gene_id, colnames(Liver_coding_exprs))]
dim(yellowhubgene_TF_exprs) 
## 213 5

yellowhubgene_TF_exprs[1:3, ]
colnames(yellowhubgene_TF_exprs)
colnames(yellowhubgene_TF_exprs) = yellowhubgene_TF_CYP2D6$Description[match(colnames(yellowhubgene_TF_exprs),   
                                                                                yellowhubgene_TF_CYP2D6$gene_id)] 
colnames(yellowhubgene_TF_exprs)

# "CEBPZ"   "TAX1BP1" "NR1H3"   "ZNF76"   "ZBTB48" 


CYP2D6_gene = yellowhubgene_TF_CYP2D6[yellowhubgene_TF_CYP2D6$Description == "CYP2D6", ]
CYP2D6_gene 

yellow_CYP2D6_exprs = Liver_coding_exprs[, match(CYP2D6_gene$gene_id, colnames(Liver_coding_exprs))]
length(yellow_CYP2D6_exprs) 
## 213
head(yellow_CYP2D6_exprs)

yellow_CYP2D6_exprs = data.frame(yellow_CYP2D6_exprs) 
head(yellow_CYP2D6_exprs)

colnames(yellow_CYP2D6_exprs) = "CYP2D6"
head(yellow_CYP2D6_exprs)

### integration of exp matrix
yellowhubgene_TF_CYP2D6_exprs = cbind(CYP2D6 = yellow_CYP2D6_exprs,
                                           yellowhubgene_TF_exprs)





dim(yellowhubgene_TF_CYP2D6_exprs)  
## 213 6


colnames(yellowhubgene_TF_CYP2D6_exprs)

# "CYP2D6"  "CEBPZ"   "TAX1BP1" "NR1H3"   "ZNF76"   "ZBTB48" 

saveRDS(yellowhubgene_TF_CYP2D6_exprs, file = "Bases de datos/yellowhubgene_TF_CYP2D6_exprs_liver_coding.rds")

#--------------Exportar a SPSS para análisis de regresión-----------------------
# Aquí la exportación no se hace después del análisis de Bonferroni, porque no
# hay más de 80 genes, por lo que no se tienen que preseleccionar los mejores
# 80.

### Para todos los genes
yellowallgene_TF_CYP2D6_exprs = readRDS("Bases de datos/yellowallgene_TF_CYP2D6_exprs_liver_coding.rds")
dim(yellowallgene_TF_CYP2D6_exprs)
#  213   9

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = yellowallgene_TF_CYP2D6_exprs

# Se limpian los nombres de las columnas para que haya compatibilidad estricta
# con SPSS. Se reemplazan los guiones por guiones bajos y se asegura que no 
# inicien con caracteres no válidos.

colnames(df_spss) = gsub("-", "_", colnames(df_spss))
colnames(df_spss) = make.names(colnames(df_spss), unique = TRUE)

# Se asegura que CYP2D6 mantenga su nombre exacto
colnames(df_spss)[1] = "CYP2D6"

# Se asegura que sea un dataframe con variables numéricas
df_spss = as.data.frame(df_spss)

dim(df_spss)
# 213 muestras en fila y 9 genes en columnas

df_spss[1:3, 1:6]

# Se exporta a formato nativo de SPSS (.sav)
write_sav(df_spss, "Regresion por pasos/Higado_codificantes/Higado_codificantes_yellowall.sav")

write.csv(df_spss, "Regresion por pasos/Higado_codificantes/Higado_codificantes_yellowall.csv")


### Para los HUBgenes
yellowhubgene_TF_CYP2D6_exprs = readRDS("Bases de datos/yellowhubgene_TF_CYP2D6_exprs_liver_coding.rds")

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = yellowhubgene_TF_CYP2D6_exprs

# Se limpian los nombres de las columnas para que haya compatibilidad estricta
# con SPSS. Se reemplazan los guiones por guiones bajos y se asegura que no 
# inicien con caracteres no válidos.

colnames(df_spss) = gsub("-", "_", colnames(df_spss))
colnames(df_spss) = make.names(colnames(df_spss), unique = TRUE)

# Se asegura que CYP2D6 mantenga su nombre exacto
colnames(df_spss)[1] = "CYP2D6"

# Se asegura que sea un dataframe con variables numéricas
df_spss = as.data.frame(df_spss)

dim(df_spss)
# 213 muestras en fila y 6 genes en columnas

df_spss[1:3, 1:6]

# Se exporta a formato nativo de SPSS (.sav)
write_sav(df_spss, "Regresion por pasos/Higado_codificantes/Higado_codificantes_yellow.sav")

write.csv(df_spss, "Regresion por pasos/Higado_codificantes/Higado_codificantes_yellow.csv")


#-----------------------------Análisis de relación------------------------------
# En esta parte del código se determina la correlación biológica y la magnitud 
# estadística de cada interacción usando bicor.

# Debido a que hay muchos genes, si se imprime el texto en todas las celdas se 
# hará ilegible.

# Se calcula bicor y los p-valores sobre la matríz de los genes

### Para todos los genes
library(WGCNA)

dat_bicor = bicorAndPvalue(yellowallgene_TF_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se crea un vector directo de correlación de CYP2D6 vs todos los reguladores

cyp2d6_cors = correlations["CYP2D6", ]
cyp2d6_pvals = p_values["CYP2D6", ]

cyp2d6_summary = data.frame(
  Gene = names(cyp2d6_cors),
  Bicor = cyp2d6_cors,
  pvalue = cyp2d6_pvals,
  Effect = ifelse(cyp2d6_cors > 0,
                  "Possitive (Activator)",
                  "Negative (Repressor)")
)
cyp2d6_summary = cyp2d6_summary[order(cyp2d6_summary$Bicor, decreasing = TRUE), ]

# Se guarda la cuantificación

write.csv(cyp2d6_summary, 
          file = "WGCNA/Higado_codificantes/CYP2D6_regulators_bicor_pvalues_allyellow.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Higado_codificantes/CYP2D6_regulatory_heatmap_allyellow.png",
    width = 12,
    height = 11,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(yellowallgene_TF_CYP2D6_exprs),
  yLabels = colnames(yellowallgene_TF_CYP2D6_exprs),
  ySymbols = colnames(yellowallgene_TF_CYP2D6_exprs),
  colorLabels = FALSE, 
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.lab = 0.8,
  cex.main = 1.1,
  xLabelsAngle = 90,
  zlim = c(-1, 1),
  main = "CYP2D6 Regulatory Subnetwork (Biweight Midcorrelation)"
)

dev.off()



### Para los HUBgenes
library(WGCNA)

dat_bicor = bicorAndPvalue(yellowhubgene_TF_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se crea un vector directo de correlación de CYP2D6 vs todos los reguladores

cyp2d6_cors = correlations["CYP2D6", ]
cyp2d6_pvals = p_values["CYP2D6", ]

cyp2d6_summary = data.frame(
  Gene = names(cyp2d6_cors),
  Bicor = cyp2d6_cors,
  pvalue = cyp2d6_pvals,
  Effect = ifelse(cyp2d6_cors > 0,
                  "Possitive (Activator)",
                  "Negative (Repressor)")
)
cyp2d6_summary = cyp2d6_summary[order(cyp2d6_summary$Bicor, decreasing = TRUE), ]

# Se guarda la cuantificación

write.csv(cyp2d6_summary, 
          file = "WGCNA/Higado_codificantes/CYP2D6_regulators_bicor_pvalues.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Higado_codificantes/CYP2D6_regulatory_heatmap.png",
    width = 12,
    height = 11,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(yellowhubgene_TF_CYP2D6_exprs),
  yLabels = colnames(yellowhubgene_TF_CYP2D6_exprs),
  ySymbols = colnames(yellowhubgene_TF_CYP2D6_exprs),
  colorLabels = FALSE, 
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.lab = 0.8,
  cex.main = 1.1,
  xLabelsAngle = 90,
  zlim = c(-1, 1),
  main = "CYP2D6 Regulatory Subnetwork (Biweight Midcorrelation)"
)

dev.off()

#-------------------------Corrección de Bonferroni------------------------------
### Para todos los genes
library(WGCNA)

yellowallgene_TF_CYP2D6_exprs = readRDS("Bases de datos/yellowallgene_TF_CYP2D6_exprs_liver_coding.rds")
dim(yellowallgene_TF_CYP2D6_exprs)
# 213  9

CYP2D6_TF_nodesall = readRDS("WGCNA/Higado_codificantes/CYP2D6_TF_nodes_yellowall.rds") 
dim(CYP2D6_TF_nodesall)
# 9 7

dat_bicor = bicorAndPvalue(yellowallgene_TF_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se extraen las correlaciones contra CYP2D6, excluyendo a CYP2D6
regulators = setdiff(colnames(correlations), "CYP2D6")
m_test = length(regulators) 
print(m_test) # 8 correlaciones sin CYP2D6


cyp2d6_cors = correlations["CYP2D6", regulators]
cyp2d6_pvals = p_values["CYP2D6", regulators]

bonferroni_cutoff = 0.05/ m_test
bonferroni_cutoff # 0.00625


# Se cruzan los metadatos
idx_nodes = match(regulators, CYP2D6_TF_nodesall$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = CYP2D6_TF_nodesall$ENSEMBL[idx_nodes],
  Regulator_type = CYP2D6_TF_nodesall$type[idx_nodes],
  Gene = regulators,
  Bicor = cyp2d6_cors, 
  pvalue_raw = cyp2d6_pvals,
  pvalue_bonferroni = p.adjust(cyp2d6_pvals, method = "bonferroni"),
  Sig_Bonferroni = cyp2d6_pvals < bonferroni_cutoff, # TRUE si pval_raw < 0.001 
  Table_S2 = paste0(signif(cyp2d6_cors, 2), " (", signif(cyp2d6_pvals, 1), ")"),
  Effect = ifelse(cyp2d6_cors > 0, "Positive (Activator)", "Negative (Repressor)"),
  row.names = NULL
)

# Se ordenan primero los lncRNA
cyp2d6_summary_bonferroni = cyp2d6_summary_bonferroni[order(cyp2d6_summary_bonferroni$Regulator_type == "humanTF",
                                                            cyp2d6_summary_bonferroni$pvalue_raw), ]

# Resumen
print(table(Tipo = cyp2d6_summary_bonferroni$Regulator_type, Significativo_Bonferroni = cyp2d6_summary_bonferroni$Sig_Bonferroni))

# Se guarda la tabla
write.csv(cyp2d6_summary_bonferroni,
          file = "Correccion_bonferroni/Tabla_higado_codificantes_yellowall.csv",
          row.names = FALSE)



### Para lod HUBgenes
library(WGCNA)

yellowhubgene_TF_CYP2D6_exprs = readRDS("Bases de datos/yellowhubgene_TF_CYP2D6_exprs_liver_coding.rds")
dim(yellowhubgene_TF_CYP2D6_exprs)
# 213  6

yellowhubgene_TF_CYP2D6_nodes = readRDS("WGCNA/Higado_codificantes/yellowhubgene_TF_CYP2D6.rds") 
dim(yellowhubgene_TF_CYP2D6_nodes)
# 6 7

dat_bicor = bicorAndPvalue(yellowhubgene_TF_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se extraen las correlaciones contra CYP2D6, excluyendo a CYP2D6
regulators = setdiff(colnames(correlations), "CYP2D6")
m_test = length(regulators) 
print(m_test) # 5 correlaciones sin CYP2D6


cyp2d6_cors = correlations["CYP2D6", regulators]
cyp2d6_pvals = p_values["CYP2D6", regulators]

bonferroni_cutoff = 0.05/ m_test

# Se cruzan los metadatos
idx_nodes = match(regulators, yellowhubgene_TF_CYP2D6_nodes$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = yellowhubgene_TF_CYP2D6_nodes$ENSEMBL[idx_nodes],
  Regulator_type = yellowhubgene_TF_CYP2D6_nodes$type[idx_nodes],
  Gene = regulators,
  Bicor = cyp2d6_cors, 
  pvalue_raw = cyp2d6_pvals,
  pvalue_bonferroni = p.adjust(cyp2d6_pvals, method = "bonferroni"),
  Sig_Bonferroni = cyp2d6_pvals < bonferroni_cutoff, # TRUE si pval_raw < 0.001 
  Table_S2 = paste0(signif(cyp2d6_cors, 2), " (", signif(cyp2d6_pvals, 1), ")"),
  Effect = ifelse(cyp2d6_cors > 0, "Positive (Activator)", "Negative (Repressor)"),
  row.names = NULL
)

# Se ordenan primero los lncRNA
cyp2d6_summary_bonferroni = cyp2d6_summary_bonferroni[order(cyp2d6_summary_bonferroni$Regulator_type == "humanTF",
                                                            cyp2d6_summary_bonferroni$pvalue_raw), ]

# Resumen
print(table(Tipo = cyp2d6_summary_bonferroni$Regulator_type, Significativo_Bonferroni = cyp2d6_summary_bonferroni$Sig_Bonferroni))

# Se guarda la tabla
write.csv(cyp2d6_summary_bonferroni,
          file = "Correccion_bonferroni/Tabla_higado_codificantes_yellow.csv",
          row.names = FALSE)


#---------------------------------Intestino-------------------------------------
# Carga de los datos a anotar

blue_geneinfo = readRDS("Enriquecimiento/Intestino_codificantes/blue_geneinfo_ID_transform.rds") 
dim(blue_geneinfo) 
## 3819 genes

head(blue_geneinfo)
fivenum(abs(blue_geneinfo$kME)) # 0.2998435 - 0.9796402

blue_hubgeneinfo = readRDS("WGCNA/Intestino_codificantes/blue_hubgene_info.rds")
dim(blue_hubgeneinfo) 
## 1331 genes

head(blue_hubgeneinfo)
blue_hubgeneinfo = blue_geneinfo[match(blue_hubgeneinfo$gene_id, blue_geneinfo$gene_id),]
dim(blue_hubgeneinfo) 
# 1331 genes

head(blue_hubgeneinfo)

# Se verifica que el valor mínimo sea de 0.8 como el punto de corte establecido.
min(abs(blue_hubgeneinfo$kME)) # 0.8000064



CytoscapeInput_edges_blue = read.table("WGCNA/Intestino_codificantes/CytoscapeInput-edges-blue.txt", header = T)
CytoscapeInput_nodes_blue = read.table("WGCNA/Intestino_codificantes/CytoscapeInput-nodes-blue.txt", sep = "\t", header = T)

#Actualizar a partir de aquí

dim(CytoscapeInput_edges_blue) 
## 4474454        6

head(CytoscapeInput_edges_blue)
dim(CytoscapeInput_nodes_blue) 
## 3818 3

head(CytoscapeInput_nodes_blue)
fivenum(CytoscapeInput_edges_blue$weight) 
## 0.05-0.4169221

CYP2D6_info = CytoscapeInput_nodes_blue[match("CYP2D6", CytoscapeInput_nodes_blue$altName), ] 
CYP2D6_info
#                nodeName      altName     nodeAttr.nodesPresent...
# 3660 ENSG00000100197.23       CYP2D6                         blue



#----------------- get genes directly co-expressed with CY2D6 ------------------
### Para todos los genes
blue_allgene_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blue_geneinfo$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blue_geneinfo$gene_id), ]
dim(blue_allgene_edges)  
## 4474454 edges

head(blue_allgene_edges)

saveRDS(blue_allgene_edges, file = "WGCNA/Intestino_codificantes/blue_allgene_edges.rds")
write.csv(blue_allgene_edges, file ="WGCNA/Intestino_codificantes/blue_allgene_edges.csv", row.names = F)


# Se calculan todas las aristas con CYP2D6
CYP2D6_allgene_edges = blue_allgene_edges[(blue_allgene_edges$fromNode %in% CYP2D6_info$nodeName) | (blue_allgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_allgene_edges) 
# 3490 genes



CYP2D6_allgene_edges = CYP2D6_allgene_edges[order(CYP2D6_allgene_edges$weight, decreasing = T), ]
head(CYP2D6_allgene_edges)



saveRDS(CYP2D6_allgene_edges, file = "WGCNA/Intestino_codificantes/CYP2D6_allgene_edges_blue.rds")
write.csv(CYP2D6_allgene_edges, file =  "WGCNA/Intestino_codificantes/CYP2D6_allgene_edges_blue.csv", row.names = F)




### Para los HUBgenes
blue_hubgene_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blue_hubgeneinfo$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blue_hubgeneinfo$gene_id), ]
dim(blue_hubgene_edges)  
## 1784919 edges

head(blue_hubgene_edges)

saveRDS(blue_hubgene_edges, file = "WGCNA/Intestino_codificantes/blue_hubgene_edges.rds")
write.csv(blue_hubgene_edges, file ="WGCNA/Intestino_codificantes/blue_hubgene_edges.csv", row.names = F)

CYP2D6_hubgene_edges = blue_hubgene_edges[(blue_hubgene_edges$fromNode %in% CYP2D6_info$nodeName) | (blue_hubgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_hubgene_edges) 
# 766 genes

CYP2D6_hubgene_edges = CYP2D6_hubgene_edges[order(CYP2D6_hubgene_edges$weight, decreasing = T), ]
head(CYP2D6_hubgene_edges)



saveRDS(CYP2D6_hubgene_edges, file = "WGCNA/Intestino_codificantes/CYP2D6_hubgene_edges_blue.rds")
write.csv(CYP2D6_hubgene_edges, file =  "WGCNA/Intestino_codificantes/CYP2D6_hubgene_edges_blue.csv", row.names = F)


#------------------------------Obtener todos los TFs----------------------------
### Para todos los genes
table(blue_geneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 391 TFs

TF = intersect(blue_geneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# [1] "OVOL1"     "OVOL2"     "NR5A2"     "HNF1A"     "MYRFL"     "ESRRA"     "IRF6"      "FOXA1"    
# [9] "GRHL2"     "HNF1B"     "GATA5"     "BARX2"     "VDR"       "MNX1"      "ISX"       "SATB2"    
# [17] "MLX"       "NR1H4"     "HNF4A"     "NR1I2"     "TOX3"      "FOXA3"     "HNF4G"     "CREB3L1"  
# [25] "ATOH1"     "MYRF"      "SPDEF"     "KLF5"      "CDX2"      "GATA6"     "HES2"      "FEV"      
# [33] "CDX1"      "SP6"       "EHF"       "CEBPA"     "RFX6"      "NEUROD1"   "FOXH1"     "ELF3"     
# [41] "YBX2"      "CREB3L3"   "RORC"      "FOXA2"     "ZNF440"    "ARX"       "ZNF552"    "POU5F1"   
# [49] "PLAGL2"    "NR0B2"     "MXD1"      "TFCP2L1"   "PAX6"      "HMGB3"     "MYCL"      "FOXD1"    
# [57] "MLXIPL"    "FOXD2"     "ETV7"      "SOX9"      "RREB1"     "ZNF711"    "NR2F6"     "NKX2-2"   
# [65] "HOXD1"     "ZNF3"      "LBX2"      "ZNF165"    "MAF"       "GFI1B"     "ST18"      "HOXA1"    
# [73] "ASCL2"     "POU2F3"    "HOXB9"     "ISL1"      "PAX4"      "INSM1"     "PAX8"      "MYB"      
# [81] "GPBP1L1"   "CREB3L4"   "ZNF888"    "OSR2"      "DACH1"     "ZNF91"     "ZNF513"    "ETS2"     
# [89] "BATF2"     "HES6"      "BHLHA15"   "XBP1"      "NEUROG3"   "FOXP4"     "MESP2"     "NR1H3"    
# [97] "MYCN"      "ETV4"      "ZSCAN5A"   "ZBED1"     "ZNF69"     "RBCK1"     "HOXA11"    "PRDM10"   
# [105] "ZNF837"    "ZNF672"    "NFXL1"     "ATF5"      "TBX6"      "ZNF730"    "ZBTB21"    "PURA"     
# [113] "ZSCAN22"   "ZNF669"    "ZNF8"      "HESX1"     "ZNF114"    "ZNF574"    "ZNF473"    "ZNF616"   
# [121] "POU3F1"    "ZNF232"    "CEBPZ"     "ZNF625"    "ZNF30"     "ZNF878"    "HIVEP1"    "THAP5"    
# [129] "HIVEP3"    "ZFX"       "SMARCAL1"  "ZNF407"    "SMAD4"     "GATAD1"    "ZNF624"    "ZNF670"   
# [137] "ZNF514"    "GABPB2"    "ZNF143"    "ZNF558"    "PINX1"     "ZNF534"    "ZNF500"    "TBX1"     
# [145] "ZNF322"    "HBP1"      "ZNF460"    "ZNF572"    "HES7"      "MIDEAS"    "FOXS1"     "ZNF607"   
# [153] "ZNF222"    "ZNF398"    "AFF4"      "NR1D2"     "ZNF805"    "TFCP2"     "ZSCAN32"   "ZNF511"   
# [161] "ZNF23"     "ZNF181"    "TERF2"     "ZNF718"    "JUNB"      "ELK1"      "THAP2"     "ZNF627"   
# [169] "THAP3"     "ZNF230"    "TCF25"     "ZNF275"    "TSC22D2"   "ZNF133"    "ZNF879"    "ZNF865"   
# [177] "ZNF641"    "ZNF691"    "ZNF449"    "RFX8"      "ZNF442"    "BHLHE40"   "YY1"       "ISL2"     
# [185] "THAP7"     "ZNF772"    "ZNF746"    "ZNF227"    "ZNF547"    "ZNF484"    "TWIST1"    "HOXD10"   
# [193] "GTF2IRD2"  "SMARCC2"   "ZNF618"    "GTF2I"     "ZNF597"    "CREBL2"    "ZBTB49"    "ZFP92"    
# [201] "IKZF2"     "ZBTB39"    "ZNF780B"   "REST"      "ZBTB41"    "ZNF2"      "ZNF585B"   "ZNF263"   
# [209] "ZKSCAN2"   "ZNF836"    "FOXI2"     "ZNF319"    "ZNF573"    "ZBTB46"    "EGR2"      "HIVEP2"   
# [217] "GCFC2"     "RORA"      "ZKSCAN3"   "ZBTB2"     "ZNF732"    "PIAS2"     "ZNF404"    "ZNF528"   
# [225] "ZNF846"    "ZNF37A"    "ZNF256"    "TBX19"     "L3MBTL1"   "ZNF264"    "ZNF260"    "NRF1"     
# [233] "ZNF599"    "TP63"      "FOXK1"     "ZNF652"    "ZNF385A"   "ZNF83"     "ZFAT"      "ZNF595"   
# [241] "ZNF48"     "PBRM1"     "ZNF461"    "ZSCAN12"   "RLF"       "UBP1"      "AHCTF1"    "ZNF567"   
# [249] "NR2F1"     "ZKSCAN7"   "ZNF281"    "ZNF236"    "PHTF1"     "ZNF383"    "ZFP69"     "ZNF585A"  
# [257] "ZNF773"    "ZNF10"     "SON"       "ZNF280C"   "RBPJ"      "EGR3"      "ZNF527"    "HIC1"     
# [265] "ZEB2"      "GTF2IRD2B" "ZNF891"    "ZNF777"    "FOXO1"     "IKZF4"     "ZNF709"    "ZNF160"   
# [273] "ZNF790"    "ZXDA"      "ZNF467"    "NR2C1"     "ZNF580"    "MGA"       "ZFP30"     "ZNF239"   
# [281] "ZNF391"    "MEOX1"     "ZXDB"      "ZNF354B"   "ZNF248"    "ZNF549"    "GZF1"      "MTA1"     
# [289] "ZNF660"    "ZNF177"    "ZNF343"    "SOX8"      "ZNF84"     "ZBTB26"    "ZNF766"    "ZNF74"    
# [297] "ZNF117"    "RORB"      "ZNF609"    "ZNF571"    "ZNF512B"   "NR3C1"     "ZNF136"    "CIZ1"     
# [305] "ZNF829"    "ZNF880"    "ZBTB20"    "ZNF835"    "MEF2D"     "ZNF302"    "ESR1"      "ZZZ3"     
# [313] "ZNF14"     "ZNF614"    "ZNF337"    "ZNF793"    "ZNF559"    "ZNF304"    "ZNF17"     "ZNF354A"  
# [321] "SLC2A4RG"  "PRRX1"     "PRDM11"    "ZNF146"    "CIC"       "KLF2"      "ZNF639"    "ZNF331"   
# [329] "ATF2"      "ZNF566"    "ELF2"      "ZNF420"    "ZNF333"    "THYN1"     "ZNF70"     "FOXP1"    
# [337] "ZSCAN26"   "ZNF287"    "MECP2"     "ZNF362"    "FOXJ2"     "ZNF543"    "MAF1"      "ZNF445"   
# [345] "ARID5A"    "EBF1"      "ZNF665"    "ZNF582"    "KLF8"      "ZNF142"    "ZNF273"    "AEBP2"    
# [353] "ZNF329"    "RELA"      "ZNF519"    "TCFL5"     "ZNF134"    "ZNF418"    "ELK3"      "ZNF286A"  
# [361] "ZNF354C"   "TTF1"      "SOX12"     "ZSCAN18"   "HSF2"      "ZNF208"    "ZNF510"    "CNBP"     
# [369] "RARG"      "HLX"       "PIAS3"     "ZFP82"     "ZNF626"    "ZNF569"    "HSF1"      "PURB"     
# [377] "ZNF568"    "HOXC4"     "ZNF32"     "ZBTB10"    "ZNF496"    "ZNF853"    "BBX"       "ZNF382"   
# [385] "ZFP36L1"   "TRPS1"     "ZNF532"    "PRDM8"     "SETBP1"    "ZBTB4"     "JAZF1" 

blueallgene_TF = blue_geneinfo[match(TF, blue_geneinfo$org.Hs.eg.db_Symbol), ]
blueallgene_TF$type = rep("humanTF", nrow(blueallgene_TF))
dim(blueallgene_TF) 
# 391 7

head(blueallgene_TF)

saveRDS(blueallgene_TF, file = "WGCNA/Intestino_codificantes/blueallgene_TF.rds")
write.csv(blueallgene_TF, file = "WGCNA/Intestino_codificantes/blueallgene_TF.csv", row.names = F)



TF_all_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blueallgene_TF$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blueallgene_TF$gene_id), ]
dim(TF_all_edges)  
## 806450 edges with above TFs

head(TF_all_edges)

TF_edgesall_gene = c(TF_all_edges$fromNode, TF_all_edges$toNode)
length(TF_edgesall_gene) 
## 1612900

head(TF_edgesall_gene)
TF_edges_geneall_uniq = unique(TF_edgesall_gene)
length(TF_edges_geneall_uniq) 
## 3814 genes with above TFs


# Todos los genes que interactúan con CYP2D6
CYP2D6_TF_edgesall = TF_all_edges[(TF_all_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edgesall) 
## 353 TFs


# Se ordenan por weight
CYP2D6_TF_edgesall = CYP2D6_TF_edgesall[order(CYP2D6_TF_edgesall$weight, decreasing = T), ]
head(CYP2D6_TF_edgesall)

# Se generan los nodos
CYP2D6_TF_nodesall_ids = unique(ifelse(
  CYP2D6_TF_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode))
length(CYP2D6_TF_nodesall_ids)
# 353 nodos

CYP2D6_TF_nodesall = blue_geneinfo[match(CYP2D6_TF_nodesall_ids, blue_geneinfo$gene_id), ]
CYP2D6_TF_nodesall$type = rep("humanTF", nrow(CYP2D6_TF_nodesall))
dim(CYP2D6_TF_nodesall) 
# 353 7

# Se extrae la fila donde está CYP2D6
CYP2D6 = blue_geneinfo[match(c("CYP2D6"), blue_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"
CYP2D6

# Se une la base de los TFs con CYP2D6 para los nodos
CYP2D6_TF_nodesall = rbind(CYP2D6, CYP2D6_TF_nodesall)
head(CYP2D6_TF_nodesall)
dim(CYP2D6_TF_nodesall) 
## 354 genes

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


if(F)
{
  # Se guardan las aristas
  saveRDS(CYP2D6_TF_edgesall, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.rds")
  write.csv(CYP2D6_TF_edgesall, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.csv", row.names = F)
  write.table(CYP2D6_TF_edgesall,
              file =  "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
  
  
  # Se guardan los nodos
  saveRDS(CYP2D6_TF_nodesall, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_bluewall.rds")
  write.csv(CYP2D6_TF_nodesall, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blueall.csv", row.names = F)
  write.table(CYP2D6_TF_nodesall,
              file =  "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blueall.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
}


### Para los HUBgenes
table(blue_hubgeneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 106 TFs

TF = intersect(blue_hubgeneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
#  [1]  "OVOL1"   "OVOL2"   "NR5A2"   "HNF1A"   "MYRFL"   "ESRRA"   "IRF6"    "FOXA1"   "GRHL2"  
# [10]  "HNF1B"   "GATA5"   "BARX2"   "VDR"     "MNX1"    "ISX"     "SATB2"   "MLX"     "NR1H4"  
# [19]  "HNF4A"   "NR1I2"   "TOX3"    "FOXA3"   "HNF4G"   "CREB3L1" "ATOH1"   "MYRF"    "SPDEF"  
# [28]  "KLF5"    "CDX2"    "GATA6"   "HES2"    "FEV"     "CDX1"    "SP6"     "EHF"     "CEBPA"  
# [37]  "RFX6"    "NEUROD1" "FOXH1"   "ELF3"    "YBX2"    "CREB3L3" "RORC"    "FOXA2"   "ZNF440" 
# [46]  "ARX"     "ZNF552"  "POU5F1"  "PLAGL2"  "NR0B2"   "MXD1"    "TFCP2L1" "PAX6"    "HMGB3"  
# [55]  "MYCL"    "FOXD1"   "MLXIPL"  "FOXD2"   "ETV7"    "SOX9"    "RREB1"   "ZNF711"  "ZNF582" 
# [64]  "KLF8"    "ZNF142"  "ZNF273"  "AEBP2"   "ZNF329"  "RELA"    "ZNF519"  "TCFL5"   "ZNF134" 
# [73]  "ZNF418"  "ELK3"    "ZNF286A" "ZNF354C" "TTF1"    "SOX12"   "ZSCAN18" "HSF2"    "ZNF208" 
# [82]  "ZNF510"  "CNBP"    "RARG"    "HLX"     "PIAS3"   "ZFP82"   "ZNF626"  "ZNF569"  "HSF1"   
# [91]  "PURB"    "ZNF568"  "HOXC4"   "ZNF32"   "ZBTB10"  "ZNF496"  "ZNF853"  "BBX"     "ZNF382" 
# [100] "ZFP36L1" "TRPS1"   "ZNF532"  "PRDM8"   "SETBP1"  "ZBTB4"   "JAZF1"  
 

bluehubgene_TF = blue_hubgeneinfo[match(TF, blue_hubgeneinfo$org.Hs.eg.db_Symbol), ]
bluehubgene_TF$type = rep("humanTF", nrow(bluehubgene_TF))
dim(bluehubgene_TF) 
# 106 7

head(bluehubgene_TF)

saveRDS(bluehubgene_TF, file = "WGCNA/Intestino_codificantes/bluehubgene_TF.rds")
write.csv(bluehubgene_TF, file = "WGCNA/Intestino_codificantes/bluehubgene_TF.csv", row.names = F)



TF_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% bluehubgene_TF$gene_id) | (CytoscapeInput_edges_blue$toNode %in% bluehubgene_TF$gene_id), ]
dim(TF_edges)  
## 180162 edges with above TFs

head(TF_edges)

TF_edges_gene = c(TF_edges$fromNode, TF_edges$toNode)
length(TF_edges_gene) 
## 360324

head(TF_edges_gene)
TF_edges_gene_uniq = unique(TF_edges_gene)
length(TF_edges_gene_uniq) 
## 3500 genes with above TFs

CYP2D6_TF_edges = TF_edges[(TF_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edges) 
## 50 TFs

CYP2D6_TF_edges = CYP2D6_TF_edges[order(CYP2D6_TF_edges$weight, decreasing = T), ]
head(CYP2D6_TF_edges)

# Se extrae la fila donde está CYP2D6
CYP2D6 = blue_geneinfo[match(c("CYP2D6"), blue_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
dim(bluehubgene_TF) 
## 106 genes
## 106 TFs


# Se une la base de los TFs con CYP2D6 para los nodos
bluehubgene_TF_CYP2D6 = rbind(CYP2D6, bluehubgene_TF)
head(bluehubgene_TF_CYP2D6)
dim(bluehubgene_TF_CYP2D6) 
## 107 genes

saveRDS(bluehubgene_TF_CYP2D6, file = "WGCNA/Intestino_codificantes/bluehubgene_TF_CYP2D6.rds")
write.csv(bluehubgene_TF_CYP2D6, file =  "WGCNA/Intestino_codificantes/bluehubgene_TF_CYP2D6.csv", row.names = F)
write.table(bluehubgene_TF_CYP2D6,
            file = "WGCNA/Intestino_codificantes/bluehubgene_TF_CYP2D6.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


saveRDS(CYP2D6_TF_edges, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blue.rds")
write.csv(CYP2D6_TF_edges, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blue.csv", row.names = F)


## A partir de aquí se hacía la unión con los dataset de de lncRNAs y miRNAs pero
# en este caso esos dataset no existen porque aquí se analizaron solo los
# genes codificantes de proteínas.

dim(CYP2D6_TF_edges)
# 50 aristas


write.table(CYP2D6_TF_edges,
              file =  "WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blue.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)



# Se extraen los IDs únicos de las aristas

node_ids = unique(c(CYP2D6_TF_edges$fromNode, CYP2D6_TF_edges$toNode))
length(node_ids)
# 51 genes

CYP2D6_TF_nodes = blue_hubgeneinfo[match(node_ids, blue_hubgeneinfo$gene_id), ]
CYP2D6_TF_nodes$type = ifelse(
  CYP2D6_TF_nodes$gene_id == CYP2D6_info$nodeName, 
  "CYP2D6", 
  "humanTF"
)

# Se guarda
write.table(CYP2D6_TF_nodes,
            file =  "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blue.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


saveRDS(CYP2D6_TF_nodes, file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blue.rds")


### Para todos los genes
# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
CYP2D6_TF_nodesall = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_bluewall.rds")

dim(CYP2D6_TF_nodesall)
# 354 genes

CYP2D6_TF_edgesall = read.table("WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blueall.txt",
                                sep = "\t",
                                header = TRUE)
dim(CYP2D6_TF_edgesall)
# 353 aristas

nodes_liver_weight = CYP2D6_TF_nodesall

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se identifica al regulador en cada arista sin importar su posición
edge_regulator_ids = ifelse(
  CYP2D6_TF_edgesall$fromNode == cyp2d6_id,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode
)

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_edgesall$weight[
  match(nodes_liver_weight$gene_id, edge_regulator_ids)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_edgesall$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight))
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodesweight_blueall.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)


# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edgesall$weight)
# Min.      1st Qu.   Median    Mean      3rd Qu.    Max. 
# 0.05002   0.07625   0.09655   0.10826  0.11805     0.30116   




### para los HUBgenes
# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
CYP2D6_TF_nodes = read.table(file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blue.txt",
                                     sep = "\t",
                                     header = TRUE)
dim(CYP2D6_TF_nodes)
# 51 genes

CYP2D6_TF_edges = read.table("WGCNA/Intestino_codificantes/CYP2D6_TF_edges_blue.txt",
                             sep = "\t",
                             header = TRUE)
dim(CYP2D6_TF_edges)
# 50 aristas

nodes_intestine_weight = CYP2D6_TF_nodes

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_intestine_weight$gene_id[nodes_intestine_weight$Description == "CYP2D6"]

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_intestine_weight$weight = CYP2D6_TF_edges$weight[
  match(nodes_intestine_weight$gene_id, CYP2D6_TF_edges$fromNode)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_edges$weight, na.rm = TRUE)
nodes_intestine_weight$weight[nodes_intestine_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_intestine_weight$weight))
print(nodes_intestine_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_intestine_weight,
            file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodesweight_blue.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)


# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edges$weight)
#   Min.   1st Qu.    Median      Mean     3rd Qu.      Max. 
# 0.1512   0.1669     0.2002    0.2098      0.2501    0.3012


#---------------------Anotación de todos los tipos de genes---------------------
### Para los todos los genes
CYP2D6_TF_nodesall = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_bluewall.rds")

dim(CYP2D6_TF_nodesall) 
# 354 TFs
table(CYP2D6_TF_nodesall$type)
# CYP2D6   humanTF 
# 1        353


head(CYP2D6_TF_nodesall)



library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid)) 
## 354 genes have entrezid


GO = enrichGO(gene = CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 2564


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq)
# 221

GO_geneID_uniq
# [1] "ISL1"     "NR5A2"    "FOXA2"    "PAX4"     "PAX6"     "MNX1"     "HNF1A"    "HNF1B"   
# [9] "INSM1"    "NEUROD1"  "RFX6"     "ARX"      "REST"     "POU5F1"   "MYB"      "NR3C1"   
# [17] "TWIST1"   "FOXA1"    "SOX9"     "MYCN"     "ESR1"     "YY1"      "ZNF512B"  "RELA"    
# [25] "FOXP1"    "NR1H4"    "NR2F1"    "PIAS2"    "NR1H3"    "RORC"     "NR2C1"    "TBX1"    
# [33] "HNF4A"    "RORA"     "NR1D2"    "NR2F6"    "KLF2"     "NR1I2"    "RARG"     "ESRRA"   
# [41] "FOXH1"    "VDR"      "TP63"     "RORB"     "HNF4G"    "ISL2"     "MTA1"     "TBX19"   
# [49] "RBPJ"     "MGA"      "HOXA11"   "ZNF568"   "ATF2"     "OSR2"     "MESP2"    "HOXC4"   
# [57] "HOXA1"    "GRHL2"    "ASCL2"    "HOXB9"    "SOX8"     "CDX1"     "CDX2"     "PAX8"    
# [65] "HESX1"    "ATOH1"    "GATA5"    "PRDM11"   "GATA6"    "NEUROG3"  "LBX2"     "ZNF281"  
# [73] "HES6"     "HES2"     "FOXD1"    "BHLHE40"  "HES7"     "IRF6"     "ELF3"     "CEBPA"   
# [81] "RREB1"    "SOX12"    "MAF"      "ZNF513"   "ZEB2"     "ZFP36L1"  "ZNF236"   "FOXA3"   
# [89] "FOXO1"    "MLXIPL"   "ZBTB20"   "MLX"      "FOXK1"    "NR0B2"    "JUNB"     "NKX2-2"  
# [97] "ZNF385A"  "CREBL2"   "OVOL2"    "EGR2"     "TRPS1"    "TERF2"    "ZKSCAN3"  "MEOX1"   
# [105] "SP6"      "ETV4"     "FOXJ2"    "ZFP69"    "ZFP92"    "ZNF639"   "POU2F3"   "ZNF322"  
# [113] "MYRF"     "MEF2D"    "ZNF609"   "EGR3"     "CYP2D6"   "ETS2"     "ZBED1"    "PIAS3"   
# [121] "PBRM1"    "CNBP"     "ZNF354C"  "CREB3L1"  "MECP2"    "GTF2I"    "TFCP2"    "OVOL1"   
# [129] "ZBTB46"   "ARID5A"   "ST18"     "KLF5"     "ZNF580"   "ZNF304"   "PINX1"    "DACH1"   
# [137] "BATF2"    "HSF1"     "ZNF445"   "HIC1"     "SMARCAL1" "ELK1"     "TTF1"     "MYRFL"   
# [145] "ZNF746"   "ZNF777"   "CIZ1"     "AEBP2"    "MAF1"     "ZNF143"   "CREB3L3"  "CREB3L4" 
# [153] "PURB"     "YBX2"     "CIC"      "AHCTF1"   "GFI1B"    "ZNF91"    "ZZZ3"     "ZNF354A" 
# [161] "ZNF473"   "UBP1"     "HMGB3"    "ZNF418"   "TOX3"     "SPDEF"    "RBCK1"    "HOXD10"  
# [169] "TSC22D2"  "SON"      "IKZF4"    "GCFC2"    "PRDM8"    "PRDM10"   "JAZF1"    "SATB2"   
# [177] "BARX2"    "CEBPZ"    "THYN1"    "TCFL5"    "FEV"      "THAP7"    "ZNF618"   "ZNF383"  
# [185] "SETBP1"   "ZBTB10"   "ZNF177"   "HSF2"     "ZNF780B"  "EHF"      "NRF1"     "ZFX"     
# [193] "TFCP2L1"  "ZNF329"   "RLF"      "PRRX1"    "ZFAT"     "ZNF597"   "PLAGL2"   "FOXD2"   
# [201] "ELK3"     "ZNF652"   "ETV7"     "ZBTB26"   "ZNF239"   "ZBTB2"    "FOXP4"    "ZNF134"  
# [209] "GZF1"     "ZNF263"   "KLF8"     "FOXS1"    "MXD1"     "ZNF572"   "ZBTB49"   "ZBTB39"  
# [217] "ZBTB4"    "ZXDA"     "ZXDB"     "ZNF354B"  "ZNF146" 

KEGG = enrichKEGG(gene = CYP2D6_TF_nodesall$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 139

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 88 genes 

KEGG_geneID_uniq 
# [1] "NR5A2"   "NEUROG3" "FOXA2"   "PAX4"    "FOXA3"   "PAX6"    "MNX1"    "HNF1A"   "HNF4A"  
# [10] "HNF1B"   "NKX2-2"  "NEUROD1" "RFX6"    "HNF4G"   "CREB3L3" "NR1H3"   "FOXO1"   "CREB3L4"
# [19] "CREB3L1" "MLXIPL"  "MLX"     "RELA"    "RORC"    "RORA"    "NR1D2"   "BHLHE40" "RORB"   
# [28] "ETV7"    "PAX8"    "MAF"     "ETV4"    "FEV"     "CEBPA"   "MYCN"    "HOXA11"  "TTF1"   
# [37] "ATF2"    "ELK1"    "EGR3"    "EGR2"    "ISL1"    "REST"    "POU5F1"  "HOXD1"   "HOXA1"  
# [46] "HESX1"   "RBPJ"    "MEF2D"   "VDR"     "JUNB"    "KLF5"    "ESR1"    "ETS2"    "HES6"   
# [55] "HES2"    "HES7"    "GTF2I"   "MGA"     "FOXK1"   "AEBP2"   "YY1"     "SOX9"    "MTA1"   
# [64] "PBRM1"   "HSF1"    "MYB"     "HOXD10"  "TWIST1"  "NRF1"    "KLF2"    "CIC"     "ZNF143" 
# [73] "ZFP36L1" "NR0B2"   "NR1H4"   "BATF2"   "CYP2D6"  "FOXP1"   "TP63"    "ZEB2"    "PIAS2"  
# [82] "PIAS3"   "RBCK1"   "POU2F3"  "ZNF385A" "AHCTF1"  "CDX2"    "NR3C1"      




### Para los HUBgenes
bluehubgene_TF_CYP2D6 = readRDS("WGCNA/Intestino_codificantes/bluehubgene_TF_CYP2D6.rds")

dim(bluehubgene_TF_CYP2D6) 
# 107 TFs
table(bluehubgene_TF_CYP2D6$type)

head(bluehubgene_TF_CYP2D6)



library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(bluehubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 107 genes have entrezid


GO = enrichGO(gene = bluehubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 1452


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq)
# 84

GO_geneID_uniq
#  [1] "FOXA2"   "NR5A2"   "NEUROD1" "PAX6"    "ARX"     "RFX6"    "MNX1"    "HNF1A"   "HNF1B"  
# [10] "MLXIPL"  "HNF4A"   "CEBPA"   "NR1H4"   "MLX"     "FOXA3"   "SOX9"    "RELA"    "FOXH1"  
# [19] "IRF6"    "ELF3"    "RREB1"   "GATA6"   "NR0B2"   "VDR"     "RORC"    "RARG"    "HNF4G"  
# [28] "NR1I2"   "FOXA1"   "ESRRA"   "FOXD1"   "CDX2"    "HOXC4"   "CDX1"    "GATA5"   "POU5F1" 
# [37] "HES2"    "ATOH1"   "CYP2D6"  "ZFP36L1" "GRHL2"   "ZNF568"  "TRPS1"   "OVOL2"   "SP6"    
# [46] "OVOL1"   "SOX12"   "CNBP"    "PIAS3"   "MYRF"    "MYRFL"   "ZNF354C" "CREB3L1" "YBX2"   
# [55] "HSF1"    "KLF5"    "CREB3L3" "TTF1"    "PURB"    "HMGB3"   "ZNF418"  "SPDEF"   "TOX3"   
# [64] "AEBP2"   "PRDM8"   "JAZF1"   "BARX2"   "SATB2"   "FEV"     "TCFL5"   "SETBP1"  "ZBTB10" 
# [73] "ZNF329"  "TFCP2L1" "HSF2"    "EHF"     "ELK3"    "PLAGL2"  "FOXD2"   "KLF8"    "ETV7"   
# [82] "ZBTB4"   "ZNF134"  "MXD1" 

KEGG = enrichKEGG(gene = bluehubgene_TF_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 112

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 34 genes 

KEGG_geneID_uniq 
#  [1] "FOXA2"   "NR5A2"   "NEUROD1" "PAX6"    "HNF4A"   "HNF4G"   "RFX6"    "MNX1"    "HNF1A"  
# [10] "FOXA3"   "HNF1B"   "CREB3L3" "MLXIPL"  "RELA"    "MLX"     "CREB3L1" "VDR"     "KLF5"   
# [19] "CEBPA"   "TTF1"    "FEV"     "ETV7"    "SOX9"    "HSF1"    "RORC"    "HES2"    "NR0B2"  
# [28] "NR1H4"   "POU5F1"  "ZFP36L1" "CYP2D6"  "AEBP2"   "PIAS3"   "CDX2"    


#-------------------------Obtener la matriz de expresión------------------------
### Para todos los genes
# Se carga la base que tiene incluido a CYP2D6
CYP2D6_TF_nodesall = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_bluewall.rds")
dim(CYP2D6_TF_nodesall) 
## 354  genes 
table(CYP2D6_TF_nodesall$type)
## 353 TFs
## 1 CYP2D6



head(CYP2D6_TF_nodesall)

Intestine_coding_exprs = readRDS("Bases de datos/Intestine_adjust_coding.rds")
dim(Intestine_coding_exprs) 
## 16711   195

Intestine_coding_exprs[1:3, 1:3]
Intestine_coding_exprs = t(Intestine_coding_exprs) 
Intestine_coding_exprs[1:3, 1:3]



### Para los HUBgenes
# Se carga la base que tiene incluido a CYP2D6
CYP2D6_TF_nodes = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blue.rds")
dim(CYP2D6_TF_nodes) 
## 51  genes 
table(CYP2D6_TF_nodes$type)
## 50 TFs
## 1 CYP2D6



head(CYP2D6_TF_nodes)

Intestine_coding_exprs = readRDS("Bases de datos/Intestine_adjust_coding.rds")
dim(Intestine_coding_exprs) 
## 16711   195

Intestine_coding_exprs[1:3, 1:3]
Intestine_coding_exprs = t(Intestine_coding_exprs) 
Intestine_coding_exprs[1:3, 1:3]


#------------- get all genes exp matrix co-expressed with CYP2D6 ---------------
### Para todos los genes
TF_gene = CYP2D6_TF_nodesall[CYP2D6_TF_nodesall$type == "humanTF", ]
length(TF_gene$type) 
## 353 TFs

CYP2D6_TF_exprs = Intestine_coding_exprs[, match(TF_gene$gene_id, colnames(Intestine_coding_exprs))]
dim(CYP2D6_TF_exprs) 
## 195 353


CYP2D6_TF_exprs[1:3, ]
colnames(CYP2D6_TF_exprs)
colnames(CYP2D6_TF_exprs) = CYP2D6_TF_nodesall$Description[match(colnames(CYP2D6_TF_exprs),   
                                                              CYP2D6_TF_nodesall$gene_id)] 
colnames(CYP2D6_TF_exprs)

# [1] "MYRFL"     "HNF1A"     "ESRRA"     "OVOL1"     "GATA5"     "NR1I2"     "OVOL2"     "NR5A2"    
# [9] "HNF4G"     "HNF1B"     "ISX"       "IRF6"      "NR1H4"     "MLX"       "BARX2"     "HNF4A"    
# [17] "VDR"       "JAZF1"     "GRHL2"     "SATB2"     "CREB3L3"   "MNX1"      "MYRF"      "KLF5"     
# [25] "ZBTB4"     "TOX3"      "CDX2"      "FOXA1"     "GATA6"     "ATOH1"     "ZNF532"    "TRPS1"    
# [33] "CDX1"      "SPDEF"     "FOXA3"     "RORC"      "SP6"       "SETBP1"    "ZBTB10"    "ZNF32"    
# [41] "FEV"       "CREB3L1"   "CEBPA"     "RARG"      "ZNF552"    "ZFP36L1"   "POU5F1"    "PRDM8"    
# [49] "MXD1"      "ELF3"      "ELK3"      "ZNF853"    "HES2"      "PIAS3"     "BBX"       "EHF"      
# [57] "PHTF1"     "NR0B2"     "ZNF496"    "ZNF3"      "HOXC4"     "HLX"       "MAF"       "LBX2"     
# [65] "ZNF711"    "ZNF286A"   "PLAGL2"    "PAX8"      "MLXIPL"    "PRRX1"     "ZNF440"    "ZNF146"   
# [73] "ZNF382"    "PAX6"      "FOXH1"     "ZNF519"    "ARX"       "ZNF70"     "NEUROD1"   "FOXP4"    
# [81] "ST18"      "ZEB2"      "ZNF239"    "NR2F1"     "YBX2"      "ZNF568"    "HOXD1"     "PURB"     
# [89] "RELA"      "TWIST1"    "RFX6"      "CNBP"      "ZFP82"     "ZNF91"     "TFCP2L1"   "FOXD1"    
# [97] "ZNF626"    "ZNF74"     "TCFL5"     "ZNF117"    "ATF2"      "ZNF888"    "THYN1"     "GFI1B"    
# [105] "GPBP1L1"   "ZBTB46"    "RREB1"     "EGR3"      "ZFP69"     "TTF1"      "ZNF391"    "KLF2"     
# [113] "ZNF208"    "HOXD10"    "ZNF829"    "ZNF280C"   "ESR1"      "AEBP2"     "EBF1"      "ISL1"     
# [121] "ZNF510"    "ZNF569"    "MYCL"      "RORB"      "HSF1"      "RFX8"      "HSF2"      "ELK1"     
# [129] "FOXD2"     "ZNF329"    "POU2F3"    "ZNF420"    "ZNF543"    "ZNF880"    "ZNF385A"   "OSR2"     
# [137] "FOXI2"     "ARID5A"    "ISL2"      "ZNF287"    "ZNF582"    "SOX12"     "ZNF665"    "ELF2"     
# [145] "ZNF165"    "NR3C1"     "ZNF354A"   "EGR2"      "ZNF331"    "ZZZ3"      "ZNF467"    "ZNF511"   
# [153] "ZNF354C"   "MEOX1"     "NKX2-2"    "PAX4"      "ZSCAN18"   "ZNF670"    "ZKSCAN7"   "ETV7"     
# [161] "ZNF793"    "ZFP30"     "GZF1"      "NR2F6"     "ZNF835"    "ZNF304"    "ZSCAN26"   "ZNF571"   
# [169] "ZNF445"    "ZNF566"    "ZNF618"    "NR1H3"     "ZBTB20"    "ZNF134"    "ZNF595"    "ZNF609"   
# [177] "FOXA2"     "ZNF17"     "ZNF362"    "CIC"       "ZNF418"    "ZNF732"    "ZNF142"    "BHLHE40"  
# [185] "ZNF709"    "HOXA1"     "CIZ1"      "ZNF442"    "ZNF273"    "PBRM1"     "ZNF639"    "ZFAT"     
# [193] "TP63"      "ZNF597"    "HIC1"      "ZNF513"    "ZXDA"      "ZNF777"    "ZBTB49"    "ZNF627"   
# [201] "ASCL2"     "SOX9"      "ZNF512B"   "MESP2"     "RBPJ"      "ZNF559"    "KLF8"      "ZBED1"    
# [209] "SLC2A4RG"  "REST"      "ZFP92"     "HMGB3"     "ZNF772"    "FOXK1"     "ZNF718"    "ZNF333"   
# [217] "ZNF281"    "ZNF790"    "ZNF343"    "ZSCAN12"   "ZNF567"    "ZNF614"    "ZNF302"    "FOXP1"    
# [225] "TFCP2"     "FOXJ2"     "PRDM11"    "FOXO1"     "ZNF660"    "ZNF48"     "THAP2"     "HOXB9"    
# [233] "IKZF4"     "ZNF766"    "GCFC2"     "ZNF177"    "ZNF837"    "TBX1"      "ZBTB41"    "PINX1"    
# [241] "HES7"      "FOXS1"     "ZNF143"    "NR2C1"     "ZNF484"    "JUNB"      "INSM1"     "ZNF746"   
# [249] "ZXDB"      "ZNF2"      "ZNF248"    "GTF2I"     "ZBTB2"     "SON"       "ZNF624"    "ZNF354B"  
# [257] "MECP2"     "ZNF891"    "MEF2D"     "CREB3L4"   "ZNF14"     "ZNF319"    "ZNF337"    "MAF1"     
# [265] "ZNF878"    "ZKSCAN3"   "ZNF260"    "SOX8"      "ZNF599"    "ZNF879"    "AHCTF1"    "CREBL2"   
# [273] "ZNF136"    "ZNF773"    "MGA"       "PRDM10"    "RBCK1"     "ZNF160"    "ZNF69"     "RLF"      
# [281] "MTA1"      "ETS2"      "YY1"       "HOXA11"    "ZNF580"    "ZNF222"    "ZNF83"     "ZNF114"   
# [289] "ZNF527"    "ZNF404"    "ZKSCAN2"   "ZNF37A"    "ZNF460"    "PIAS2"     "ZNF232"    "ZNF547"   
# [297] "DACH1"     "GTF2IRD2B" "ZNF572"    "UBP1"      "HESX1"     "ZBTB26"    "ZNF625"    "ZNF691"   
# [305] "TERF2"     "ZNF549"    "ZSCAN32"   "SMARCAL1"  "ZNF263"    "ZNF322"    "ZNF573"    "ZFX"      
# [313] "ZNF84"     "ZNF383"    "ZBTB39"    "NEUROG3"   "ZNF652"    "HIVEP3"    "ZNF585A"   "ZNF528"   
# [321] "ZNF398"    "ZNF10"     "ZNF264"    "NR1D2"     "ZNF558"    "ZNF449"    "ZNF236"    "BATF2"    
# [329] "GABPB2"    "CEBPZ"     "NRF1"      "RORA"      "GTF2IRD2"  "HES6"      "MYB"       "ZNF256"   
# [337] "ZNF534"    "ZNF500"    "ZNF865"    "THAP3"     "ZNF133"    "ZNF846"    "ZNF616"    "TSC22D2"  
# [345] "ETV4"      "MYCN"      "ZNF461"    "ZNF473"    "HIVEP2"    "ZNF836"    "TBX19"     "ZNF780B"  
# [353] "THAP7" 


CYP2D6_gene = CYP2D6_TF_nodesall[CYP2D6_TF_nodesall$Description == "CYP2D6", ]
CYP2D6_gene 

node_CYP2D6_exprs = Intestine_coding_exprs[, match(CYP2D6_gene$gene_id, colnames(Intestine_coding_exprs))]
length(node_CYP2D6_exprs) 
## 195
head(node_CYP2D6_exprs)

node_CYP2D6_exprs = data.frame(node_CYP2D6_exprs) 
head(node_CYP2D6_exprs)

colnames(node_CYP2D6_exprs) = "CYP2D6"
head(node_CYP2D6_exprs)

### integration of exp matrix
CYP2D6_TF_exprs = cbind(CYP2D6 = node_CYP2D6_exprs,
                        CYP2D6_TF_exprs)





dim(CYP2D6_TF_exprs)  
## 195 354


colnames(CYP2D6_TF_exprs)

saveRDS(CYP2D6_TF_exprs, file = "Bases de datos/blue_CYP2D6_TF_exprs_Intestine_coding_allgenes.rds")



### Para los HUBgenes
TF_gene = CYP2D6_TF_nodes[CYP2D6_TF_nodes$type == "humanTF", ]
length(TF_gene$type) 
## 50 TFs

CYP2D6_TF_exprs = Intestine_coding_exprs[, match(TF_gene$gene_id, colnames(Intestine_coding_exprs))]
dim(CYP2D6_TF_exprs) 
## 195 50


CYP2D6_TF_exprs[1:3, ]
colnames(CYP2D6_TF_exprs)
colnames(CYP2D6_TF_exprs) = CYP2D6_TF_nodes$Description[match(colnames(CYP2D6_TF_exprs),   
                                                              CYP2D6_TF_nodes$gene_id)] 
colnames(CYP2D6_TF_exprs)

#  [1] "MYRFL"   "HNF1A"   "ESRRA"   "OVOL1"   "GATA5"   "NR1I2"   "OVOL2"   "NR5A2"   "HNF4G"  
# [10] "HNF1B"   "ISX"     "IRF6"    "NR1H4"   "MLX"     "BARX2"   "HNF4A"   "VDR"     "JAZF1"  
# [19] "GRHL2"   "SATB2"   "CREB3L3" "MNX1"    "MYRF"    "KLF5"    "ZBTB4"   "TOX3"    "CDX2"   
# [28] "FOXA1"   "GATA6"   "ATOH1"   "ZNF532"  "TRPS1"   "CDX1"    "SPDEF"   "FOXA3"   "RORC"   
# [37] "SP6"     "SETBP1"  "ZBTB10"  "ZNF32"   "FEV"     "CREB3L1" "CEBPA"   "RARG"    "ZNF552" 
# [46] "ZFP36L1" "POU5F1"  "PRDM8"   "MXD1"    "ELF3"   


CYP2D6_gene = CYP2D6_TF_nodes[CYP2D6_TF_nodes$Description == "CYP2D6", ]
CYP2D6_gene 

node_CYP2D6_exprs = Intestine_coding_exprs[, match(CYP2D6_gene$gene_id, colnames(Intestine_coding_exprs))]
length(node_CYP2D6_exprs) 
## 195
head(node_CYP2D6_exprs)

node_CYP2D6_exprs = data.frame(node_CYP2D6_exprs) 
head(node_CYP2D6_exprs)

colnames(node_CYP2D6_exprs) = "CYP2D6"
head(node_CYP2D6_exprs)

### integration of exp matrix
CYP2D6_TF_exprs = cbind(CYP2D6 = node_CYP2D6_exprs,
                                      CYP2D6_TF_exprs)





dim(CYP2D6_TF_exprs)  
## 195 51


colnames(CYP2D6_TF_exprs)

#  [1] "CYP2D6"  "MYRFL"   "HNF1A"   "ESRRA"   "OVOL1"   "GATA5"   "NR1I2"   "OVOL2"   "NR5A2"  
# [10] "HNF4G"   "HNF1B"   "ISX"     "IRF6"    "NR1H4"   "MLX"     "BARX2"   "HNF4A"   "VDR"    
# [19] "JAZF1"   "GRHL2"   "SATB2"   "CREB3L3" "MNX1"    "MYRF"    "KLF5"    "ZBTB4"   "TOX3"   
# [28] "CDX2"    "FOXA1"   "GATA6"   "ATOH1"   "ZNF532"  "TRPS1"   "CDX1"    "SPDEF"   "FOXA3"  
# [37] "RORC"    "SP6"     "SETBP1"  "ZBTB10"  "ZNF32"   "FEV"     "CREB3L1" "CEBPA"   "RARG"   
# [46] "ZNF552"  "ZFP36L1" "POU5F1"  "PRDM8"   "MXD1"    "ELF3"

saveRDS(CYP2D6_TF_exprs, file = "Bases de datos/blue_CYP2D6_TF_exprs_Intestine_coding.rds")

#--------------Exportar a SPSS para análisis de regresión-----------------------
### Para todos los genes
# En este caso la exportación para SPSS se hace después del análisis de 
# Bonferroni para que se puedan seleccionar los top 80 genes, ya que si hay más
# de 80 genes que interactúan con CYP2D6.


### Para los HUBgenes
CYP2D6_TF_exprs = readRDS("Bases de datos/blue_CYP2D6_TF_exprs_Intestine_coding.rds")

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = CYP2D6_TF_exprs

# Se limpian los nombres de las columnas para que haya compatibilidad estricta
# con SPSS. Se reemplazan los guiones por guiones bajos y se asegura que no 
# inicien con caracteres no válidos.

colnames(df_spss) = gsub("-", "_", colnames(df_spss))
colnames(df_spss) = make.names(colnames(df_spss), unique = TRUE)

# Se asegura que CYP2D6 mantenga su nombre exacto
colnames(df_spss)[1] = "CYP2D6"

# Se asegura que sea un dataframe con variables numéricas
df_spss = as.data.frame(df_spss)

dim(df_spss)
# 195 muestras en fila y 51 genes en columnas

df_spss[1:3, 1:3]

# Se exporta a formato nativo de SPSS (.sav)
write_sav(df_spss, "Regresion por pasos/Intestino_codificantes/Intestino_codificantes_blue.sav")

write.csv(df_spss, "Regresion por pasos/Intestino_codificantes/Intestino_codificantes_blue.csv")


#-----------------------------Análisis de relación------------------------------
### Para todos los genes
# En esta parte del código se determina la correlación biológica y la magnitud 
# estadística de cada interacción usando bicor.

# Debido a que hay muchos genes, si se imprime el texto en todas las celdas se 
# hará ilegible.

# Se calcula bicor y los p-valores sobre la matríz de los genes

library(WGCNA)

dat_bicor = bicorAndPvalue(CYP2D6_TF_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se crea un vector directo de correlación de CYP2D6 vs todos los reguladores

cyp2d6_cors = correlations["CYP2D6", ]
cyp2d6_pvals = p_values["CYP2D6", ]

cyp2d6_summary = data.frame(
  Gene = names(cyp2d6_cors),
  Bicor = cyp2d6_cors,
  pvalue = cyp2d6_pvals,
  Effect = ifelse(cyp2d6_cors > 0,
                  "Possitive (Activator)",
                  "Negative (Repressor)")
)
cyp2d6_summary = cyp2d6_summary[order(cyp2d6_summary$Bicor, decreasing = TRUE), ]

# Se guarda la cuantificación

write.csv(cyp2d6_summary, 
          file = "WGCNA/Intestino_codificantes/CYP2D6_regulators_bicor_pvalues_allgenes.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Intestino_codificantes/CYP2D6_regulatory_heatmap_allgenes.png",
    width = 39,
    height = 38,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(CYP2D6_TF_exprs),
  yLabels = colnames(CYP2D6_TF_exprs),
  ySymbols = colnames(CYP2D6_TF_exprs),
  colorLabels = FALSE, 
  colors = blueWhiteRed(50),
  textMatrix = NULL,
  setStdMargins = FALSE,
  cex.lab = 0.8,
  cex.main = 1.1,
  xLabelsAngle = 90,
  zlim = c(-1, 1),
  main = "CYP2D6 Regulatory Subnetwork (Biweight Midcorrelation)"
)

dev.off()



### Para los HUBgenes
# En esta parte del código se determina la correlación biológica y la magnitud 
# estadística de cada interacción usando bicor.

# Debido a que hay muchos genes, si se imprime el texto en todas las celdas se 
# hará ilegible.

# Se calcula bicor y los p-valores sobre la matríz de los genes

library(WGCNA)

dat_bicor = bicorAndPvalue(CYP2D6_TF_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se crea un vector directo de correlación de CYP2D6 vs todos los reguladores

cyp2d6_cors = correlations["CYP2D6", ]
cyp2d6_pvals = p_values["CYP2D6", ]

cyp2d6_summary = data.frame(
  Gene = names(cyp2d6_cors),
  Bicor = cyp2d6_cors,
  pvalue = cyp2d6_pvals,
  Effect = ifelse(cyp2d6_cors > 0,
                  "Possitive (Activator)",
                  "Negative (Repressor)")
)
cyp2d6_summary = cyp2d6_summary[order(cyp2d6_summary$Bicor, decreasing = TRUE), ]

# Se guarda la cuantificación

write.csv(cyp2d6_summary, 
          file = "WGCNA/Intestino_codificantes/CYP2D6_regulators_bicor_pvalues.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Intestino_codificantes/CYP2D6_regulatory_heatmap.png",
    width = 12,
    height = 11,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(CYP2D6_TF_exprs),
  yLabels = colnames(CYP2D6_TF_exprs),
  ySymbols = colnames(CYP2D6_TF_exprs),
  colorLabels = FALSE, 
  colors = blueWhiteRed(50),
  textMatrix = NULL,
  setStdMargins = FALSE,
  cex.lab = 0.8,
  cex.main = 1.1,
  xLabelsAngle = 90,
  zlim = c(-1, 1),
  main = "CYP2D6 Regulatory Subnetwork (Biweight Midcorrelation)"
)

dev.off()

#-------------------------Corrección de Bonferroni------------------------------
### Para todos los genes
library(WGCNA)

# Se cargan los nodos
nodes_liver_weight = read.table(
  file = "WGCNA/Intestino_codificantes/CYP2D6_TF_nodesweight_blueall.txt",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)
dim(nodes_liver_weight)
# 354 genes

# Se excluye a CYP2D6
regulators = nodes_liver_weight[nodes_liver_weight$Description != "CYP2D6", ]

# Se ordena de mayor a menor por weight
regulators = regulators[order(regulators$weight, decreasing = TRUE), ]

# Se eleccionan los 80 con mayor weight
top80_nodes = head(regulators, 80)
dim(top80_nodes) #80
top80_genes = top80_nodes$Description
table(top80_nodes$type)
# humanTF
# 80       

# Se carga la matriz de expresión
CYP2D6_TF_exprs = readRDS("Bases de datos/blue_CYP2D6_TF_exprs_Intestine_coding_allgenes.rds")
dim(CYP2D6_TF_exprs)
# 195 354

# Se extrae el subconjunto de los genes que se analizarán para la corrección
top80_exprs = CYP2D6_TF_exprs[, c("CYP2D6", top80_genes), drop = FALSE]
dim(top80_exprs)
# 195  81

# Se guarda la base
saveRDS(top80_exprs, file = "Bases de datos/Expresion_TF_CYP2D6_top80_blueallgenes_intestino.rds")

# Cálculo de bicor y pvalues
dat_bicor = bicorAndPvalue(top80_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se extraen las correlaciones contra CYP2D6, excluyendo a CYP2D6
regulators_names = setdiff(colnames(correlations), "CYP2D6")
m_test = length(regulators_names) 
print(m_test) # 80 correlaciones sin CYP2D6


cyp2d6_cors = correlations["CYP2D6", regulators_names]
cyp2d6_pvals = p_values["CYP2D6", regulators_names]

bonferroni_cutoff = 0.05/ m_test
bonferroni_cutoff # 0.000625

# Se cruzan los metadatos
idx_nodes = match(regulators_names, top80_nodes$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = top80_nodes$ENSEMBL[idx_nodes],
  Regulator_type = top80_nodes$type[idx_nodes],
  Gene = regulators_names,
  Bicor = cyp2d6_cors, 
  pvalue_raw = cyp2d6_pvals,
  pvalue_bonferroni = p.adjust(cyp2d6_pvals, method = "bonferroni"),
  Sig_Bonferroni = cyp2d6_pvals < bonferroni_cutoff, # TRUE si pval_raw < 0.001 
  Table_S2 = paste0(signif(cyp2d6_cors, 2), " (", signif(cyp2d6_pvals, 1), ")"),
  Effect = ifelse(cyp2d6_cors > 0, "Positive (Activator)", "Negative (Repressor)"),
  row.names = NULL
)

# Se ordenan primero los lncRNA
cyp2d6_summary_bonferroni = cyp2d6_summary_bonferroni[order(cyp2d6_summary_bonferroni$Regulator_type == "humanTF",
                                                            cyp2d6_summary_bonferroni$pvalue_raw), ]

# Resumen
print(table(Tipo = cyp2d6_summary_bonferroni$Regulator_type, Significativo_Bonferroni = cyp2d6_summary_bonferroni$Sig_Bonferroni))

# Se guarda la tabla
write.csv(cyp2d6_summary_bonferroni,
          file = "Correccion_bonferroni/Tabla_intestino_codificantes_blueall.csv",
          row.names = FALSE)



### Para los HUBgenes
library(WGCNA)

blueintestine_TF_CYP2D6_exprs = readRDS("Bases de datos/blue_CYP2D6_TF_exprs_Intestine_coding.rds")
dim(blueintestine_TF_CYP2D6_exprs)
# 195  51

CYP2D6_TF__blueintestine_nodes = readRDS("WGCNA/Intestino_codificantes/CYP2D6_TF_nodes_blue.rds")
dim(CYP2D6_TF__blueintestine_nodes)
# 51 7

dat_bicor = bicorAndPvalue(blueintestine_TF_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se extraen las correlaciones contra CYP2D6, excluyendo a CYP2D6
regulators = setdiff(colnames(correlations), "CYP2D6")
m_test = length(regulators) 
print(m_test) # 50 correlaciones sin CYP2D6


cyp2d6_cors = correlations["CYP2D6", regulators]
cyp2d6_pvals = p_values["CYP2D6", regulators]

bonferroni_cutoff = 0.05/ m_test

# Se cruzan los metadatos
idx_nodes = match(regulators, CYP2D6_TF__blueintestine_nodes$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = CYP2D6_TF__blueintestine_nodes$ENSEMBL[idx_nodes],
  Regulator_type = CYP2D6_TF__blueintestine_nodes$type[idx_nodes],
  Gene = regulators,
  Bicor = cyp2d6_cors, 
  pvalue_raw = cyp2d6_pvals,
  pvalue_bonferroni = p.adjust(cyp2d6_pvals, method = "bonferroni"),
  Sig_Bonferroni = cyp2d6_pvals < bonferroni_cutoff, # TRUE si pval_raw < 0.001 
  Table_S2 = paste0(signif(cyp2d6_cors, 2), " (", signif(cyp2d6_pvals, 1), ")"),
  Effect = ifelse(cyp2d6_cors > 0, "Positive (Activator)", "Negative (Repressor)"),
  row.names = NULL
)

# Se ordenan# Se ordenan# Se ordenan primero los lncRNA
cyp2d6_summary_bonferroni = cyp2d6_summary_bonferroni[order(cyp2d6_summary_bonferroni$Regulator_type == "humanTF",
                                                            cyp2d6_summary_bonferroni$pvalue_raw), ]

# Resumen
print(table(Tipo = cyp2d6_summary_bonferroni$Regulator_type, Significativo_Bonferroni = cyp2d6_summary_bonferroni$Sig_Bonferroni))

# Se guarda la tabla
write.csv(cyp2d6_summary_bonferroni,
          file = "Correccion_bonferroni/Tabla_intestino_codificantes_blue.csv",
          row.names = FALSE)

#-----------------Exportar a SPSS para regresión por pasos----------------------
# PARA TODOS LOS GENES

### Para todos los genes
top80_exprs = readRDS("Bases de datos/Expresion_TF_CYP2D6_top80_blueallgenes_intestino.rds")
dim(top80_exprs)
# 195 81

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = top80_exprs

# Se limpian los nombres de las columnas para que haya compatibilidad estricta
# con SPSS. Se reemplazan los guiones por guiones bajos y se asegura que no 
# inicien con caracteres no válidos.

colnames(df_spss) = gsub("-", "_", colnames(df_spss))
colnames(df_spss) = make.names(colnames(df_spss), unique = TRUE)

# Se asegura que CYP2D6 mantenga su nombre exacto
colnames(df_spss)[1] = "CYP2D6"

# Se asegura que sea un dataframe con variables numéricas
df_spss = as.data.frame(df_spss)

dim(df_spss)
# 213 muestras en fila y 22 genes en columnas

df_spss[1:3, 1:3]

# Se exporta a formato nativo de SPSS (.sav)
write_sav(df_spss, "Regresion por pasos/Intestino_codificantes/Intestino_codificantes_top80_blueall.sav")

write.csv(df_spss, "Regresion por pasos/Intestino_codificantes/Intestino_codificantes_top80_blueall.csv")
