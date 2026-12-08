#------------------ genes annotation of TF lncRNA miRNA ------------------------
#------------------Generación de la base de TFCheckpoint------------------------
# Se descargó la base de https://www.tfcheckpoint.org/ y después se sometió a un
# curado filtrando solo aquellos TF que fueron validados por el criterio de
# unión específica a DNA (DbTF).

# tfcheckpoint <- read.delim(
#   file = "Bases de datos/TFC2_16102023b_130926.tsv", 
#   header = TRUE,
#   sep = "\t",
#   quote = "",
#   stringsAsFactors = FALSE,
#   check.names = FALSE,
#   fill = TRUE
#   )
# 
# dim(tfcheckpoint)
# # 3554 TFs y 54 columnas
# # La información corresponde a 3 especies diferentes por lo que se debe filtrar
# # y seleccionar la información correspondiente el H. sapiens.
# head(tfcheckpoint[, 1:4])
# colnames(tfcheckpoint)
# # Los genes que se presentan vienen justos con las otras especies en la columna
# # Entrez.Taxa.ID, por lo que se deben separar los genes de humanos que corres-
# # ponden al taxón 9606. Para hacer esto se debe usar grepl().
# # Además, se deben seleccionar aquellos que tengan evidencia en la función 
# # GO.0003700.* ya que se refiere a factores de transcripción con unión
# # específica a ADN, que es un criterio definitiorio de un dbTF.
# 
# # Primero se filtran todos los que corresponden a humanos
# human_TF =  tfcheckpoint[grepl("9606", tfcheckpoint$Entrez.Taxa.ID), ]
# nrow(human_TF)
# # 3474
# 
# # se revisa cuantos genes tienen anotación experimental o curada 
# 
# table(human_TF$`GO:0003700.Evidence` != "" & !is.na(human_TF$`GO:0003700.Evidence`))
# # 1456 tienen datos en esta columna y no son NA
# 
# # Se revisa la presencia en bases de datos curadas
# table(human_TF$animal_tfdb_homo_sapiens.present) # 1620
# table(human_TF$animal_tfdb_dbtf.present.merged) # 1639
# 
# unique(human_TF$`GO:0003700.Evidence`)
# 
# # [1] NA                                               
# # [2] "Experimental evidence used in manual assertion" 
# # [3] "Computational evidence used in manual assertion"
# # [4] "Curator inference used in manual assertion"     
# # [5] "Phylogenetic evidence used in manual assertion" 
# # [6] "Evidence used in automatic assertion"           
# # [7] "Author statement used in manual assertion" 
# 
# # En este caso se seleccionarán aquellos TFs que tengan evidencia experimental
# # para tener la máxima evidencia
# 
# idx_exp = which(human_TF$`GO:0003700.Evidence` == "Experimental evidence used in manual assertion")
# human_TFCheck = human_TF[idx_exp, ]
# dim(human_TFCheck) #748 TFs con evidencia experimental
# 
# sum(is.na(human_TFCheck$`GO:0003700.Evidence`)) # 0
# 
# length(unique(human_TFCheck$Associated.Gene.Name)) #748 genes únicos
# 
# # Se guarda el archivo curado
# write.csv(human_TFCheck, 
#           file = "Bases de datos/TFcheckpoint_humanTF.csv",
#           row.names = TRUE,
#           )
# 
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


Gencode_lncRNA = read.csv("Bases de datos/lncRNA_v47.csv", header = T)
Gencode_miRNA = read.csv("Bases de datos/miRNA_v47.csv", header = T)

dim(Gencode_lncRNA) 
## 35068 3

dim(Gencode_miRNA) 
## 1879 3

head(Gencode_lncRNA)
head(Gencode_miRNA)



#----------------------------------Hígado---------------------------------------
# Carga de los datos a anotar

blue_geneinfo = readRDS("Enriquecimiento/Higado/blue_geneinfo_ID_transform.rds") 
dim(blue_geneinfo) 
## 1358 genes

head(blue_geneinfo)
fivenum(abs(blue_geneinfo$kME)) # 0.2831200 - 0.9504560

blue_hubgeneinfo = readRDS("WGCNA/Higado/blue_hubgene_info.rds")
dim(blue_hubgeneinfo) 
## 177 genes

head(blue_hubgeneinfo)
blue_hubgeneinfo = blue_geneinfo[match(blue_hubgeneinfo$gene_id, blue_geneinfo$gene_id),]
dim(blue_hubgeneinfo) 
# 177 genes

head(blue_hubgeneinfo)

# Se verifica que el valor mínimo sea de 0.8 como el punto de corte establecido.
min(abs(blue_hubgeneinfo$kME)) # 0.8000925



CytoscapeInput_edges_blue = read.table("WGCNA/Higado/CytoscapeInput-edges-blue.txt", header = T)
CytoscapeInput_nodes_blue = read.table("WGCNA/Higado/CytoscapeInput-nodes-blue.txt", sep = "\t", header = T)


dim(CytoscapeInput_edges_blue) 
## 629879        6

head(CytoscapeInput_edges_blue)
dim(CytoscapeInput_nodes_blue) 
## 1358 3

head(CytoscapeInput_nodes_blue)
fivenum(CytoscapeInput_edges_blue$weight) 
## 0.05-0.23120872

CYP2D6_info = CytoscapeInput_nodes_blue[match("CYP2D6", CytoscapeInput_nodes_blue$altName), ] 
CYP2D6_info
#                nodeName   altName   nodeAttr.nodesPresent...
# 1313 ENSG00000100197.23    CYP2D6                       blue


#----------------- get genes directly co-expressed with CY2D6 ------------------
### Para todos los genes del módulo
# Se buscan todas las aristas entre los genes del módulo
blue_all_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blue_geneinfo$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blue_geneinfo$gene_id), ]
dim(blue_all_edges)  
## 629879 edges

head(blue_all_edges)

saveRDS(blue_all_edges, file = "WGCNA/Higado/blue_all_edges.rds")
write.csv(blue_all_edges, file ="WGCNA/Higado/blue_all_edges.csv", row.names = F)

# Se buscan las todas las aristas de TODOS los GENES que interactúan con CYP2D6 
# dentro del módulo. 

CYP2D6_all_edges = blue_all_edges[(blue_all_edges$fromNode %in% CYP2D6_info$nodeName) | (blue_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_all_edges) 
# 1252 genes

# Se ordenan se mayor a menor
CYP2D6_all_edges = CYP2D6_all_edges[order(CYP2D6_all_edges$weight, decreasing = T), ]
head(CYP2D6_all_edges)


saveRDS(CYP2D6_all_edges, file = "WGCNA/Higado/CYP2D6_all_edges_blue.rds")
write.csv(CYP2D6_all_edges, file =  "WGCNA/Higado/CYP2D6_all_edges_blue.csv", row.names = F)



### Para los hubgenes
# Se buscan todos los HUBgenes que interactúan con CYP2D6
blue_hubgene_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blue_hubgeneinfo$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blue_hubgeneinfo$gene_id), ]
dim(blue_hubgene_edges)  
## 184419 edges

head(blue_hubgene_edges)

saveRDS(blue_hubgene_edges, file = "WGCNA/Higado/blue_hubgene_edges.rds")
write.csv(blue_hubgene_edges, file ="WGCNA/Higado/blue_hubgene_edges.csv", row.names = F)

CYP2D6_hubgene_edges = blue_hubgene_edges[(blue_hubgene_edges$fromNode %in% CYP2D6_info$nodeName) | (blue_hubgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_hubgene_edges) 
# 173 genes

CYP2D6_hubgene_edges = CYP2D6_hubgene_edges[order(CYP2D6_hubgene_edges$weight, decreasing = T), ]
head(CYP2D6_hubgene_edges)


# Guardar los resultados
saveRDS(CYP2D6_hubgene_edges, file = "WGCNA/Higado/CYP2D6_hubgene_edges_blue.rds")
write.csv(CYP2D6_hubgene_edges, file =  "WGCNA/Higado/CYP2D6_hubgene_edges_blue.csv", row.names = F)


#------------------------------Obtener todos los TFs----------------------------
### Dentro de todos los genes del módulo se buscan todos los TFs aunque no inte-
# ractúen con CYP2D6.

table(blue_geneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 65 TFs

TF = intersect(blue_geneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# "DNAJC2"   "CEBPZ"    "TAX1BP1"  "LYAR"     "DNAJC1"   "ZNF622"   "SSRP1"    "YBX1"    
# "NFKB1"    "ZNF562"   "NKX3-1"   "ZNF669"   "PRDM4"    "TULP4"    "ZNF280C"  "ZNF670"  
# "ZNF620"   "SMARCC1"  "TOX4"     "ZFP69B"   "TTF1"     "KIAA1549" "ZFHX3"    "ZNF697"  
# "ONECUT3"  "ZNF724"   "AFF2"     "MKX"      "MGA"      "ZNF749"   "GTF3A"    "ZSCAN12" 
# "HMGXB4"   "ZNF765"   "ZNF699"   "ZNF526"   "HHEX"     "ZNF34"    "ZNF135"   "ZBTB25"  
# "CRX"      "FOXH1"    "ZNF519"   "FOXA3"    "CREB3L4"  "ZNF763"   "RHOXF1"   "ZFP90"   
# "ZNF32"    "ZBTB46"   "ATOH7"    "ATF7"     "RERE"     "CARHSP1"  "ZNF404"   "GLI4"    
# "MLXIPL"   "ZSCAN26"  "LBX2"     "ZNF18"    "ZNF358"   "NR1I3"    "ZNF76"    "ZBTB48"  
# "NR1H3"

blueallgene_TF = blue_geneinfo[match(TF, blue_geneinfo$org.Hs.eg.db_Symbol), ]
blueallgene_TF$type = rep("humanTF", nrow(blueallgene_TF))
dim(blueallgene_TF) 
# 65 7

head(blueallgene_TF)

saveRDS(blueallgene_TF, file = "WGCNA/Higado/blueallgene_TF.rds")
write.csv(blueallgene_TF, file = "WGCNA/Higado/blueallgene_TF.csv", row.names = F)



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
## 1358 genes with above TFs

CYP2D6_TF_edgesall = TF_all_edges[(TF_all_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edgesall) 
## 56 TFs

# Se ordenan de mayor a menor peso
CYP2D6_TF_edgesall = CYP2D6_TF_edgesall[order(CYP2D6_TF_edgesall$weight, decreasing = T), ]
head(CYP2D6_TF_edgesall)

# Se generan los nodos a partir de las aristas
# Como la red es usigned (no firmada) las correlaciones negativas no se penalizan
# por lo que CYP2D6 puede aparecer tanto en fromNode como en toNode, por los 
# valores de la red TOM cuando se exporta a Cytoscape. Por esta razón se usará
# un ifelse con unique para conservar el orden de la tabla ordenada por weight.

CYP2D6_TF_nodesall_ids = unique(ifelse(
  CYP2D6_TF_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode))
length(CYP2D6_TF_nodesall_ids)
# 56 nodos

CYP2D6_TF_nodesall = blue_geneinfo[match(CYP2D6_TF_nodesall_ids, blue_geneinfo$gene_id), ]
CYP2D6_TF_nodesall$type = rep("humanTF", nrow(CYP2D6_TF_nodesall))
dim(CYP2D6_TF_nodesall) 
# 56 7

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)

# Se guardan las aristas
saveRDS(CYP2D6_TF_edgesall, file = "WGCNA/Higado/CYP2D6_TF_edges_blueall.rds")
write.csv(CYP2D6_TF_edgesall, file = "WGCNA/Higado/CYP2D6_TF_edges_blueall.csv", row.names = F)
# Se guardan los nodos
saveRDS(CYP2D6_TF_nodesall, file = "WGCNA/Higado/CYP2D6_TF_nodes_blueall.rds")
write.csv(CYP2D6_TF_nodesall, file = "WGCNA/Higado/CYP2D6_TF_nodes_blueall.csv", row.names = F)


### Solo de los hubgenes

table(blue_hubgeneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 9 TFs

TF = intersect(blue_hubgeneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# "DNAJC2" "CEBPZ"  "LBX2"   "ZNF18"  "ZNF358" "NR1I3"  "ZNF76"  "ZBTB48" "NR1H3" 

bluehubgene_TF = blue_hubgeneinfo[match(TF, blue_hubgeneinfo$org.Hs.eg.db_Symbol), ]
bluehubgene_TF$type = rep("humanTF", nrow(bluehubgene_TF))
dim(bluehubgene_TF) 
# 9 7

head(bluehubgene_TF)

saveRDS(bluehubgene_TF, file = "WGCNA/Higado/bluehubgene_TF.rds")
write.csv(bluehubgene_TF, file = "WGCNA/Higado/bluehubgene_TF.csv", row.names = F)



TF_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% bluehubgene_TF$gene_id) | (CytoscapeInput_edges_blue$toNode %in% bluehubgene_TF$gene_id), ]
dim(TF_edges)  
## 10238 edges with above TFs

head(TF_edges)

TF_edges_gene = c(TF_edges$fromNode, TF_edges$toNode)
length(TF_edges_gene) 
## 20476

head(TF_edges_gene)
TF_edges_gene_uniq = unique(TF_edges_gene)
length(TF_edges_gene_uniq) 
## 1286 genes with above TFs

CYP2D6_TF_edges = TF_edges[(TF_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edges) 
## 9 TFs

CYP2D6_TF_edges = CYP2D6_TF_edges[order(CYP2D6_TF_edges$weight, decreasing = T), ]
head(CYP2D6_TF_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_TF_nodes_ids = unique(CYP2D6_TF_edges$fromNode)
length(CYP2D6_TF_nodes_ids)

CYP2D6_TF_nodes = blue_hubgeneinfo[match(CYP2D6_TF_nodes_ids, blue_hubgeneinfo$gene_id), ]
CYP2D6_TF_nodes$type = rep("humanTF", nrow(CYP2D6_TF_nodes))
dim(CYP2D6_TF_nodes) 
# 9 7

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


if(F)
{
  saveRDS(CYP2D6_TF_edges, file = "WGCNA/Higado/CYP2D6_TF_edegs_blue.rds")
  write.csv(CYP2D6_TF_edges, file = "WGCNA/Higado/CYP2D6_TF_edegs_blue.csv", row.names = F)
}



#------------------------------ get all lncRNAs --------------------------------
### Para todos los genes del módulo
head(Gencode_lncRNA)
table(blue_geneinfo$gene_id %in% Gencode_lncRNA$gene_id)  
## 296 lncRNAs

lncRNA = intersect(blue_geneinfo$gene_id, Gencode_lncRNA$gene_id)
lncRNA

# [1] "ENSG00000163597.18" "ENSG00000295221.1"  "ENSG00000293105.1"  "ENSG00000274092.1" 
# [5] "ENSG00000246250.4"  "ENSG00000281357.6"  "ENSG00000293057.1"  "ENSG00000253102.2" 
# [9] "ENSG00000224259.10" "ENSG00000288927.3"  "ENSG00000267677.2"  "ENSG00000294017.1" 
# [13] "ENSG00000254166.5"  "ENSG00000254721.2"  "ENSG00000259659.1"  "ENSG00000232347.2" 
# [17] "ENSG00000272795.3"  "ENSG00000228060.4"  "ENSG00000229278.5"  "ENSG00000303541.1" 
# [21] "ENSG00000293076.2"  "ENSG00000280241.5"  "ENSG00000288818.2"  "ENSG00000268573.1" 
# [25] "ENSG00000289382.3"  "ENSG00000230366.11" "ENSG00000225111.4"  "ENSG00000204620.4" 
# [29] "ENSG00000214719.14" "ENSG00000248896.4"  "ENSG00000259219.2"  "ENSG00000290067.2" 
# [33] "ENSG00000265749.7"  "ENSG00000267475.4"  "ENSG00000295447.1"  "ENSG00000291045.2" 
# [37] "ENSG00000236780.8"  "ENSG00000244380.2"  "ENSG00000303592.1"  "ENSG00000257718.2" 
# [41] "ENSG00000234084.2"  "ENSG00000260898.7"  "ENSG00000260304.1"  "ENSG00000302628.1" 
# [45] "ENSG00000298094.1"  "ENSG00000296488.1"  "ENSG00000203930.15" "ENSG00000258017.4" 
# [49] "ENSG00000286672.1"  "ENSG00000307341.1"  "ENSG00000236308.1"  "ENSG00000295573.1" 
# [53] "ENSG00000296911.1"  "ENSG00000240541.4"  "ENSG00000303521.1"  "ENSG00000221949.6" 
# [57] "ENSG00000229619.6"  "ENSG00000248980.1"  "ENSG00000305789.1"  "ENSG00000240499.7" 
# [61] "ENSG00000146666.5"  "ENSG00000290033.1"  "ENSG00000286423.2"  "ENSG00000273784.6" 
# [65] "ENSG00000215417.15" "ENSG00000203644.3"  "ENSG00000270681.1"  "ENSG00000290729.2" 
# [69] "ENSG00000275552.1"  "ENSG00000291185.2"  "ENSG00000290712.1"  "ENSG00000300260.1" 
# [73] "ENSG00000257261.8"  "ENSG00000258303.1"  "ENSG00000295451.1"  "ENSG00000297029.1" 
# [77] "ENSG00000249509.2"  "ENSG00000260034.2"  "ENSG00000232581.2"  "ENSG00000262777.1" 
# [81] "ENSG00000302876.1"  "ENSG00000226627.3"  "ENSG00000271732.2"  "ENSG00000268798.1" 
# [85] "ENSG00000269570.2"  "ENSG00000254554.2"  "ENSG00000294851.1"  "ENSG00000234772.4" 
# [89] "ENSG00000298218.1"  "ENSG00000273311.1"  "ENSG00000261634.5"  "ENSG00000254694.1" 
# [93] "ENSG00000249673.10" "ENSG00000288998.3"  "ENSG00000256443.1"  "ENSG00000303089.1" 
# [97] "ENSG00000259768.9"  "ENSG00000223697.3"  "ENSG00000229337.3"  "ENSG00000290569.2" 
# [101] "ENSG00000305018.1"  "ENSG00000261105.7"  "ENSG00000260604.4"  "ENSG00000249307.9" 
# [105] "ENSG00000301201.1"  "ENSG00000272004.2"  "ENSG00000291005.2"  "ENSG00000258136.2" 
# [109] "ENSG00000286864.1"  "ENSG00000264589.6"  "ENSG00000279145.2"  "ENSG00000231125.2" 
# [113] "ENSG00000227014.7"  "ENSG00000276077.5"  "ENSG00000282386.1"  "ENSG00000271119.2" 
# [117] "ENSG00000285863.1"  "ENSG00000230615.9"  "ENSG00000295921.1"  "ENSG00000301903.1" 
# [121] "ENSG00000287957.1"  "ENSG00000285649.2"  "ENSG00000300864.1"  "ENSG00000291220.2" 
# [125] "ENSG00000267136.1"  "ENSG00000229325.1"  "ENSG00000255165.1"  "ENSG00000308152.1" 
# [129] "ENSG00000286629.1"  "ENSG00000296118.1"  "ENSG00000250634.8"  "ENSG00000255893.1" 
# [133] "ENSG00000261654.1"  "ENSG00000248587.9"  "ENSG00000299000.1"  "ENSG00000289415.1" 
# [137] "ENSG00000237338.1"  "ENSG00000302328.1"  "ENSG00000255026.2"  "ENSG00000233093.9" 
# [141] "ENSG00000258325.3"  "ENSG00000272848.3"  "ENSG00000289152.3"  "ENSG00000299129.1" 
# [145] "ENSG00000306431.1"  "ENSG00000293323.2"  "ENSG00000235875.4"  "ENSG00000257735.2" 
# [149] "ENSG00000296557.1"  "ENSG00000226029.1"  "ENSG00000305866.1"  "ENSG00000291099.2" 
# [153] "ENSG00000254844.4"  "ENSG00000271916.1"  "ENSG00000307012.1"  "ENSG00000268970.1" 
# [157] "ENSG00000299205.1"  "ENSG00000286214.1"  "ENSG00000250786.5"  "ENSG00000272144.1" 
# [161] "ENSG00000291085.2"  "ENSG00000274659.5"  "ENSG00000288018.4"  "ENSG00000177335.14"
# [165] "ENSG00000226891.10" "ENSG00000272668.3"  "ENSG00000308869.1"  "ENSG00000297376.1" 
# [169] "ENSG00000099869.8"  "ENSG00000301508.1"  "ENSG00000258471.2"  "ENSG00000267530.6" 
# [173] "ENSG00000157306.15" "ENSG00000290854.2"  "ENSG00000305306.1"  "ENSG00000271992.1" 
# [177] "ENSG00000276030.1"  "ENSG00000291112.2"  "ENSG00000299526.1"  "ENSG00000263164.1" 
# [181] "ENSG00000272734.2"  "ENSG00000261656.6"  "ENSG00000255992.2"  "ENSG00000283175.2" 
# [185] "ENSG00000269194.2"  "ENSG00000297944.1"  "ENSG00000293188.2"  "ENSG00000255108.2" 
# [189] "ENSG00000248677.3"  "ENSG00000304354.1"  "ENSG00000267288.3"  "ENSG00000291114.2" 
# [193] "ENSG00000310152.1"  "ENSG00000296709.1"  "ENSG00000259884.1"  "ENSG00000261123.1" 
# [197] "ENSG00000258559.2"  "ENSG00000283913.2"  "ENSG00000296766.1"  "ENSG00000277744.1" 
# [201] "ENSG00000250903.12" "ENSG00000291077.2"  "ENSG00000308204.1"  "ENSG00000258654.2" 
# [205] "ENSG00000272010.1"  "ENSG00000294461.1"  "ENSG00000309042.1"  "ENSG00000287919.2" 
# [209] "ENSG00000293107.1"  "ENSG00000215241.5"  "ENSG00000299295.1"  "ENSG00000265778.5" 
# [213] "ENSG00000277246.1"  "ENSG00000235890.3"  "ENSG00000259108.4"  "ENSG00000271320.1" 
# [217] "ENSG00000229980.6"  "ENSG00000269486.2"  "ENSG00000272491.1"  "ENSG00000287978.2" 
# [221] "ENSG00000275645.1"  "ENSG00000273226.1"  "ENSG00000233392.6"  "ENSG00000225855.8" 
# [225] "ENSG00000291051.2"  "ENSG00000272970.6"  "ENSG00000245532.12" "ENSG00000273487.1" 
# [229] "ENSG00000231711.3"  "ENSG00000267892.1"  "ENSG00000294356.1"  "ENSG00000290999.2" 
# [233] "ENSG00000298909.1"  "ENSG00000287617.1"  "ENSG00000301807.1"  "ENSG00000289007.3" 
# [237] "ENSG00000272170.2"  "ENSG00000276772.1"  "ENSG00000297191.1"  "ENSG00000271833.1" 
# [241] "ENSG00000261707.2"  "ENSG00000279968.4"  "ENSG00000256092.5"  "ENSG00000246982.8" 
# [245] "ENSG00000236871.8"  "ENSG00000235954.10" "ENSG00000290927.2"  "ENSG00000293431.1" 
# [249] "ENSG00000262468.9"  "ENSG00000293484.2"  "ENSG00000225138.8"  "ENSG00000225083.3" 
# [253] "ENSG00000241288.9"  "ENSG00000288612.1"  "ENSG00000262155.3"  "ENSG00000233967.8" 
# [257] "ENSG00000223745.9"  "ENSG00000237753.3"  "ENSG00000291015.2"  "ENSG00000249201.3" 
# [261] "ENSG00000274515.1"  "ENSG00000257285.8"  "ENSG00000261879.10" "ENSG00000254343.2" 
# [265] "ENSG00000309633.1"  "ENSG00000277135.1"  "ENSG00000310052.1"  "ENSG00000233590.1" 
# [269] "ENSG00000293419.2"  "ENSG00000269155.2"  "ENSG00000268751.3"  "ENSG00000272338.2" 
# [273] "ENSG00000260645.2"  "ENSG00000261829.1"  "ENSG00000255545.9"  "ENSG00000291202.2" 
# [277] "ENSG00000232442.4"  "ENSG00000257621.10" "ENSG00000236017.9"  "ENSG00000296642.1" 
# [281] "ENSG00000270605.2"  "ENSG00000294590.1"  "ENSG00000271576.3"  "ENSG00000235706.10"
# [285] "ENSG00000254718.7"  "ENSG00000290082.2"  "ENSG00000273142.1"  "ENSG00000273901.1" 
# [289] "ENSG00000266010.5"  "ENSG00000291068.2"  "ENSG00000291057.2"  "ENSG00000310034.1" 
# [293] "ENSG00000205866.5"  "ENSG00000267002.5"  "ENSG00000179406.11" "ENSG00000225756.1" 

blueallgene_lncRNA = blue_geneinfo[match(lncRNA, blue_geneinfo$gene_id), ]
blueallgene_lncRNA$type = rep("lncRNA", nrow(blueallgene_lncRNA))
head(blueallgene_lncRNA)

blueallgene_lncRNA$gene_type = Gencode_lncRNA[match(blueallgene_lncRNA$gene_id, Gencode_lncRNA$gene_id), "gene_type"]
head(blueallgene_lncRNA)

saveRDS(blueallgene_lncRNA, file = "WGCNA/Higado/blueallgene_lncRNA.rds")
write.csv(blueallgene_lncRNA, file = "WGCNA/Higado/blueallgene_lncRNA.csv", row.names = F)

# Se buscan todas las aristas de los lncRNAs dentro del módulo
lncRNA_all_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% blueallgene_lncRNA$gene_id) | (CytoscapeInput_edges_blue$toNode %in% blueallgene_lncRNA$gene_id), ]
dim(lncRNA_all_edges)  
## 196186 edges

head(lncRNA_all_edges)


lncRNA_edgesall_gene = c(lncRNA_all_edges$fromNode, lncRNA_all_edges$toNode)
length(lncRNA_edgesall_gene) 
## 392372

head(lncRNA_edgesall_gene)

lncRNA_edges_geneall_uniq = unique(lncRNA_edgesall_gene)
length(lncRNA_edges_geneall_uniq) 
## 1358 genes

# Se extraen todos los lncRNAs que interactúan con CYP2D6
CYP2D6_lncRNA_edgesall = lncRNA_all_edges[(lncRNA_all_edges$fromNode %in% CYP2D6_info$nodeName) | (lncRNA_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_lncRNA_edgesall) 
## 264 lncRNAs

# Ordenan de mayor a menor por weight
CYP2D6_lncRNA_edgesall = CYP2D6_lncRNA_edgesall[order(CYP2D6_lncRNA_edgesall$weight, decreasing = T), ]
head(CYP2D6_lncRNA_edgesall)

# Se generan los nodos a partir de las aristas
CYP2D6_lncRNA_nodesall_ids = unique(ifelse(
  CYP2D6_lncRNA_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_lncRNA_edgesall$toNode,
  CYP2D6_lncRNA_edgesall$fromNode))
length(CYP2D6_lncRNA_nodesall_ids)
# 264

CYP2D6_lncRNA_nodesall = blue_geneinfo[match(CYP2D6_lncRNA_nodesall_ids, blue_geneinfo$gene_id), ]
CYP2D6_lncRNA_nodesall$type = rep("lncRNA", nrow(CYP2D6_lncRNA_nodesall))
dim(CYP2D6_lncRNA_nodesall) 
# 264 7

# Esta parte no se hace porque no tengo otros genes para comparar.
# ## integrate
# CYP3A4.5.7_lncRNA_edegs = rbind(CYP3A4_lncRNA_edegs, CYP3A5_lncRNA_edegs, CYP3A7_lncRNA_edegs)
# dim(CYP3A4.5.7_lncRNA_edegs) 
# ## 45 edges
# 
# head(CYP3A4.5.7_lncRNA_edegs)

# Se guardan las aristas
saveRDS(CYP2D6_lncRNA_edgesall, file = "WGCNA/Higado/CYP2D6_lncRNA_edges_blueall.rds")
write.csv(CYP2D6_lncRNA_edgesall, file = "WGCNA/Higado/CYP2D6_lncRNA_edges_blueall.csv", row.names = F)

# Se guardan los nodos
saveRDS(CYP2D6_lncRNA_nodesall, file = "WGCNA/Higado/CYP2D6_lncRNA_nodes_blueall.rds")
write.csv(CYP2D6_lncRNA_nodesall, file = "WGCNA/Higado/CYP2D6_lncRNA_nodes_blueall.csv", row.names = F)


### Para HUBgenes
head(Gencode_lncRNA)
table(blue_hubgeneinfo$gene_id %in% Gencode_lncRNA$gene_id)  
## 12 lncRNAs

lncRNA = intersect(blue_hubgeneinfo$gene_id, Gencode_lncRNA$gene_id)
lncRNA

bluehubgene_lncRNA = blue_hubgeneinfo[match(lncRNA, blue_hubgeneinfo$gene_id), ]
bluehubgene_lncRNA$type = rep("lncRNA", nrow(bluehubgene_lncRNA))
head(bluehubgene_lncRNA)

bluehubgene_lncRNA$gene_type = Gencode_lncRNA[match(bluehubgene_lncRNA$gene_id, Gencode_lncRNA$gene_id), "gene_type"]
head(bluehubgene_lncRNA)

saveRDS(bluehubgene_lncRNA, file = "WGCNA/Higado/bluehubgene_lncRNA.rds")
write.csv(bluehubgene_lncRNA, file = "WGCNA/Higado/bluehubgene_lncRNA.csv", row.names = F)


lncRNA_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% bluehubgene_lncRNA$gene_id) | (CytoscapeInput_edges_blue$toNode %in% bluehubgene_lncRNA$gene_id), ]
dim(lncRNA_edges)  
## 13845 edges

head(lncRNA_edges)


lncRNA_edges_gene = c(lncRNA_edges$fromNode, lncRNA_edges$toNode)
length(lncRNA_edges_gene) 
## 27690

head(lncRNA_edges_gene)
lncRNA_edges_gene_uniq = unique(lncRNA_edges_gene)
length(lncRNA_edges_gene_uniq) 
## 1291 genes


CYP2D6_lncRNA_edges = lncRNA_edges[(lncRNA_edges$fromNode %in% CYP2D6_info$nodeName) | (lncRNA_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_lncRNA_edges) 
## 12 lncRNAs

CYP2D6_lncRNA_edges = CYP2D6_lncRNA_edges[order(CYP2D6_lncRNA_edges$weight, decreasing = T), ]
head(CYP2D6_lncRNA_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_lncRNA_nodes_ids = unique(CYP2D6_lncRNA_edges$fromNode)
length(CYP2D6_lncRNA_nodes_ids)
# 12

CYP2D6_lncRNA_nodes = blue_hubgeneinfo[match(CYP2D6_lncRNA_nodes_ids, blue_hubgeneinfo$gene_id), ]
CYP2D6_lncRNA_nodes$type = rep("lncRNA", nrow(CYP2D6_lncRNA_nodes))
dim(CYP2D6_lncRNA_nodes) 
# 12 7

# Esta parte no se hace porque no tengo otros genes para comparar.
# ## integrate
# CYP3A4.5.7_lncRNA_edegs = rbind(CYP3A4_lncRNA_edegs, CYP3A5_lncRNA_edegs, CYP3A7_lncRNA_edegs)
# dim(CYP3A4.5.7_lncRNA_edegs) 
# ## 45 edges
# 
# head(CYP3A4.5.7_lncRNA_edegs)



if(F)
{
  saveRDS(CYP2D6_lncRNA_edges, file = "WGCNA/Higado/CYP2D6_lncRNA_edges_blue.rds")
  write.csv(CYP2D6_lncRNA_edges, file = "WGCNA/Higado/CYP2D6_lncRNA_edges_blue.csv", row.names = F)
}


#------------------------------ get all miRNAs ---------------------------------
## En todos los genes
table(blue_geneinfo$gene_id %in% Gencode_miRNA$gene_id)  
## 0 miRNA | No se encontró ningún miRNA

table(blue_hubgeneinfo$gene_id %in% Gencode_miRNA$gene_id)  
## 0 miRNA | No se encontró ningún miRNA

### Como no se encontró en todos los genes, esto se queda así

miRNA = intersect(blue_hubgeneinfo$gene_id, Gencode_miRNA$gene_id)
miRNA 
## ----


bluehubgene_miRNA = blue_hubgeneinfo[match(miRNA, blue_hubgeneinfo$gene_id), ]
bluehubgene_miRNA$type = rep("miRNA", nrow(bluehubgene_miRNA))
head(bluehubgene_miRNA)

# saveRDS(bluehubgene_miRNA, file = "WGCNA/Higado/bluehubgene_miRNA.rds")
# write.csv(bluehubgene_miRNA, file =  "WGCNA/Higado/bluehubgene_miRNA.csv", row.names = F)


miRNA_edges = CytoscapeInput_edges_blue[(CytoscapeInput_edges_blue$fromNode %in% bluehubgene_miRNA$gene_id) | (CytoscapeInput_edges_blue$toNode %in% bluehubgene_miRNA$gene_id), ]
dim(miRNA_edges)  
## 0 genes

head(miRNA_edges)

miRNA_edges_gene = c(miRNA_edges$fromNode, miRNA_edges$toNode)
length(miRNA_edges_gene) 
## 0

head(miRNA_edges_gene)
miRNA_edges_gene_uniq = unique(miRNA_edges_gene)
length(miRNA_edges_gene_uniq) 
## 0 


CYP2D6_miRNA_edges = miRNA_edges[(miRNA_edges$fromNode %in% CYP2D6_info$nodeName) | (miRNA_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_miRNA_edges) 
## 0 miRNA
## [No name]

CYP2D6_miRNA_edges = CYP2D6_miRNA_edges[order(CYP2D6_miRNA_edges$weight, decreasing = T), ]
head(CYP2D6_miRNA_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_miRNA_nodes_ids = unique(CYP2D6_miRNA_edges$fromNode)
length(CYP2D6_miRNA_nodes_ids)
# 0

CYP2D6_miRNA_nodes = blue_hubgeneinfo[match(CYP2D6_miRNA_nodes_ids, blue_hubgeneinfo$gene_id), ]
CYP2D6_miRNA_nodes$type = rep("miRNA", nrow(CYP2D6_miRNA_nodes))
dim(CYP2D6_miRNA_nodes) 
# 0 7

# Esto no se hace porque no tengo genes para comparar
# ## integrate
# CYP3A4.5.7_miRNA_edegs = rbind(CYP3A4_miRNA_edegs, CYP3A5_miRNA_edegs, CYP3A7_miRNA_edegs)
# dim(CYP3A4.5.7_miRNA_edegs) 
# ## 3 edges
# 
# head(CYP3A4.5.7_miRNA_edegs)


if(F)
{
  saveRDS(CYP2D6_miRNA_edges, file = "WGCNA/Higado/CYP2D6_miRNA-edges-blue.rds")
  write.csv(CYP2D6_miRNA_edges, file =  "WGCNA/Higado/CYP2D6_miRNA-edges-blue.csv", row.names = F)
}

#### Unión de las ARISTAS de los TFs y los lncRNAs


### Para todos los genes del módulo
CYP2D6_TF_lncRNA_edgesall = rbind(CYP2D6_TF_edgesall, CYP2D6_lncRNA_edgesall)
dim(CYP2D6_TF_lncRNA_edgesall)
# 320 aristas

# Se ordenan de nuevo por weight

CYP2D6_TF_lncRNA_edgesall = CYP2D6_TF_lncRNA_edgesall[
  order(CYP2D6_TF_lncRNA_edgesall$weight, decreasing = TRUE),
  ]
# Se reestablece el orden de las filas
rownames(CYP2D6_TF_lncRNA_edgesall) = NULL

head(CYP2D6_TF_lncRNA_edgesall)

saveRDS(CYP2D6_TF_lncRNA_edgesall, file = "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.rds")
write.csv(CYP2D6_TF_lncRNA_edgesall, file =  "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.csv", row.names = F)
write.table(CYP2D6_TF_lncRNA_edgesall,
              file =  "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)


#-------------------------------------------------------------------------------
# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edgesall$weight)
# Min.     1st Qu.   Median    Mean      3rd Qu.    Max. 
# 0.05068  0.06748   0.07422   0.08567   0.10028    0.15853  
summary(CYP2D6_lncRNA_edgesall$weight)
# Min.      1st Qu.    Median     Mean       3rd Qu.     Max. 
# 0.05019   0.05906    0.06677    0.07151     0.07323    0.17681 

### Para los HUBgenes

CYP2D6_TF_lncRNA_edges = rbind(CYP2D6_TF_edges, CYP2D6_lncRNA_edges)
dim(CYP2D6_TF_lncRNA_edges)
# 21 aristas

if(F)
{
  saveRDS(CYP2D6_TF_lncRNA_edges, file = "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blue.rds")
  write.csv(CYP2D6_TF_lncRNA_edges, file =  "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blue.csv", row.names = F)
  write.table(CYP2D6_TF_lncRNA_edges,
              file =  "WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blue.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
}


# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edges$weight)
# Min.    1st Qu.  Median    Mean   3rd Qu.    Max. 
# 0.1085  0.1297   0.1391  0.1382   0.1500     0.1585 
summary(CYP2D6_lncRNA_edges$weight)
# Min.    1st Qu.  Median    Mean      3rd Qu.    Max. 
# 0.1046  0.1385   0.1476    0.1472    0.1586     0.1768 

#---------------------Anotación de todos los tipos de genes---------------------
# Anotación para todos los genes. En este caso se carga blueallgene- porque
# tienen a todos los TFs y lncRNAs de todo el módulo.

CYP2D6_TF_nodesall = readRDS("WGCNA/Higado/CYP2D6_TF_nodes_blueall.rds")
CYP2D6_lncRNA_nodesall  = readRDS("WGCNA/Higado/CYP2D6_lncRNA_nodes_blueall.rds")

dim(CYP2D6_lncRNA_nodesall) 
# 264 lncRNAs

dim(CYP2D6_TF_nodesall) 
# 56 TFs

head(CYP2D6_lncRNA_nodesall)
head(CYP2D6_TF_nodesall)

# Se extrae la fila donde está CYP2D6
CYP2D6 = blue_geneinfo[match(c("CYP2D6"), blue_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
blueallgene_TF_lncRNA = rbind(CYP2D6_TF_nodesall, CYP2D6_lncRNA_nodesall)
dim(blueallgene_TF_lncRNA) 
## 320 genes
## 56 TFs
## 264 lncRNAs
## 0  miRNA


# Se une la base de los TFs-lncRNAs con CYP2D6 para los nodos
blueallgene_TF_lncRNA_CYP2D6 = rbind(CYP2D6, blueallgene_TF_lncRNA)
head(blueallgene_TF_lncRNA_CYP2D6)
dim(blueallgene_TF_lncRNA_CYP2D6)
## 321 genes
table(blueallgene_TF_lncRNA_CYP2D6$type)
# CYP2D6  humanTF  lncRNA 
#      1       56     264



saveRDS(blueallgene_TF_lncRNA, file = "WGCNA/Higado/blueallgene_TF_lncRNA.rds")
write.csv(blueallgene_TF_lncRNA, file = "WGCNA/Higado/blueallgene_TF_lncRNA.csv", row.names = F)
saveRDS(blueallgene_TF_lncRNA_CYP2D6, file = "WGCNA/Higado/blueallgene_TF_lncRNA_CYP2D6.rds")
write.csv(blueallgene_TF_lncRNA_CYP2D6, file =  "WGCNA/Higado/blueallgene_TF_lncRNA_CYP2D6.csv", row.names = F)
write.table(blueallgene_TF_lncRNA_CYP2D6,
            file = "WGCNA/Higado/blueallgene_TF_lncRNA_CYP2D6.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
blueallgene_TF_lncRNA_CYP2D6 = read.table(file = "WGCNA/Higado/blueallgene_TF_lncRNA_CYP2D6.txt",
                                          sep = "\t",
                                          header = TRUE)
dim(blueallgene_TF_lncRNA_CYP2D6)
# 321 genes
CYP2D6_TF_lncRNA_edgesall = read.table("WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blueall.txt",
                                    sep = "\t",
                                    header = TRUE)
dim(CYP2D6_TF_lncRNA_edgesall)
# 320 aristas

nodes_liver_weight = blueallgene_TF_lncRNA_CYP2D6

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se identifica al regulador en cada arista sin importar su posición
edge_regulator_ids = ifelse(
  CYP2D6_TF_lncRNA_edgesall$fromNode == cyp2d6_id,
  CYP2D6_TF_lncRNA_edgesall$toNode,
  CYP2D6_TF_lncRNA_edgesall$fromNode
)

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_lncRNA_edgesall$weight[
  match(nodes_liver_weight$gene_id, edge_regulator_ids)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_lncRNA_edgesall$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight)) # FALSE 321
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Higado/CYP2D6_TF_lncRNA_nodesweight_blueall.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

# Para los HUBgenes
# En este caso se cargan bluehubgene_ porque estas bases coinciden en los mismos
# número de genes que los nodos que interactúan con CYP2D6. Estas bases tienen
# los mismos datos que CYP2D6T_TF_nodes y CYP2D6_lncRNA_nodes.

bluehubgene_lncRNA = readRDS("WGCNA/Higado/bluehubgene_lncRNA.rds")
bluehubgene_miRNA = readRDS("WGCNA/Higado/bluehubgene_miRNA.rds")
bluehubgene_TF = readRDS("WGCNA/Higado/bluehubgene_TF.rds")

dim(bluehubgene_lncRNA) 
# 12 lncRNAs

dim(bluehubgene_miRNA) 
# 0 miRNAs

dim(bluehubgene_TF) 
# 9 TFs

head(bluehubgene_lncRNA)
head(bluehubgene_miRNA)
head(bluehubgene_TF)

# Se elimina una columna de la base de los lncRNAs
bluehubgene_lncRNA$gene_type = NULL
head(bluehubgene_lncRNA)
# Se extrae la fila donde está CYP2D6
CYP2D6 = blue_geneinfo[match(c("CYP2D6"), blue_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
bluehubgene_TF_lncRNA = rbind(bluehubgene_TF, bluehubgene_lncRNA)
dim(bluehubgene_TF_lncRNA) 
## 21 genes
## 9 TFs
## 12 lncRNAs
## 0  miRNA


# Se une la base de los TFs-lncRNAs con CYP2D6 para los nodos
bluehubgene_TF_lncRNA_CYP2D6 = rbind(CYP2D6, bluehubgene_TF_lncRNA)
head(bluehubgene_TF_lncRNA_CYP2D6)
dim(bluehubgene_TF_lncRNA_CYP2D6)
## 22 genes
table(bluehubgene_TF_lncRNA_CYP2D6$type)
# CYP2D6  humanTF  lncRNA 
#      1        9      12 


saveRDS(bluehubgene_TF_lncRNA, file = "WGCNA/Higado/bluehubgene_TF_lncRNA.rds")
write.csv(bluehubgene_TF_lncRNA, file = "WGCNA/Higado/bluehubgene_TF_lncRNA.csv", row.names = F)
saveRDS(bluehubgene_TF_lncRNA_CYP2D6, file = "WGCNA/Higado/bluehubgene_TF_lncRNA_CYP2D6.rds")
write.csv(bluehubgene_TF_lncRNA_CYP2D6, file =  "WGCNA/Higado/bluehubgene_TF_lncRNA_CYP2D6.csv", row.names = F)
write.table(bluehubgene_TF_lncRNA_CYP2D6,
            file = "WGCNA/Higado/bluehubgene_TF_lncRNA_CYP2D6.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
bluehubgene_TF_lncRNA_CYP2D6 = read.table(file = "WGCNA/Higado/bluehubgene_TF_lncRNA_CYP2D6.txt",
                                          sep = "\t",
                                          header = TRUE)
dim(bluehubgene_TF_lncRNA_CYP2D6)
# 22 genes
CYP2D6_TF_lncRNA_edges = read.table("WGCNA/Higado/CYP2D6_TF_lncRNA_edges_blue.txt",
                                    sep = "\t",
                                    header = TRUE)
dim(CYP2D6_TF_lncRNA_edges)
# 21 aristas

nodes_liver_weight = bluehubgene_TF_lncRNA_CYP2D6

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_lncRNA_edges$weight[
  match(nodes_liver_weight$gene_id, CYP2D6_TF_lncRNA_edges$fromNode)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_lncRNA_edges$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight))
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Higado/CYP2D6_TF_lncRNA_nodesweight_blue.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)
#-------------------------------------------------------------------------------
### Para todos los genes
library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(blueallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 152 genes have entrezid


GO = enrichGO(gene = blueallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 926


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# "NKX3-1"       "RHOXF1"       "FOXH1"        "NEAT1"        "AFF2"         "SMARCC1"     
# "SSRP1"        "NR1I3"        "TAX1BP1"      "NR1H3"        "NFKB1"        "MLXIPL"      
# "TOX4"         "ZFHX3"        "ATOH7"        "DNAJC1"       "CYP2D6"       "TTF1"        
# "LYAR"         "ZNF358"       "YBX1"         "LBX2"         "ZBTB46"       "DNAJC2"      
# "MKX"          "ZNF697"       "LOC101929130" "HMGXB4"       "FOXA3"        "ZNF76"       
# "ZNF622"       "CARHSP1"      "ZBTB48"       "CREB3L4"      "ZFP69B"       "CRX"         
# "PRDM4"        "ONECUT3"      "CEBPZ"        "ATF7"         "KIAA1549"     "RERE"        
# "ZFP90"        "PRSS42P" 

KEGG = enrichKEGG(gene = blueallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 111

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 16 genes 

KEGG_geneID_uniq 

# "NFKB1"   "MLXIPL"  "NR1H3"   "CREB3L4" "NKX3-1"  "NR1I3"   "TTF1"    "PRDM4"   "ZNF76"  
# "FOXA3"   "SMARCC1" "CYP2D6"  "RERE"    "TAX1BP1" "ZFHX3"   "DNAJC1" 

# Aquí no se hace una selección estratificada de TFs y lncRNAs debido a que no
# la red por si misma se hizo más pequeña.




### Para los HUBGENES
library(clusterProfiler)
library(org.Hs.eg.db)

keytypes(org.Hs.eg.db)
table(!is.na(bluehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 16 genes have entrezid


GO = enrichGO(gene = bluehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 261


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# "CYP2D6" "NR1H3"  "ZNF358" "DNAJC2" "LBX2"   "ZNF76"  "NR1I3"  "ZBTB48" "CEBPZ" 


KEGG = enrichKEGG(gene = bluehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 11

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 4 genes 

KEGG_geneID_uniq 
# "ZNF76"  "CYP2D6" "NR1H3"  "NR1I3" 

# Aquí no se hace una selección estratificada de TFs y lncRNAs debido a que no
# la red por si misma se hizo más pequeña.


#-------------------------Obtener la matriz de expresión------------------------
### Para todos los genes
blueallgene_TF_lncRNA_CYP2D6 = readRDS("WGCNA/Higado/blueallgene_TF_lncRNA_CYP2D6.rds")
dim(blueallgene_TF_lncRNA_CYP2D6) 
## 321  genes 
table(blueallgene_TF_lncRNA_CYP2D6$type)
## 56 TFs
## 264 lncRNA
## 1 CYP2D6



head(blueallgene_TF_lncRNA_CYP2D6)

Liver_exprs = readRDS("Bases de datos/Liver_adjust.rds")
dim(Liver_exprs) 
## 24745 213

Liver_exprs[1:3, 1:3]
Liver_exprs = t(Liver_exprs) 
Liver_exprs[1:3, 1:3]


#------------- get all genes exp matrix co-expressed with CYP2D6 ---------------

TF_gene = blueallgene_TF_lncRNA_CYP2D6[blueallgene_TF_lncRNA_CYP2D6$type == "humanTF", ]
TF_gene 
## 56 TFs

blueallgene_TF_exprs = Liver_exprs[, match(TF_gene$gene_id, colnames(Liver_exprs))]
dim(blueallgene_TF_exprs) 
## 213 56

blueallgene_TF_exprs[1:3, ]
colnames(blueallgene_TF_exprs)
colnames(blueallgene_TF_exprs) = blueallgene_TF_lncRNA_CYP2D6$Description[match(colnames(blueallgene_TF_exprs),   
                                                                                blueallgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(blueallgene_TF_exprs)



lncRNA_gene = blueallgene_TF_lncRNA_CYP2D6[blueallgene_TF_lncRNA_CYP2D6$type == "lncRNA", ]
head(lncRNA_gene)
nrow(lncRNA_gene) 
## 264 lncRNAs

blueallgene_lncRNA_exprs = Liver_exprs[, match(lncRNA_gene$gene_id, colnames(Liver_exprs))]
dim(blueallgene_lncRNA_exprs) 
## 213 264

blueallgene_lncRNA_exprs[1:3, 1:3]
colnames(blueallgene_lncRNA_exprs)
colnames(blueallgene_lncRNA_exprs) = blueallgene_TF_lncRNA_CYP2D6$Description[match(colnames(blueallgene_lncRNA_exprs),   
                                                                                    blueallgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(blueallgene_lncRNA_exprs)




CYP2D6_gene = blueallgene_TF_lncRNA_CYP2D6[blueallgene_TF_lncRNA_CYP2D6$Description == "CYP2D6", ]
CYP2D6_gene 

blue_CYP2D6_exprs = Liver_exprs[, match(CYP2D6_gene$gene_id, colnames(Liver_exprs))]
length(blue_CYP2D6_exprs) 
## 213
head(blue_CYP2D6_exprs)

blue_CYP2D6_exprs = data.frame(blue_CYP2D6_exprs) 
head(blue_CYP2D6_exprs)

colnames(blue_CYP2D6_exprs) = "CYP2D6"
head(blue_CYP2D6_exprs)

### integration of exp matrix
blueallgene_TF_lncRNA_CYP2D6_exprs = cbind(CYP2D6 = blue_CYP2D6_exprs,
                                           blueallgene_TF_exprs,
                                           blueallgene_lncRNA_exprs)





dim(blueallgene_TF_lncRNA_CYP2D6_exprs)  
## 213 321


colnames(blueallgene_TF_lncRNA_CYP2D6_exprs)

saveRDS(blueallgene_TF_lncRNA_CYP2D6_exprs, file = "Bases de datos/blueallgene_TF_lncRNA_CYP2D6_exprs.rds")



### Para los HUBgenes
# Se carga la base que tiene incluido a CYP2D6
bluehubgene_TF_lncRNA_CYP2D6 = readRDS("WGCNA/Higado/bluehubgene_TF_lncRNA_CYP2D6.rds")
dim(bluehubgene_TF_lncRNA_CYP2D6) 
## 22  genes 
table(bluehubgene_TF_lncRNA_CYP2D6$type)
## 9 TFs
## 12 lncRNA
## 1 CYP2D6



head(bluehubgene_TF_lncRNA_CYP2D6)

Liver_exprs = readRDS("Bases de datos/Liver_adjust.rds")
dim(Liver_exprs) 
## 24745 213

Liver_exprs[1:3, 1:3]
Liver_exprs = t(Liver_exprs) 
Liver_exprs[1:3, 1:3]


#------------- get all genes exp matrix co-expressed with CYP2D6 ---------------

TF_gene = bluehubgene_TF_lncRNA_CYP2D6[bluehubgene_TF_lncRNA_CYP2D6$type == "humanTF", ]
TF_gene 
## 9 TFs

bluehubgene_TF_exprs = Liver_exprs[, match(TF_gene$gene_id, colnames(Liver_exprs))]
dim(bluehubgene_TF_exprs) 
## 213 9

bluehubgene_TF_exprs[1:3, ]
colnames(bluehubgene_TF_exprs)
colnames(bluehubgene_TF_exprs) = bluehubgene_TF_lncRNA_CYP2D6$Description[match(colnames(bluehubgene_TF_exprs),   
                                                                                bluehubgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(bluehubgene_TF_exprs)





lncRNA_gene = bluehubgene_TF_lncRNA_CYP2D6[bluehubgene_TF_lncRNA_CYP2D6$type == "lncRNA", ]
lncRNA_gene 
## 12 lncRNAs

bluehubgene_lncRNA_exprs = Liver_exprs[, match(lncRNA_gene$gene_id, colnames(Liver_exprs))]
dim(bluehubgene_lncRNA_exprs) 
## 213 12

bluehubgene_lncRNA_exprs[1:3, 1:3]
colnames(bluehubgene_lncRNA_exprs)
colnames(bluehubgene_lncRNA_exprs) = bluehubgene_TF_lncRNA_CYP2D6$Description[match(colnames(bluehubgene_lncRNA_exprs),   
                                                                                    bluehubgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(bluehubgene_lncRNA_exprs)




CYP2D6_gene = bluehubgene_TF_lncRNA_CYP2D6[bluehubgene_TF_lncRNA_CYP2D6$Description == "CYP2D6", ]
CYP2D6_gene 

blue_CYP2D6_exprs = Liver_exprs[, match(CYP2D6_gene$gene_id, colnames(Liver_exprs))]
length(blue_CYP2D6_exprs) 
## 213
head(blue_CYP2D6_exprs)

blue_CYP2D6_exprs = data.frame(blue_CYP2D6_exprs) 
head(blue_CYP2D6_exprs)

colnames(blue_CYP2D6_exprs) = "CYP2D6"
head(blue_CYP2D6_exprs)

### integration of exp matrix
bluehubgene_TF_lncRNA_CYP2D6_exprs = cbind(CYP2D6 = blue_CYP2D6_exprs,
                                           bluehubgene_TF_exprs,
                                           bluehubgene_lncRNA_exprs)





dim(bluehubgene_TF_lncRNA_CYP2D6_exprs)  
## 213 22


colnames(bluehubgene_TF_lncRNA_CYP2D6_exprs)

#saveRDS(bluehubgene_TF_lncRNA_CYP2D6_exprs, file = "Bases de datos/bluehubgene_TF_lncRNA_CYP2D6_exprs.rds")

#--------------Exportar a SPSS para análisis de regresión-----------------------
### El exporte a SPSS para el análisis los genes está después de hacer
# el análisis de Bonferroni para los 80 reguladores con mayor weight


### Para los HUBgenes
bluehubgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/bluehubgene_TF_lncRNA_CYP2D6_exprs.rds")

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = bluehubgene_TF_lncRNA_CYP2D6_exprs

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
write_sav(df_spss, "Regresion por pasos/Higado_completo_blue.sav")

write.csv(df_spss, "Regresion por pasos/Higado_completo_blue.csv")

#-----------------------------Análisis de relación------------------------------
# En esta parte del código se determina la correlación biológica y la magnitud 
# estadística de cada interacción usando bicor.

# Debido a que hay muchos genes, si se imprime el texto en todas las celdas se 
# hará ilegible.

### Para todos los genes
# Se calcula bicor y los p-valores sobre la matríz de los genes

library(WGCNA)

dat_bicor = bicorAndPvalue(blueallgene_TF_lncRNA_CYP2D6_exprs)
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
          file = "WGCNA/Higado/CYP2D6_regulators_bicor_pvalues_allgenesblue.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Higado/CYP2D6_regulatory_heatmap_blueallgenes.png",
    width = 39,
    height = 38,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(blueallgene_TF_lncRNA_CYP2D6_exprs),
  yLabels = colnames(blueallgene_TF_lncRNA_CYP2D6_exprs),
  ySymbols = colnames(blueallgene_TF_lncRNA_CYP2D6_exprs),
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

# Se calcula bicor y los p-valores sobre la matríz de los genes

library(WGCNA)

dat_bicor = bicorAndPvalue(bluehubgene_TF_lncRNA_CYP2D6_exprs)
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
          file = "WGCNA/Higado/CYP2D6_regulators_bicor_pvalues.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Higado/CYP2D6_regulatory_heatmap.png",
    width = 12,
    height = 11,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(bluehubgene_TF_lncRNA_CYP2D6_exprs),
  yLabels = colnames(bluehubgene_TF_lncRNA_CYP2D6_exprs),
  ySymbols = colnames(bluehubgene_TF_lncRNA_CYP2D6_exprs),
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

# Se cargan los nodos
nodes_liver_weight = read.table(
  file = "WGCNA/Higado/CYP2D6_TF_lncRNA_nodesweight_blueall.txt",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)
dim(nodes_liver_weight)
# 321 genes

# Se excluye a CYP2D6
regulators = nodes_liver_weight[nodes_liver_weight$Description != "CYP2D6", ]

# Se ordena de mayor a menor por weight
regulators = regulators[order(regulators$weight, decreasing = TRUE), ]

# Se eleccionan los 80 con mayor weight
top80_nodes = head(regulators, 80)
dim(top80_nodes) #80
top80_genes = top80_nodes$Description
table(top80_nodes$type)
# humanTF  lncRNA 
# 27       53

# Se carga la matriz de expresión
blueallgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/blueallgene_TF_lncRNA_CYP2D6_exprs.rds")
dim(blueallgene_TF_lncRNA_CYP2D6_exprs)
#213 321

# Se extrae el subconjunto de los genes que se analizarán para la corrección
top80_exprs = blueallgene_TF_lncRNA_CYP2D6_exprs[, c("CYP2D6", top80_genes), drop = FALSE]
dim(top80_exprs)
# 213  81

# Se guarda la base
saveRDS(top80_exprs, file = "Bases de datos/Expresion_lncRNA_TF_CYP2D6_top80_blueallgenes.rds")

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
          file = "Correccion_bonferroni/Tabla_higado_todos_blueall.csv",
          row.names = FALSE)

#-----------------Exportar a SPSS para regresión por pasos----------------------
# PARA TODOS LOS GENES

### Para todos los genes
top80_exprs = readRDS("Bases de datos/Expresion_lncRNA_TF_CYP2D6_top80_blueallgenes")
dim(top80_exprs)
# 213 81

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
write_sav(df_spss, "Regresion por pasos/Higado/Higado_completo_top80_blueall.sav")

write.csv(df_spss, "Regresion por pasos/Higado/Higado_completo_top80_blueall.csv")


#-------------------Corrección de Bonferroni para los HUBgenes------------------


### Para los HUBgenes
library(WGCNA)

bluehubgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/bluehubgene_TF_lncRNA_CYP2D6_exprs.rds")
dim(bluehubgene_TF_lncRNA_CYP2D6_exprs)


bluehubgene_TF_lncRNA_nodes = readRDS(file = "WGCNA/Higado/bluehubgene_TF_lncRNA.rds")
dim(bluehubgene_TF_lncRNA_nodes)


dat_bicor = bicorAndPvalue(bluehubgene_TF_lncRNA_CYP2D6_exprs)
correlations = dat_bicor$bicor
p_values = dat_bicor$p

# Se extraen las correlaciones contra CYP2D6, excluyendo a CYP2D6
regulators = setdiff(colnames(correlations), "CYP2D6")
m_test = length(regulators) 
print(m_test) # 21 correlaciones sin CYP2D6


cyp2d6_cors = correlations["CYP2D6", regulators]
cyp2d6_pvals = p_values["CYP2D6", regulators]

bonferroni_cutoff = 0.05/ m_test

# Se cruzan los metadatos
idx_nodes = match(regulators, bluehubgene_TF_lncRNA_nodes$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = bluehubgene_TF_lncRNA_nodes$ENSEMBL[idx_nodes],
  Regulator_type = bluehubgene_TF_lncRNA_nodes$type[idx_nodes],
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
          file = "Correccion_bonferroni/Tabla_higado_todos_blue.csv",
          row.names = FALSE)

### Filtro de aristas y nodos para Cytoscape, se hará por


#---------------------------------Intestino-------------------------------------
# Carga de los datos a anotar

turquoise_geneinfo = readRDS("Enriquecimiento/Intestino/turquoise_geneinfo_ID_transform.rds") 
dim(turquoise_geneinfo) 
## 6184 genes

head(turquoise_geneinfo)
fivenum(abs(turquoise_geneinfo$kME)) # 0.2998228 - 0.9790193

turquoise_hubgeneinfo = readRDS("WGCNA/Intestino/turquoise_hubgene_info.rds")
dim(turquoise_hubgeneinfo) 
## 1717 genes

head(turquoise_hubgeneinfo)
turquoise_hubgeneinfo = turquoise_geneinfo[match(turquoise_hubgeneinfo$gene_id, turquoise_geneinfo$gene_id),]
dim(turquoise_hubgeneinfo) 
# 1717 genes

head(turquoise_hubgeneinfo)

# Se verifica que el valor mínimo sea de 0.8 como el punto de corte establecido.
min(abs(turquoise_hubgeneinfo$kME)) # 0.8000632



CytoscapeInput_edges_turquoise = read.table("WGCNA/Intestino/CytoscapeInput-edges-turquoise.txt", header = T)
CytoscapeInput_nodes_turquoise = read.table("WGCNA/Intestino/CytoscapeInput-nodes-turquoise.txt", sep = "\t", header = T)


dim(CytoscapeInput_edges_turquoise) 
## 814268        6

head(CytoscapeInput_edges_turquoise)
dim(CytoscapeInput_nodes_turquoise) 
## 4421 3

head(CytoscapeInput_nodes_turquoise)
fivenum(CytoscapeInput_edges_turquoise$weight) 
## 0.245-0.3887441


CYP2D6_info = CytoscapeInput_nodes_turquoise[match("CYP2D6", CytoscapeInput_nodes_turquoise$altName), ] 
CYP2D6_info

#                nodeName    altName    nodeAttr.nodesPresent...
# 4268 ENSG00000100197.23     CYP2D6                   turquoise


#----------------- get genes directly co-expressed with CY2D6 ------------------
### Para todos los genes
# Se calculan las aristas entre todos los genes
turquoise_allgene_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoise_geneinfo$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoise_geneinfo$gene_id), ]
dim(turquoise_allgene_edges)  
## 11608536 edges

head(turquoise_allgene_edges)

saveRDS(turquoise_allgene_edges, file = "WGCNA/Intestino/turquoise_allgene_edges.rds")
write.csv(turquoise_allgene_edges, file ="WGCNA/Intestino/turquoise_allgene_edges.csv", row.names = F)

# Se extraen las aristas de todos los genes que interactúan con CYP2D6
CYP2D6_allgene_edges = turquoise_allgene_edges[(turquoise_allgene_edges$fromNode %in% CYP2D6_info$nodeName) | (turquoise_allgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_allgene_edges) 
# 6031 aristas

# Se ordenan las aristas por weight
CYP2D6_allgene_edges = CYP2D6_allgene_edges[order(CYP2D6_allgene_edges$weight, decreasing = T), ]
head(CYP2D6_allgene_edges)


saveRDS(CYP2D6_allgene_edges, file = "WGCNA/Intestino/CYP2D6_allgene_edges_turquoise.rds")
write.csv(CYP2D6_allgene_edges, file =  "WGCNA/Intestino/CYP2D6_allgene_edges_turquoise.csv", row.names = F)


### Para los HUBgenes
turquoise_hubgene_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoise_hubgeneinfo$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoise_hubgeneinfo$gene_id), ]
dim(turquoise_hubgene_edges)  
## 814268 edges

head(turquoise_hubgene_edges)

saveRDS(turquoise_hubgene_edges, file = "WGCNA/Intestino/turquoise_hubgene_edges.rds")
write.csv(turquoise_hubgene_edges, file ="WGCNA/Intestino/turquoise_hubgene_edges.csv", row.names = F)

CYP2D6_hubgene_edges = turquoise_hubgene_edges[(turquoise_hubgene_edges$fromNode %in% CYP2D6_info$nodeName) | (turquoise_hubgene_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_hubgene_edges) 
# 315 aristas

CYP2D6_hubgene_edges = CYP2D6_hubgene_edges[order(CYP2D6_hubgene_edges$weight, decreasing = T), ]
head(CYP2D6_hubgene_edges)


saveRDS(CYP2D6_hubgene_edges, file = "WGCNA/Intestino/CYP2D6_hubgene_edges_turquoise.rds")
write.csv(CYP2D6_hubgene_edges, file =  "WGCNA/Intestino/CYP2D6_hubgene_edges_turquoise.csv", row.names = F)


#------------------------------Obtener todos los TFs----------------------------
### Para todos los genes
table(turquoise_geneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 388 TFs

TF = intersect(turquoise_geneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# [1] "OVOL1"     "NR5A2"     "HNF1A"     "SATB2"     "OVOL2"     "MYRFL"     "ESRRA"     "FOXA1"     "GRHL2"     "IRF6"     
# [11] "TBX10"     "GATA5"     "HNF1B"     "MNX1"      "MLX"       "BARX2"     "CC2D1A"    "ZNF488"    "TOX3"      "VDR"      
# [21] "ZBTB7B"    "ISX"       "NR1H4"     "SP6"       "GATA6"     "NR1I2"     "CREB3L1"   "HNF4G"     "HNF4A"     "HES2"     
# [31] "FOXA3"     "MYRF"      "ATOH1"     "CEBPG"     "TLX1"      "FOXH1"     "NEUROD1"   "RFX6"      "FEV"       "KLF5"     
# [41] "SPDEF"     "CDX2"      "CEBPA"     "CDX1"      "YBX2"      "ARX"       "ZNF440"    "EHF"       "LCORL"     "PLAGL2"   
# [51] "PAX6"      "TFCP2L1"   "CREB3L3"   "POU5F1"    "ONECUT3"   "MXD1"      "FOXD1"     "FOXA2"     "NR0B2"     "ELF3"     
# [61] "FOXD2"     "MLXIPL"    "HMGB3"     "ZNF711"    "NKX2-2"    "HOXD1"     "ZNF3"      "LCOR"      "RREB1"     "ETV7"     
# [71] "LBX2"      "NPAS2"     "SOX9"      "ZNF165"    "MAF"       "ST18"      "GFI1B"     "HOXA1"     "ZNF823"    "ISL1"     
# [81] "POU2F3"    "ASCL2"     "PAX8"      "ETV2"      "PAX4"      "EMX1"      "INSM1"     "TULP4"     "HOXC11"    "GPBP1L1"  
# [91] "ZNF888"    "OSR2"      "GRHL3"     "ZNF91"     "CREB3L4"   "ETS2"      "DACH1"     "ZNF513"    "ZNF223"    "BATF2"    
# [101] "HES6"      "ZNF622"    "MECOM"     "XBP1"      "FOXP4"     "MESP2"     "NEUROG3"   "NR1H3"     "MYCN"      "ETV4"     
# [111] "ZNF564"    "ZBED1"     "ZSCAN5A"   "TET2"      "ZNF69"     "NCOR1"     "RBCK1"     "PRDM10"    "HOXA11"    "ZNF837"   
# [121] "NFXL1"     "ZNF672"    "ATF5"      "ZNF730"    "ZBTB12"    "ZSCAN25"   "ZNF8"      "ZNF574"    "ZNF669"    "ZNF114"   
# [131] "HESX1"     "ZNF232"    "ZNF616"    "POU3F1"    "ZNF678"    "BATF3"     "CEBPZ"     "ZNF611"    "ZNF407"    "ZNF30"    
# [141] "THAP5"     "ZFX"       "HIVEP1"    "ZNF878"    "HIVEP3"    "SMARCAL1"  "ZNF322"    "ZNF670"    "ZNF143"    "ZNF398"   
# [151] "HBP1"      "ZNF624"    "ZNF558"    "GABPB2"    "ZNF460"    "ZNF500"    "NR1D2"     "ZNF514"    "MIDEAS"    "TBX1"     
# [161] "HES7"      "ZNF222"    "ZNF181"    "ZNF805"    "FOXS1"     "ZNF607"    "ZNF572"    "ZSCAN32"   "JUNB"      "MBD3"     
# [171] "ZNF627"    "ZNF230"    "ZNF865"    "ZNF879"    "TFCP2"     "THAP2"     "YY1"       "TCF25"     "ZNF718"    "MYC"      
# [181] "TERF2"     "ZNF641"    "ZNF511"    "ELK1"      "RFX8"      "ZNF442"    "ZNF484"    "ZNF275"    "ZNF746"    "BHLHE40"  
# [191] "ZNF691"    "CREBL2"    "ISL2"      "HOXD10"    "ZNF772"    "ZNF227"    "ZBTB49"    "SMARCC2"   "GTF2I"     "THAP7"    
# [201] "ZNF547"    "ZNF618"    "ZBTB41"    "TFB1M"     "TWIST1"    "SUB1"      "REST"      "ZFP92"     "ZNF597"    "ZNF585B"  
# [211] "ZNF2"      "GCFC2"     "ZNF37A"    "PIAS2"     "ZBTB39"    "ZNF528"    "ZNF319"    "EGR2"      "ZNF836"    "ZNF263"   
# [221] "IKZF2"     "ZKSCAN3"   "ZNF732"    "FOXI2"     "ZNF573"    "HIVEP2"    "ZNF404"    "ZBTB46"    "ZBTB2"     "RORA"     
# [231] "ZNF595"    "ZNF260"    "ZNF652"    "AHCTF1"    "ZNF264"    "ZNF256"    "ZFAT"      "ZNF48"     "RLF"       "TBX19"    
# [241] "FOXK1"     "PBRM1"     "ZNF699"    "NRF1"      "ZNF461"    "ZNF385A"   "ZNF83"     "TP63"      "ZNF383"    "ZSCAN12"  
# [251] "ZNF567"    "GTF2IRD2B" "ZNF236"    "UBP1"      "RBPJ"      "ZNF281"    "HIC1"      "ZNF773"    "ZNF280C"   "NR2F1"    
# [261] "ZKSCAN7"   "ZNF790"    "PHTF1"     "ZNF777"    "SON"       "ZFP69"     "FOXO1"     "EGR3"      "ZNF160"    "ZNF891"   
# [271] "ZNF467"    "ZNF709"    "ZFP30"     "ZXDA"      "ZEB2"      "MGA"       "NR2C1"     "GZF1"      "ZNF343"    "ZNF391"   
# [281] "MEOX1"     "ZXDB"      "ZNF239"    "ZNF177"    "ZNF609"    "ZNF354B"   "NFKB2"     "ZNF580"    "RORB"      "MEF2D"    
# [291] "ZNF766"    "ZNF117"    "ZBTB20"    "ZNF248"    "ZNF571"    "NR3C1"     "ZZZ3"      "CIZ1"      "ZBTB26"    "ZNF549"   
# [301] "MTA1"      "ZNF781"    "ZNF17"     "ZNF835"    "ZNF829"    "ZNF74"     "ZNF354A"   "ZNF512B"   "ZNF136"    "SOX8"     
# [311] "ZNF639"    "PRDM11"    "ZNF880"    "ZNF302"    "ZNF304"    "SLC2A4RG"  "ZNF337"    "ZNF793"    "FOXP1"     "ZNF333"   
# [321] "FOXJ2"     "ESR1"      "ELF2"      "MAF1"      "ZNF559"    "ZNF566"    "ATF2"      "ZNF14"     "MECP2"     "ZNF146"   
# [331] "THAP11"    "PRRX1"     "ZNF420"    "ZNF331"    "ZNF287"    "ZNF445"    "MYEF2"     "ZNF362"    "ZSCAN26"   "CIC"      
# [341] "KLF2"      "THYN1"     "ZNF142"    "ZNF273"    "ZNF543"    "MLLT10"    "ZNF665"    "AEBP2"     "ZNF582"    "ZNF70"    
# [351] "ARID5B"    "ZNF329"    "EBF1"      "RELA"      "ZNF134"    "ARID5A"    "TCFL5"     "TTF1"      "ZNF354C"   "KLF8"     
# [361] "ZNF519"    "ZNF418"    "ZNF208"    "ZNF286A"   "HSF2"      "ELK3"      "CNBP"      "ZNF510"    "SOX12"     "RARG"     
# [371] "PURB"      "ZNF569"    "PBX2"      "HSF1"      "ZNF626"    "ZFP82"     "ZNF32"     "ZBTB10"    "TRPS1"     "BBX"      
# [381] "ZNF496"    "ZNF532"    "ZNF382"    "ZFP36L1"   "SETBP1"    "ZBTB4"     "PRDM8"     "JAZF1" 
turquoiseallgene_TF = turquoise_geneinfo[match(TF, turquoise_geneinfo$org.Hs.eg.db_Symbol), ]
turquoiseallgene_TF$type = rep("humanTF", nrow(turquoiseallgene_TF))
dim(turquoiseallgene_TF) 
# 107 7

head(turquoiseallgene_TF)

saveRDS(turquoiseallgene_TF, file = "WGCNA/Intestino/turquoiseallgene_TF.rds")
write.csv(turquoiseallgene_TF, file = "WGCNA/Intestino/turquoiseallgene_TF.csv", row.names = F)


# Se calculan las aristas de todos los TFs en el módulo
TF_all_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoiseallgene_TF$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoiseallgene_TF$gene_id), ]
dim(TF_edges)  
## 1450179 edges with above TFs

head(TF_all_edges)

TF_edgesall_gene = c(TF_all_edges$fromNode, TF_all_edges$toNode)
length(TF_edgesall_gene) 
## 2900358

head(TF_edgesall_gene)
TF_edgesall_gene_uniq = unique(TF_edgesall_gene)
length(TF_edgesall_gene_uniq) 
## 6184 genes with above TFs

# Se buscan todos los TFs que tengan interacciones con CYP2D6
CYP2D6_TF_edgesall = TF_all_edges[(TF_all_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edgesall) 
## 383 TFs

# Se ordenan por weight de mayor a menor
CYP2D6_TF_edgesall = CYP2D6_TF_edgesall[order(CYP2D6_TF_edgesall$weight, decreasing = T), ]
head(CYP2D6_TF_edgesall)

# Se generan los nodos a partir de las aristas
# Como la red es usigned (no firmada) las correlaciones negativas no se penalizan
# por lo que CYP2D6 puede aparecer tanto en fromNode como en toNode, por los 
# valores de la red TOM cuando se exporta a Cytoscape. Por esta razón se usará
# un ifelse con unique para conservar el orden de la tabla ordenada por weight.

CYP2D6_TF_nodesall_ids = unique(ifelse(
  CYP2D6_TF_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_TF_edgesall$toNode,
  CYP2D6_TF_edgesall$fromNode))
length(CYP2D6_TF_nodesall_ids)
# 383 nodos

CYP2D6_TF_nodesall = turquoise_geneinfo[match(CYP2D6_TF_nodesall_ids, turquoise_geneinfo$gene_id), ]
CYP2D6_TF_nodesall$type = rep("humanTF", nrow(CYP2D6_TF_nodesall))
dim(CYP2D6_TF_nodesall) 
# 383 7

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)


# Se guardan las aristas
saveRDS(CYP2D6_TF_edgesall, file = "WGCNA/Intestino/CYP2D6_TF_edges_turquoiseall.rds")
write.csv(CYP2D6_TF_edgesall, file = "WGCNA/Intestino/CYP2D6_TF_edges_turquoiseall.csv", row.names = F)

# Se guardan los nodos
saveRDS(CYP2D6_TF_nodesall, file = "WGCNA/Intestino/CYP2D6_TF_nodes_turquoiseall.rds")
write.csv(CYP2D6_TF_nodesall, file = "WGCNA/Intestino/CYP2D6_TF_nodes_turquoiseall.csv", row.names = F)


### Para los HUBgenes
table(turquoise_hubgeneinfo$org.Hs.eg.db_Symbol %in% humanTF$Symbol)  
# 107 TFs

TF = intersect(turquoise_hubgeneinfo$org.Hs.eg.db_Symbol, humanTF$Symbol)
TF 
# [1]   "OVOL1"   "NR5A2"   "HNF1A"   "SATB2"   "OVOL2"   "MYRFL"   "ESRRA"   "FOXA1"   "GRHL2"  
# [10]  "IRF6"    "TBX10"   "GATA5"   "HNF1B"   "MNX1"    "MLX"     "BARX2"   "CC2D1A"  "ZNF488" 
# [19]  "TOX3"    "VDR"     "ZBTB7B"  "ISX"     "NR1H4"   "SP6"     "GATA6"   "NR1I2"   "CREB3L1"
# [28]  "HNF4G"   "HNF4A"   "HES2"    "FOXA3"   "MYRF"    "ATOH1"   "CEBPG"   "TLX1"    "FOXH1"  
# [37]  "NEUROD1" "RFX6"    "FEV"     "KLF5"    "SPDEF"   "CDX2"    "CEBPA"   "CDX1"    "YBX2"   
# [46]  "ARX"     "ZNF440"  "EHF"     "LCORL"   "PLAGL2"  "PAX6"    "TFCP2L1" "CREB3L3" "POU5F1" 
# [55]  "ONECUT3" "MXD1"    "FOXD1"   "FOXA2"   "NR0B2"   "ELF3"    "FOXD2"   "MLXIPL"  "HMGB3"  
# [64]  "ZNF711"  "NKX2-2"  "HOXD1"   "ZNF3"    "LCOR"    "RREB1"   "ETV7"    "LBX2"    "EBF1"   
# [73]  "RELA"    "ZNF134"  "ARID5A"  "TCFL5"   "TTF1"    "ZNF354C" "KLF8"    "ZNF519"  "ZNF418" 
# [82]  "ZNF208"  "ZNF286A" "HSF2"    "ELK3"    "CNBP"    "ZNF510"  "SOX12"   "RARG"    "PURB"   
# [91]  "ZNF569"  "PBX2"    "HSF1"    "ZNF626"  "ZFP82"   "ZNF32"   "ZBTB10"  "TRPS1"   "BBX"    
# [100] "ZNF496"  "ZNF532"  "ZNF382"  "ZFP36L1" "SETBP1"  "ZBTB4"   "PRDM8"   "JAZF1"  

turquoisehubgene_TF = turquoise_hubgeneinfo[match(TF, turquoise_hubgeneinfo$org.Hs.eg.db_Symbol), ]
turquoisehubgene_TF$type = rep("humanTF", nrow(turquoisehubgene_TF))
dim(turquoisehubgene_TF) 
# 107 7

head(turquoisehubgene_TF)

saveRDS(turquoisehubgene_TF, file = "WGCNA/Intestino/turquoisehubgene_TF.rds")
write.csv(turquoisehubgene_TF, file = "WGCNA/Intestino/turquoisehubgene_TF.csv", row.names = F)



TF_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoisehubgene_TF$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoisehubgene_TF$gene_id), ]
dim(TF_edges)  
## 85513 edges with above TFs

head(TF_edges)

TF_edges_gene = c(TF_edges$fromNode, TF_edges$toNode)
length(TF_edges_gene) 
## 171026

head(TF_edges_gene)
TF_edges_gene_uniq = unique(TF_edges_gene)
length(TF_edges_gene_uniq) 
## 3867 genes with above TFs

CYP2D6_TF_edges = TF_edges[(TF_edges$fromNode %in% CYP2D6_info$nodeName) | (TF_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_TF_edges) 
## 21 TFs

CYP2D6_TF_edges = CYP2D6_TF_edges[order(CYP2D6_TF_edges$weight, decreasing = T), ]
head(CYP2D6_TF_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_TF_nodes_ids = unique(CYP2D6_TF_edges$fromNode)
length(CYP2D6_TF_nodes_ids)
# 21

CYP2D6_TF_nodes = turquoise_hubgeneinfo[match(CYP2D6_TF_nodes_ids, turquoise_hubgeneinfo$gene_id), ]
CYP2D6_TF_nodes$type = rep("humanTF", nrow(CYP2D6_TF_nodes))
dim(CYP2D6_TF_nodes) 
# 21 7

### Esto no se usa porque no tengo otro gen para comparar
# ## integrate three CYP3A co-expressed TFs
# CYP3A4.5.7_TF_edegs = rbind(CYP3A4_TF_edegs, CYP3A5_TF_edegs, CYP3A7_TF_edegs)
# dim(CYP3A4.5.7_TF_edegs) 
# ## 15 edges
# 
# head(CYP3A4.5.7_TF_edegs)



saveRDS(CYP2D6_TF_edges, file = "WGCNA/Intestino/CYP2D6_TF_edegs_turquoise.rds")
write.csv(CYP2D6_TF_edges, file = "WGCNA/Intestino/CYP2D6_TF_edegs_turquoise.csv", row.names = F)




#------------------------------ get all lncRNAs --------------------------------
### Para todos los genes
head(Gencode_lncRNA)
table(turquoise_geneinfo$gene_id %in% Gencode_lncRNA$gene_id)  
## 1904 lncRNAs

lncRNA = intersect(turquoise_geneinfo$gene_id, Gencode_lncRNA$gene_id)
lncRNA

turquoiseallgene_lncRNA = turquoise_geneinfo[match(lncRNA, turquoise_geneinfo$gene_id), ]
turquoiseallgene_lncRNA$type = rep("lncRNA", nrow(turquoiseallgene_lncRNA))
head(turquoiseallgene_lncRNA)

turquoiseallgene_lncRNA$gene_type = Gencode_lncRNA[match(turquoiseallgene_lncRNA$gene_id, Gencode_lncRNA$gene_id), "gene_type"]
head(turquoiseallgene_lncRNA)

saveRDS(turquoiseallgene_lncRNA, file = "WGCNA/Intestino/turquoiseallgene_lncRNA.rds")
write.csv(turquoiseallgene_lncRNA, file = "WGCNA/Intestino/turquoiseallgene_lncRNA.csv", row.names = F)

# Se buscan todas las aristas de los lncRNAs
lncRNA_all_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoiseallgene_lncRNA$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoiseallgene_lncRNA$gene_id), ]
dim(lncRNA_all_edges)  
## 5302404  edges

head(lncRNA_all_edges)


lncRNA_edgesall_gene = c(lncRNA_all_edges$fromNode, lncRNA_all_edges$toNode)
length(lncRNA_edgesall_gene) 
## 10604808

head(lncRNA_edgesall_gene)
lncRNA_edgesall_gene_uniq = unique(lncRNA_edgesall_gene)
length(lncRNA_edgesall_gene_uniq) 
## 6184 genes

# Se extraen todos los lncRNAs que interactúan con CYP2D6
CYP2D6_lncRNA_edgesall = lncRNA_all_edges[(lncRNA_all_edges$fromNode %in% CYP2D6_info$nodeName) | (lncRNA_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_lncRNA_edgesall) 
## 1842 lncRNAs

# Ordenan de mayor a menor por weight
CYP2D6_lncRNA_edgesall = CYP2D6_lncRNA_edgesall[order(CYP2D6_lncRNA_edgesall$weight, decreasing = T), ]
head(CYP2D6_lncRNA_edgesall)

# Se generan los nodos a partir de las aristas
CYP2D6_lncRNA_nodesall_ids = unique(ifelse(
  CYP2D6_lncRNA_edgesall$fromNode == CYP2D6_info$nodeName,
  CYP2D6_lncRNA_edgesall$toNode,
  CYP2D6_lncRNA_edgesall$fromNode))
length(CYP2D6_lncRNA_nodesall_ids)
# 1842

CYP2D6_lncRNA_nodesall = turquoise_geneinfo[match(CYP2D6_lncRNA_nodesall_ids, turquoise_geneinfo$gene_id), ]
CYP2D6_lncRNA_nodesall$type = rep("lncRNA", nrow(CYP2D6_lncRNA_nodesall))
dim(CYP2D6_lncRNA_nodesall) 
# 1842 7

# Esta parte no se hace porque no tengo otros genes para comparar.
# ## integrate
# CYP3A4.5.7_lncRNA_edegs = rbind(CYP3A4_lncRNA_edegs, CYP3A5_lncRNA_edegs, CYP3A7_lncRNA_edegs)
# dim(CYP3A4.5.7_lncRNA_edegs) 
# ## 45 edges
# 
# head(CYP3A4.5.7_lncRNA_edegs)


# Se guardan las aristas
saveRDS(CYP2D6_lncRNA_edgesall, file = "WGCNA/Intestino/CYP2D6_lncRNA_edges_turquoiseall.rds")
write.csv(CYP2D6_lncRNA_edgesall, file = "WGCNA/Intestino/CYP2D6_lncRNA_edges_turquoiseall.csv", row.names = F)

# Se guardan los nodos
saveRDS(CYP2D6_lncRNA_nodesall, file = "WGCNA/Intestino/CYP2D6_lncRNA_nodes_turquoiseall.rds")
write.csv(CYP2D6_lncRNA_nodesall, file = "WGCNA/Intestino/CYP2D6_lncRNA_nodes_turquoiseall.csv", row.names = F)


### Para los HUBgenes
head(Gencode_lncRNA)
table(turquoise_hubgeneinfo$gene_id %in% Gencode_lncRNA$gene_id)  
## 312 lncRNAs

lncRNA = intersect(turquoise_hubgeneinfo$gene_id, Gencode_lncRNA$gene_id)
lncRNA

turquoisehubgene_lncRNA = turquoise_hubgeneinfo[match(lncRNA, turquoise_hubgeneinfo$gene_id), ]
turquoisehubgene_lncRNA$type = rep("lncRNA", nrow(turquoisehubgene_lncRNA))
head(turquoisehubgene_lncRNA)

turquoisehubgene_lncRNA$gene_type = Gencode_lncRNA[match(turquoisehubgene_lncRNA$gene_id, Gencode_lncRNA$gene_id), "gene_type"]
head(turquoisehubgene_lncRNA)

saveRDS(turquoisehubgene_lncRNA, file = "WGCNA/Intestino/turquoisehubgene_lncRNA.rds")
write.csv(turquoisehubgene_lncRNA, file = "WGCNA/Intestino/turquoisehubgene_lncRNA.csv", row.names = F)


lncRNA_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoisehubgene_lncRNA$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoisehubgene_lncRNA$gene_id), ]
dim(lncRNA_edges)  
## 161780 edges

head(lncRNA_edges)


lncRNA_edges_gene = c(lncRNA_edges$fromNode, lncRNA_edges$toNode)
length(lncRNA_edges_gene) 
## 323560

head(lncRNA_edges_gene)
lncRNA_edges_gene_uniq = unique(lncRNA_edges_gene)
length(lncRNA_edges_gene_uniq) 
## 3929 genes


CYP2D6_lncRNA_edges = lncRNA_edges[(lncRNA_edges$fromNode %in% CYP2D6_info$nodeName) | (lncRNA_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_lncRNA_edges) 
## 29 lncRNAs

CYP2D6_lncRNA_edges = CYP2D6_lncRNA_edges[order(CYP2D6_lncRNA_edges$weight, decreasing = T), ]
head(CYP2D6_lncRNA_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_lncRNA_nodes_ids = unique(CYP2D6_lncRNA_edges$fromNode)
length(CYP2D6_lncRNA_nodes_ids)
# 29

CYP2D6_lncRNA_nodes = turquoise_hubgeneinfo[match(CYP2D6_lncRNA_nodes_ids, turquoise_hubgeneinfo$gene_id), ]
CYP2D6_lncRNA_nodes$type = rep("lncRNA", nrow(CYP2D6_lncRNA_nodes))
dim(CYP2D6_lncRNA_nodes) 
# 29 7

# Esta parte no se hace porque no tengo otros genes para comparar.
# ## integrate
# CYP3A4.5.7_lncRNA_edegs = rbind(CYP3A4_lncRNA_edegs, CYP3A5_lncRNA_edegs, CYP3A7_lncRNA_edegs)
# dim(CYP3A4.5.7_lncRNA_edegs) 
# ## 45 edges
# 
# head(CYP3A4.5.7_lncRNA_edegs)



saveRDS(CYP2D6_lncRNA_edges, file = "WGCNA/Intestino/CYP2D6_lncRNA_edges_turquoise.rds")
write.csv(CYP2D6_lncRNA_edges, file = "WGCNA/Intestino/CYP2D6_lncRNA_edges_turquoise.csv", row.names = F)



#------------------------------ get all miRNAs ---------------------------------
### Para todos los genes
table(turquoise_geneinfo$gene_id %in% Gencode_miRNA$gene_id)  
# 2 miRNAs

miRNA = intersect(turquoise_geneinfo$gene_id, Gencode_miRNA$gene_id)
miRNA 
## "ENSG00000207650.1" "ENSG00000207554.1"


turquoiseallgene_miRNA = turquoise_geneinfo[match(miRNA, turquoise_geneinfo$gene_id), ]
turquoiseallgene_miRNA$type = rep("miRNA", nrow(turquoiseallgene_miRNA))
head(turquoiseallgene_miRNA)

saveRDS(turquoiseallgene_miRNA, file = "WGCNA/Intestino/turquoiseallgene_miRNA.rds")
write.csv(turquoiseallgene_miRNA, file =  "WGCNA/Intestino/turquoiseallgene_miRNA.csv", row.names = F)


miRNA_all_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoiseallgene_miRNA$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoiseallgene_miRNA$gene_id), ]
dim(miRNA_all_edges)  
## 4150 genes

head(miRNA_all_edges)

miRNA_edgesall_gene = c(miRNA_all_edges$fromNode, miRNA_all_edges$toNode)
length(miRNA_edgesall_gene) 
## 8300

head(miRNA_edgesall_gene)
miRNA_edgesall_gene_uniq = unique(miRNA_edgesall_gene)
length(miRNA_edgesall_gene_uniq) 
## 2507 

# Se calculan los miRNAs con interacción con CYP2D6
CYP2D6_miRNA_edgesall = miRNA_all_edges[(miRNA_all_edges$fromNode %in% CYP2D6_info$nodeName) | (miRNA_all_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_miRNA_edgesall) 
## 2 miRNA

CYP2D6_miRNA_edgesall = CYP2D6_miRNA_edgesall[order(CYP2D6_miRNA_edgesall$weight, decreasing = T), ]
head(CYP2D6_miRNA_edgesall)

# Se generan los nodos a partir de las aristas
CYP2D6_miRNA_nodesall_ids = unique(CYP2D6_miRNA_edgesall$fromNode)
length(CYP2D6_miRNA_nodesall_ids)
# 2

CYP2D6_miRNA_nodesall = turquoise_geneinfo[match(CYP2D6_miRNA_nodesall_ids, turquoise_geneinfo$gene_id), ]
CYP2D6_miRNA_nodesall$type = rep("miRNA", nrow(CYP2D6_miRNA_nodesall))
dim(CYP2D6_miRNA_nodesall) 
# 2 7

# Esto no se hace porque no tengo genes para comparar
# ## integrate
# CYP3A4.5.7_miRNA_edegs = rbind(CYP3A4_miRNA_edegs, CYP3A5_miRNA_edegs, CYP3A7_miRNA_edegs)
# dim(CYP3A4.5.7_miRNA_edegs) 
# ## 3 edges
# 
# head(CYP3A4.5.7_miRNA_edegs)


# Se guardan las aristas
saveRDS(CYP2D6_miRNA_edgesall, file = "WGCNA/Intestino/CYP2D6_miRNA-edges-turquoiseall.rds")
write.csv(CYP2D6_miRNA_edgesall, file =  "WGCNA/Intestino/CYP2D6_miRNA-edges-turquoiseall.csv", row.names = F)

# Se guardan los nodos
saveRDS(CYP2D6_miRNA_nodesall, file = "WGCNA/Intestino/CYP2D6_miRNA_nodes_turquoiseall.rds")
write.csv(CYP2D6_miRNA_nodesall, file = "WGCNA/Intestino/CYP2D6_miRNA_nodes_turquoiseall.csv", row.names = F)



### Para los HUBgenes
table(turquoise_hubgeneinfo$gene_id %in% Gencode_miRNA$gene_id)  
## 0 miRNA | No se encontró ningún miRNA

miRNA = intersect(turquoise_hubgeneinfo$gene_id, Gencode_miRNA$gene_id)
miRNA 
## ----


turquoisehubgene_miRNA = turquoise_hubgeneinfo[match(miRNA, turquoise_hubgeneinfo$gene_id), ]
turquoisehubgene_miRNA$type = rep("miRNA", nrow(turquoisehubgene_miRNA))
head(turquoisehubgene_miRNA)

saveRDS(turquoisehubgene_miRNA, file = "WGCNA/Intestino/turquoisehubgene_miRNA.rds")
write.csv(turquoisehubgene_miRNA, file =  "WGCNA/Intestino/turquoisehubgene_miRNA.csv", row.names = F)


miRNA_edges = CytoscapeInput_edges_turquoise[(CytoscapeInput_edges_turquoise$fromNode %in% turquoisehubgene_miRNA$gene_id) | (CytoscapeInput_edges_turquoise$toNode %in% turquoisehubgene_miRNA$gene_id), ]
dim(miRNA_edges)  
## 0 genes

head(miRNA_edges)

miRNA_edges_gene = c(miRNA_edges$fromNode, miRNA_edges$toNode)
length(miRNA_edges_gene) 
## 0

head(miRNA_edges_gene)
miRNA_edges_gene_uniq = unique(miRNA_edges_gene)
length(miRNA_edges_gene_uniq) 
## 0 


CYP2D6_miRNA_edges = miRNA_edges[(miRNA_edges$fromNode %in% CYP2D6_info$nodeName) | (miRNA_edges$toNode %in% CYP2D6_info$nodeName), ]
dim(CYP2D6_miRNA_edges) 
## 0 miRNA
## [No name]

CYP2D6_miRNA_edges = CYP2D6_miRNA_edges[order(CYP2D6_miRNA_edges$weight, decreasing = T), ]
head(CYP2D6_miRNA_edges)

# Se generan los nodos a partir de las aristas
CYP2D6_miRNA_nodes_ids = unique(CYP2D6_miRNA_edges$fromNode)
length(CYP2D6_miRNA_nodes_ids)
# 0

CYP2D6_miRNA_nodes = turquoise_hubgeneinfo[match(CYP2D6_miRNA_nodes_ids, turquoise_hubgeneinfo$gene_id), ]
CYP2D6_miRNA_nodes$type = rep("miRNA", nrow(CYP2D6_miRNA_nodes))
dim(CYP2D6_miRNA_nodes) 
# 0 7

# Esto no se hace porque no tengo genes para comparar
# ## integrate
# CYP3A4.5.7_miRNA_edegs = rbind(CYP3A4_miRNA_edegs, CYP3A5_miRNA_edegs, CYP3A7_miRNA_edegs)
# dim(CYP3A4.5.7_miRNA_edegs) 
# ## 3 edges
# 
# head(CYP3A4.5.7_miRNA_edegs)



saveRDS(CYP2D6_miRNA_edges, file = "WGCNA/Intestino/CYP2D6_miRNA-edges-turquoise.rds")
write.csv(CYP2D6_miRNA_edges, file =  "WGCNA/Intestino/CYP2D6_miRNA-edges-turquoise.csv", row.names = F)

#--------------Unión de las aristas de los TFs, lncRNAs y miRNAs----------------

### Para todos los genes
# Aquí se agregaron los 2 miRNAs que se encontraron para que la base esté
# completa con todos los hallazgos. En realidad no afecta a los análisis
# posteriores porque no están dentro del top 80.
CYP2D6_TF_lncRNA_edgesall = rbind(CYP2D6_TF_edgesall, CYP2D6_lncRNA_edgesall, CYP2D6_miRNA_edgesall)
dim(CYP2D6_TF_lncRNA_edgesall)
# 2227 aristas

# Se ordenan de nuevo por weight

CYP2D6_TF_lncRNA_edgesall = CYP2D6_TF_lncRNA_edgesall[
  order(CYP2D6_TF_lncRNA_edgesall$weight, decreasing = TRUE),
]
# Se reestablece el orden de las filas
rownames(CYP2D6_TF_lncRNA_edgesall) = NULL

head(CYP2D6_TF_lncRNA_edgesall)

saveRDS(CYP2D6_TF_lncRNA_edgesall, file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.rds")
write.csv(CYP2D6_TF_lncRNA_edgesall, file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.csv", row.names = F)
write.table(CYP2D6_TF_lncRNA_edgesall,
            file =  "WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs  solamente

summary(CYP2D6_TF_edgesall$weight)
#   Min.    1st Qu.     Median       Mean     3rd Qu.   Max. 
# 0.05118   0.09836    0.11881    0.12817     0.14335   0.30204 
summary(CYP2D6_lncRNA_edgesall$weight)
#   Min.     1st Qu.    Median     Mean      3rd Qu.    Max. 
#   0.05001  0.09415    0.11851    0.12103   0.14221    0.29587 
summary(CYP2D6_miRNA_edgesall$weight)
#   Min.     1st Qu.    Median     Mean      3rd Qu.    Max. 
#   0.09617  0.10629    0.11640    0.11640   0.12652    0.13663

### Para los HUBgenes
CYP2D6_TF_lncRNA_edges = rbind(CYP2D6_TF_edges, CYP2D6_lncRNA_edges)
dim(CYP2D6_TF_lncRNA_edges)

saveRDS(CYP2D6_TF_lncRNA_edges, file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_edegs_turquoise.rds")
write.csv(CYP2D6_TF_lncRNA_edges, file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_edegs_turquoise.csv", row.names = F)

# Se guardan la base de los nodos
TF_lncRNA_nodes = rbind(CYP2D6_TF_nodes, CYP2D6_lncRNA_nodes)
dim(TF_lncRNA_nodes)
# 50 genes

# Se extrae la fila donde está CYP2D6
CYP2D6 = turquoise_geneinfo[match(c("CYP2D6"), turquoise_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se une la base de nodos

CYP2D6_TF_lncRNA_nodes = rbind(TF_lncRNA_nodes, CYP2D6)
dim(CYP2D6_TF_lncRNA_nodes)
# 51 genes
table(CYP2D6_TF_lncRNA_nodes$type)

# CYP2D6 humanTF  lncRNA 
#      1      21      29 


# Se guardan los archivos

write.csv(CYP2D6_TF_lncRNA_edges,
          file = "WGCNA/Intestino/CYP2D6_edges.csv",
          row.names = FALSE)
write.table(CYP2D6_TF_lncRNA_edges,
            file = "WGCNA/Intestino/CYP2D6_edges.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)


saveRDS(CYP2D6_TF_lncRNA_nodes,
        file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_nodes_turquoise.rds")

write.csv(CYP2D6_TF_lncRNA_nodes,
          file = "WGCNA/Intestino/CYP2D6_nodes.csv",
          row.names = FALSE)

write.table(CYP2D6_TF_lncRNA_nodes,
            file = "WGCNA/Intestino/CYP2D6_nodes.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)




# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

CYP2D6_TF_lncRNA_nodes = read.table(file = "WGCNA/Intestino/CYP2D6_nodes.txt",
                                    sep = "\t",
                                    header = TRUE)
dim(CYP2D6_TF_lncRNA_nodes)
# 51 genes

CYP2D6_TF_lncRNA_edges = read.table("WGCNA/Intestino/CYP2D6_edges.txt",
                                    sep = "\t",
                                    header = TRUE)
dim(CYP2D6_TF_lncRNA_edges)
# 50 aristas

nodes_intestine_weight = CYP2D6_TF_lncRNA_nodes

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_intestine_weight$gene_id[nodes_intestine_weight$Description == "CYP2D6"]

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_intestine_weight$weight = CYP2D6_TF_lncRNA_edges$weight[
  match(nodes_intestine_weight$gene_id, CYP2D6_TF_lncRNA_edges$fromNode)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_lncRNA_edges$weight, na.rm = TRUE)
nodes_intestine_weight$weight[nodes_intestine_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_intestine_weight$weight))
print(nodes_intestine_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_intestine_weight,
            file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_nodesweight_turquoise.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

# Se evalúa la distribución de los pesos tanto en TFs como en lncRNAs ya que no
# hubo miRNAs presentes

summary(CYP2D6_TF_edges$weight)
#   Min. 1st Qu.  Median    Mean  3rd Qu.    Max. 
# 0.2453  0.2586  0.2636  0.2688  0.2792  0.3020  
summary(CYP2D6_lncRNA_edges$weight)
#   Min.   1st Qu.  Median    Mean   3rd Qu.    Max. 
# 0.2493  0.2583    0.2677   0.2687  0.2742   0.2959 

#---------------------Anotación de todos los tipos de genes---------------------
### Para todos los genes. En este caso se carga turquoiseallgene- porque
# tienen a todos los TFs y lncRNAs de todo el módulo.

CYP2D6_TF_nodesall = readRDS("WGCNA/Intestino/CYP2D6_TF_nodes_turquoiseall.rds")
CYP2D6_lncRNA_nodesall  = readRDS("WGCNA/Intestino/CYP2D6_lncRNA_nodes_turquoiseall.rds")

dim(CYP2D6_lncRNA_nodesall) 
# 1842 lncRNAs

dim(CYP2D6_TF_nodesall) 
# 383 TFs

head(CYP2D6_lncRNA_nodesall)
head(CYP2D6_TF_nodesall)

# Se extrae la fila donde está CYP2D6
CYP2D6 = turquoise_geneinfo[match(c("CYP2D6"), turquoise_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
turquoiseallgene_TF_lncRNA = rbind(CYP2D6_TF_nodesall, CYP2D6_lncRNA_nodesall)
dim(turquoiseallgene_TF_lncRNA) 
## 2225 genes
## 383 TFs
## 1842 lncRNAs

# Se crea la base con miRNAs
turquoiseallgene_TF_lncRNA_miRNA = rbind(turquoiseallgene_TF_lncRNA, turquoiseallgene_miRNA)
dim(turquoiseallgene_TF_lncRNA_miRNA)
## 2227 genes
## 383 TFs
## 1842 lncRNAs
## 2 miRNAs

saveRDS(turquoiseallgene_TF_lncRNA_miRNA, "WGCNA/Intestino/turquoiseallgene_TF_lncRNA_miRNA_nodes.rds")


# Se une la base de los TFs-lncRNAs con CYP2D6 para los nodos
turquoiseallgene_TF_lncRNA_CYP2D6 = rbind(CYP2D6, turquoiseallgene_TF_lncRNA_miRNA)
head(turquoiseallgene_TF_lncRNA_CYP2D6)
dim(turquoiseallgene_TF_lncRNA_CYP2D6)
## 2228 genes
table(turquoiseallgene_TF_lncRNA_CYP2D6$type)
# CYP2D6  humanTF  lncRNA  miRNA
#      1      383    1842      2



saveRDS(turquoiseallgene_TF_lncRNA, file = "WGCNA/Intestino/turquoiseeallgene_TF_lncRNA.rds")
write.csv(turquoiseallgene_TF_lncRNA, file = "WGCNA/Intestino/turquoiseallgene_TF_lncRNA.csv", row.names = F)
saveRDS(turquoiseallgene_TF_lncRNA_CYP2D6, file = "WGCNA/Intestino/turquoiseallgene_TF_lncRNA_CYP2D6.rds")
write.csv(turquoiseallgene_TF_lncRNA_CYP2D6, file =  "WGCNA/Intestino/turquoiseeallgene_TF_lncRNA_CYP2D6.csv", row.names = F)
write.table(turquoiseallgene_TF_lncRNA_CYP2D6,
            file = "WGCNA/Intestino/turquoiseallgene_TF_lncRNA_CYP2D6.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

# Se guarda una tabla con weight en los nodos para asignarle este valor al tama-
# ño de los nodos. 

# Esta es la base de nodos
turquoiseallgene_TF_lncRNA_CYP2D6 = read.table(file = "WGCNA/Intestino/turquoiseallgene_TF_lncRNA_CYP2D6.txt",
                                          sep = "\t",
                                          header = TRUE)
dim(turquoiseallgene_TF_lncRNA_CYP2D6)
# 2228 genes


CYP2D6_TF_lncRNA_edgesall = read.table("WGCNA/Intestino/CYP2D6_TF_lncRNA_edges_turquoiseall.txt",
                                       sep = "\t",
                                       header = TRUE)
dim(CYP2D6_TF_lncRNA_edgesall)
# 2227 aristas

nodes_liver_weight = turquoiseallgene_TF_lncRNA_CYP2D6

# Se extrae el identificador de CYP2D6
cyp2d6_id = nodes_liver_weight$gene_id[nodes_liver_weight$Description == "CYP2D6"]

# Se identifica al regulador en cada arista sin importar su posición
edge_regulator_ids = ifelse(
  CYP2D6_TF_lncRNA_edgesall$fromNode == cyp2d6_id,
  CYP2D6_TF_lncRNA_edgesall$toNode,
  CYP2D6_TF_lncRNA_edgesall$fromNode
)

# Se cruza el peso de la arista hacia cada regulador, en las aristas, los regu-
# ladores están en 'fromNode'

nodes_liver_weight$weight = CYP2D6_TF_lncRNA_edgesall$weight[
  match(nodes_liver_weight$gene_id, edge_regulator_ids)
]

# Se le asigna a CYP2D6 un valor del 1.2 del peso máximo para que sea el nodo
# principal

max_regulator = max(CYP2D6_TF_lncRNA_edgesall$weight, na.rm = TRUE)
nodes_liver_weight$weight[nodes_liver_weight$gene_id == cyp2d6_id] = round(max_regulator * 1.20, 7)

# Se verifica que no haya NAs
table(is.na(nodes_liver_weight$weight)) # FALSE 2226
print(nodes_liver_weight[, c("Description", "type", "weight")])

# Se guarda la tabla
write.table(nodes_liver_weight,
            file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_nodesweight_turquoiseall.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)



### Para los HUBgenes
## Aquí se debe hacer el proceso pero usando las bases de datos que tienen la 
# terminación _nodes para que la correlación sea solo para esos genes y no para
# todos los hubgenes.


turquoisehubgene_lncRNA = readRDS("WGCNA/Intestino/turquoisehubgene_lncRNA.rds")
turquoisehubgene_miRNA = readRDS("WGCNA/Intestino/turquoisehubgene_miRNA.rds")
turquoisehubgene_TF = readRDS("WGCNA/Intestino/turquoisehubgene_TF.rds")

dim(turquoisehubgene_lncRNA) 
# 312 lncRNAs

dim(turquoisehubgene_miRNA) 
# 0 miRNAs

dim(turquoisehubgene_TF) 
# 107 TFs

head(turquoisehubgene_lncRNA)
head(turquoisehubgene_miRNA)
head(turquoisehubgene_TF)

# Se elimina una columna de la base de los lncRNAs
turquoisehubgene_lncRNA$gene_type = NULL
head(turquoisehubgene_lncRNA)
# Se extrae la fila donde está CYP2D6
CYP2D6 = turquoise_geneinfo[match(c("CYP2D6"), turquoise_geneinfo$Description), ]
CYP2D6$type = "CYP2D6"

# Se inspecciona la base
turquoisehubgene_TF_lncRNA = rbind(turquoisehubgene_TF, turquoisehubgene_lncRNA)
dim(turquoisehubgene_TF_lncRNA) 
## 419 genes
## 107 TFs
## 312 lncRNAs
## 0  miRNA


# Se une la base de los TFs-lncRNAs con CYP2D6
turquoisehubgene_TF_lncRNA_CYP2D6 = rbind(CYP2D6, turquoisehubgene_TF_lncRNA)
head(turquoisehubgene_TF_lncRNA_CYP2D6)
dim(turquoisehubgene_TF_lncRNA_CYP2D6) 
## 420 genes

saveRDS(turquoisehubgene_TF_lncRNA, file = "WGCNA/Intestino/turquoisehubgene_TF_lncRNA.rds")
write.csv(turquoisehubgene_TF_lncRNA, file = "WGCNA/Intestino/turquoisehubgene_TF_lncRNA.csv", row.names = F)
saveRDS(turquoisehubgene_TF_lncRNA_CYP2D6, file = "WGCNA/Intestino/turquoisehubgene_TF_lncRNA_CYP2D6.rds")
write.csv(turquoisehubgene_TF_lncRNA_CYP2D6, file =  "WGCNA/Intestino/turquoisehubgene_TF_lncRNA_CYP2D6.csv", row.names = F)

### Anotación

library(clusterProfiler)
library(org.Hs.eg.db)
### Para todos los genes
keytypes(org.Hs.eg.db)
table(!is.na(turquoiseallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 1037 genes have entrezid


GO = enrichGO(gene = turquoiseallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 2869


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# [1] "MNX1"             "POU5F1"           "HOXA11"           "MGA"              "MTA1"             "RBPJ"            
# [7] "SOX9"             "MBD3"             "ISL1"             "TBX19"            "ISL2"             "TBX1"            
# [13] "FOXA2"            "TBX10"            "NR3C1"            "TWIST1"           "FOXA1"            "REST"            
# [19] "NCOR1"            "PAX6"             "ZNF512B"          "ESR1"             "YY1"              "RELA"            
# [25] "NEAT1"            "MYCN"             "MYC"              "HNF1B"            "NEUROD1"          "HNF1A"           
# [31] "PAX4"             "RFX6"             "ARX"              "INSM1"            "NR5A2"            "ATOH1"           
# [37] "PRDM11"           "GATA5"            "SOX8"             "GATA6"            "HESX1"            "ZBTB7B"          
# [43] "FOXH1"            "ELF3"             "XBP1"             "CEBPG"            "ARID5B"           "PAX8"            
# [49] "IRF6"             "CEBPA"            "RREB1"            "ATF2"             "TP63"             "NR2C1"           
# [55] "NR1I2"            "FOXP1"            "NR1H4"            "HNF4G"            "ESRRA"            "HNF4A"           
# [61] "NR2F1"            "NR1D2"            "PIAS2"            "RORA"             "KLF2"             "RORB"            
# [67] "NR1H3"            "VDR"              "RARG"             "OSR2"             "HOXA1"            "ASCL2"           
# [73] "MESP2"            "GRHL2"            "CDX2"             "CDX1"             "GRHL3"            "HOXC11"          
# [79] "NEUROG3"          "LBX2"             "ZNF281"           "ZFP36L1"          "FOXO1"            "ZNF236"          
# [85] "FOXK1"            "MLX"              "FOXA3"            "ZBTB20"           "MLXIPL"           "CREBL2"          
# [91] "EGR2"             "OVOL2"            "ZNF385A"          "ATF5"             "PBX2"             "ZNF513"          
# [97] "ZEB2"             "MAF"              "SOX12"            "HES7"             "BHLHE40"          "HES2"            
# [103] "HES6"             "FOXD1"            "JUNB"             "NKX2-2"           "NR0B2"            "SUB1"            
# [109] "EGR3"             "NFKB2"            "NPAS2"            "BATF3"            "BATF2"            "ZNF322"          
# [115] "TERF2"            "ZKSCAN3"          "TRPS1"            "MEOX1"            "SP6"              "TFB1M"           
# [121] "TET2"             "EP400P1"          "ZFP69"            "ZFP92"            "ZNF639"           "POU2F3"          
# [127] "MECP2"            "ZNF445"           "SMARCC2"          "HSF1"             "ZBTB46"           "PBRM1"           
# [133] "FOXJ2"            "ETV4"             "ZNF580"           "ZNF304"           "MYRF"             "ZNF488"          
# [139] "ZNF609"           "MEF2D"            "CNBP"             "LCOR"             "CIZ1"             "AEBP2"           
# [145] "ARID5A"           "TFCP2"            "CYP2D6"           "SULT1A1"          "ZNF354C"          "CREB3L1"         
# [151] "GTF2I"            "KLF5"             "ST18"             "OVOL1"            "DACH1"            "ETS2"            
# [157] "SMARCAL1"         "HIC1"             "PURB"             "ELK1"             "ZBED1"            "ZNF574"          
# [163] "TCF25"            "TTF1"             "GFI1B"            "CREB3L4"          "CREB3L3"          "MYRFL"           
# [169] "ZNF746"           "ZNF777"           "YBX2"             "MECOM"            "IKZF2"            "ZNF354A"         
# [175] "HIVEP1"           "ZNF143"           "MAF1"             "GNRHR2"           "AHCTF1"           "CC2D1A"          
# [181] "CIC"              "EMC3"             "POU3F1"           "ZNF91"            "MYEF2"            "HLA-H"           
# [187] "ZZZ3"             "UBP1"             "ZNF622"           "PLEKHA8P1"        "DHRS4L1"          "LOC101929130"    
# [193] "HMGB3"            "RBCK1"            "SPDEF"            "ZNF418"           "PMS2P5"           "SON"             
# [199] "HOXD10"           "THAP5"            "HBP1"             "CMAHP"            "NPY6RP"           "TOX3"            
# [205] "PRDM8"            "GCFC2"            "SLC22A20P"        "PRDM10"           "BARX2"            "CEBPZ"           
# [211] "JAZF1"            "ONECUT3"          "SATB2"            "THYN1"            "TCFL5"            "ZNF618"          
# [217] "THAP7"            "FEV"              "ZNF383"           "SETBP1"           "ZBTB10"           "ZNF177"          
# [223] "PLAGL2"           "ETV2"             "FOXD2"            "HSF2"             "ZNF597"           "TFCP2L1"         
# [229] "THAP11"           "ZNF329"           "RLF"              "EHF"              "TLX1"             "PRRX1"           
# [235] "ZFAT"             "ZFX"              "NRF1"             "ELK3"             "ZBTB26"           "GZF1"            
# [241] "ZNF263"           "ZBTB4"            "MXD1"             "ZBTB49"           "ZBTB12"           "FOXP4"           
# [247] "FOXS1"            "ZNF572"           "ZBTB2"            "ZNF652"           "ZBTB39"           "ZNF239"          
# [253] "ZNF134"           "ETV7"             "KLF8"             "ZNF354B"          "ZXDB"             "ZXDA"            
# [259] "LCORL"            "MLLT10"           "CA5BP1"           "PDXDC2P-NPIPB14P" "ZNF146"           "HERC2P3"         
# [265] "PRSS42P"         



KEGG = enrichKEGG(gene = turquoiseallgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 152

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 99 genes 

KEGG_geneID_uniq 
# [1] "MNX1"    "HNF1B"   "NEUROD1" "FOXA3"   "NKX2-2"  "HNF4G"   "HNF1A"   "PAX4"    "RFX6"    "PAX6"    "HNF4A"   "FOXA2"  
# [13] "NR5A2"   "NEUROG3" "FOXO1"   "HOXA11"  "NCOR1"   "MAF"     "ETV4"    "PAX8"    "FEV"     "CEBPA"   "TLX1"    "RELA"   
# [25] "MYCN"    "MYC"     "ETV7"    "MLX"     "MLXIPL"  "CREB3L1" "CREB3L4" "NR1H3"   "CREB3L3" "BHLHE40" "NR1D2"   "NPAS2"  
# [37] "RORA"    "RORB"    "EGR3"    "ELK1"    "EGR2"    "ATF2"    "ETS2"    "NFKB2"   "HESX1"   "POU5F1"  "REST"    "HOXA1"  
# [49] "ISL1"    "HOXD1"   "RBPJ"    "ESR1"    "VDR"     "KLF5"    "MEF2D"   "LCOR"    "FOXK1"   "MGA"     "AEBP2"   "YY1"    
# [61] "JUNB"    "XBP1"    "SMARCC2" "MTA1"    "PBRM1"   "MBD3"    "GTF2I"   "HES7"    "HES2"    "HES6"    "ZNF143"  "THAP11" 
# [73] "HSF1"    "MECOM"   "TWIST1"  "HOXD10"  "CIC"     "BATF3"   "BATF2"   "ZFP36L1" "CYP2D6"  "SOX9"    "KLF2"    "NRF1"   
# [85] "NR1H4"   "NR0B2"   "FOXP1"   "ZEB2"    "TP63"    "CEBPG"   "POU2F3"  "CDX2"    "RBCK1"   "SULT1A1" "PIAS2"   "ATF5"   
# [97] "ZNF385A" "AHCTF1"  "NR3C1" 



### Para los HUBgenes
keytypes(org.Hs.eg.db)
table(!is.na(turquoisehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid)) 
## 238 genes have entrezid


GO = enrichGO(gene = turquoisehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
              OrgDb = 'org.Hs.eg.db',
              ont = "ALL",   
              pAdjustMethod = "BH",
              pvalueCutoff = 1,  
              qvalueCutoff = 1,
              keyType = 'ENTREZID',
              readable = T)

dim(GO) 
# 1443


library(stringr)

GO_geneID = unlist(str_split(GO$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq
# [1]  "RFX6"    "PAX6"    "HNF1B"   "ARX"     "HNF1A"   "NR5A2"   "MNX1"    "FOXA2"   "NEUROD1"
# [10] "RREB1"   "CEBPG"   "IRF6"    "CEBPA"   "ZBTB7B"  "GATA6"   "ELF3"    "RELA"    "FOXH1"  
# [19] "HNF4A"   "MLXIPL"  "FOXA3"   "NR1H4"   "MLX"     "NR0B2"   "NKX2-2"  "ZFP36L1" "FOXD1"  
# [28] "GATA5"   "ATOH1"   "TBX10"   "POU5F1"  "CDX2"    "VDR"     "NR1I2"   "RARG"    "HNF4G"  
# [37] "ESRRA"   "FOXA1"   "CYP2D6"  "CDX1"    "HES2"    "OVOL2"   "ARID5A"  "OVOL1"   "GRHL2"  
# [46] "SP6"     "YBX2"    "HSF1"    "MYRF"    "ZNF488"  "SOX12"   "LBX2"    "CNBP"    "TRPS1"  
# [55] "MYRFL"   "KLF5"    "CREB3L1" "ZNF354C" "PBX2"    "CREB3L3" "CC2D1A"  "PURB"    "TTF1"   
# [64] "HMGB3"   "ZNF418"  "LCOR"    "NPY6RP"  "SPDEF"   "TOX3"    "PRDM8"   "BARX2"   "SATB2"  
# [73] "ONECUT3" "JAZF1"   "TCFL5"   "FEV"     "SETBP1"  "ZBTB10"  "PLAGL2"  "TFCP2L1" "EHF"    
# [82] "ELK3"    "TLX1"    "HSF2"    "FOXD2"   "ZBTB4"   "MXD1"    "ZNF134"  "ETV7"    "KLF8"   
# [91] "LCORL" 


KEGG = enrichKEGG(gene = turquoisehubgene_TF_lncRNA_CYP2D6$org.Hs.eg.db_Entrezid,
                  organism = "hsa",
                  pvalueCutoff = 1, 
                  pAdjustMethod = "BH",
                  qvalueCutoff  = 1)
dim(KEGG) 
## 109

kk = setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

KEGG_geneID = unlist(str_split(kk$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 35 genes 

KEGG_geneID_uniq 
# [1]  "RFX6"    "PAX6"    "HNF1B"   "NKX2-2"  "HNF4A"   "HNF1A"   "NR5A2"   "FOXA3"   "HNF4G"  
# [10] "MNX1"    "FOXA2"   "NEUROD1" "CREB3L3" "CREB3L1" "MLXIPL"  "RELA"    "MLX"     "FEV"    
# [19] "CEBPA"   "ETV7"    "TLX1"    "VDR"     "KLF5"    "TTF1"    "HOXD1"   "POU5F1"  "HSF1"   
# [28] "CEBPG"   "HES2"    "NR1H4"   "NR0B2"   "ZFP36L1" "CYP2D6"  "LCOR"    "CDX2"



# De esta subred se inspecciona cuantos tiene EntrezID
table(!is.na(CYP2D6_TF_lncRNA_nodes$org.Hs.eg.db_Entrezid))
# 33 tienen EntrezID

GO_subred = enrichGO(gene = CYP2D6_TF_lncRNA_nodes$org.Hs.eg.db_Entrezid,
                     OrgDb = 'org.Hs.eg.db',
                     ont = "ALL",   
                     pAdjustMethod = "BH",
                     pvalueCutoff = 1,  
                     qvalueCutoff = 1,
                     keyType = 'ENTREZID',
                     readable = T)

dim(GO_subred) 
# 634

GO_geneID = unlist(str_split(GO_subred$geneID, "/"))  
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
length(GO_geneID_uniq) 
GO_geneID_uniq

#  [1] "NR1I2"  "ESRRA"  "HNF4G"  "NR1H4"  "HNF4A"  "NR5A2"  "VDR"    "ZBTB7B" "HNF1A"  "IRF6"  
# [11] "HNF1B"  "CYP2D6" "MLX"    "OVOL2"  "OVOL1"  "GATA5"  "CC2D1A" "ZNF488" "TBX10"  "MYRFL" 
# [21] "BARX2"


KEGG_subred = enrichKEGG(gene = CYP2D6_TF_lncRNA_nodes$org.Hs.eg.db_Entrezid,
                         organism = "hsa",
                         keyType = "kegg",
                         pvalueCutoff = 1, 
                         pAdjustMethod = "BH",
                         qvalueCutoff  = 1,
                         minGSSize = 3)
dim(KEGG_subred) 
## 14

kk_subred = setReadable(KEGG_subred, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk_subred)

KEGG_geneID = unlist(str_split(kk_subred$geneID, "/"))  
KEGG_geneID_uniq = KEGG_geneID[!duplicated(KEGG_geneID)] 
length(KEGG_geneID_uniq) 
## 9 genes 

KEGG_geneID_uniq 
# "HNF4G"  "HNF1A"  "HNF4A"  "NR5A2"  "HNF1B"  "VDR"    "CYP2D6" "NR1H4"  "MLX"  


#-------------------------Obtener la matriz de expresión------------------------
### Para todos los genes
turquoiseallgene_TF_lncRNA_CYP2D6 = readRDS("WGCNA/Intestino/turquoiseallgene_TF_lncRNA_CYP2D6.rds")
dim(turquoiseallgene_TF_lncRNA_CYP2D6) 
## 2228  genes 
table(turquoiseallgene_TF_lncRNA_CYP2D6$type)
## 383 TFs
## 1842 lncRNA
## 2 miRNA
## 1 CYP2D6

Intestine_exprs = readRDS("Bases de datos/SmallIntestine_adjust.rds")
dim(Intestine_exprs) 
## 28799 195

Intestine_exprs[1:3, 1:3]
Intestine_exprs = t(Intestine_exprs) 
Intestine_exprs[1:3, 1:3]


### Para los HUBgenes
# Se carga la base que tiene incluido a CYP2D6
CYP2D6_TF_lncRNA_nodes = readRDS("WGCNA/Intestino/CYP2D6_TF_lncRNA_nodes_turquoise.rds")
dim(CYP2D6_TF_lncRNA_nodes) 
## 51  genes 
table(CYP2D6_TF_lncRNA_nodes$type)
## 21 TFs
## 29 lncRNA
## 1 CYP2D6

head(CYP2D6_TF_lncRNA_nodes)

Intestine_exprs = readRDS("Bases de datos/SmallIntestine_adjust.rds")
dim(Intestine_exprs) 
## 28799 195

Intestine_exprs[1:3, 1:3]
Intestine_exprs = t(Intestine_exprs) 
Intestine_exprs[1:3, 1:3]


#------------- get all genes exp matrix co-expressed with CYP2D6 ---------------
### Para todos los genes
TF_gene = turquoiseallgene_TF_lncRNA_CYP2D6[turquoiseallgene_TF_lncRNA_CYP2D6$type == "humanTF", ]
length(TF_gene$type) 
## 383 TFs

turquoiseallgene_TF_exprs = Intestine_exprs[, match(TF_gene$gene_id, colnames(Intestine_exprs))]
dim(turquoiseallgene_TF_exprs) 
## 195 383

turquoiseallgene_TF_exprs[1:3, 1:3]
colnames(turquoiseallgene_TF_exprs)
colnames(turquoiseallgene_TF_exprs) = turquoiseallgene_TF_lncRNA_CYP2D6$Description[match(colnames(turquoiseallgene_TF_exprs),   
                                                                                          turquoiseallgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(turquoiseallgene_TF_exprs)





lncRNA_gene = turquoiseallgene_TF_lncRNA_CYP2D6[turquoiseallgene_TF_lncRNA_CYP2D6$type == "lncRNA", ]
length(lncRNA_gene$type) 
## 1842 lncRNAs

turquoiseallgene_lncRNA_exprs = Intestine_exprs[, match(lncRNA_gene$gene_id, colnames(Intestine_exprs))]
dim(turquoiseallgene_lncRNA_exprs) 
## 195 1842

turquoiseallgene_lncRNA_exprs[1:3, 1:3]
colnames(turquoiseallgene_lncRNA_exprs)
colnames(turquoiseallgene_lncRNA_exprs) = turquoiseallgene_TF_lncRNA_CYP2D6$Description[match(colnames(turquoiseallgene_lncRNA_exprs),   
                                                                                              turquoiseallgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(turquoiseallgene_lncRNA_exprs)



miRNA_gene = turquoiseallgene_TF_lncRNA_CYP2D6[turquoiseallgene_TF_lncRNA_CYP2D6$type == "miRNA", ]
length(miRNA_gene$type) 
## 2 miRNAs

turquoiseallgene_miRNA_exprs = Intestine_exprs[, match(miRNA_gene$gene_id, colnames(Intestine_exprs))]
dim(turquoiseallgene_miRNA_exprs) 
## 195 2

turquoiseallgene_miRNA_exprs[1:2, 1:2]
colnames(turquoiseallgene_miRNA_exprs)
colnames(turquoiseallgene_miRNA_exprs) = turquoiseallgene_TF_lncRNA_CYP2D6$Description[match(colnames(turquoiseallgene_miRNA_exprs),   
                                                                                          turquoiseallgene_TF_lncRNA_CYP2D6$gene_id)] 
colnames(turquoiseallgene_miRNA_exprs)




CYP2D6_gene = turquoiseallgene_TF_lncRNA_CYP2D6[turquoiseallgene_TF_lncRNA_CYP2D6$Description == "CYP2D6", ]
CYP2D6_gene 

turquoise_CYP2D6_exprs = Intestine_exprs[, match(CYP2D6_gene$gene_id, colnames(Intestine_exprs))]
length(turquoise_CYP2D6_exprs) 
## 195
head(turquoise_CYP2D6_exprs)

turquoise_CYP2D6_exprs = data.frame(turquoise_CYP2D6_exprs) 
head(turquoise_CYP2D6_exprs)

colnames(turquoise_CYP2D6_exprs) = "CYP2D6"
head(turquoise_CYP2D6_exprs)

### integration of exp matrix
turquoiseallgene_TF_lncRNA_CYP2D6_exprs = cbind(CYP2D6 = turquoise_CYP2D6_exprs,
                                                turquoiseallgene_TF_exprs,
                                                turquoiseallgene_lncRNA_exprs,
                                                turquoiseallgene_miRNA_exprs)





dim(turquoiseallgene_TF_lncRNA_CYP2D6_exprs)  
## 195 2228


colnames(turquoiseallgene_TF_lncRNA_CYP2D6_exprs)

saveRDS(turquoiseallgene_TF_lncRNA_CYP2D6_exprs, file = "Bases de datos/turquoiseallgene_TF_lncRNA_CYP2D6_exprs.rds")
write.csv(turquoiseallgene_TF_lncRNA_CYP2D6_exprs,
          file = "Bases de datos/turquoiseallgene_TF_lncRNA_CYP2D6_exprs.csv",
          row.names = FALSE)



#### Para los HUBgenes
TF_gene = CYP2D6_TF_lncRNA_nodes[CYP2D6_TF_lncRNA_nodes$type == "humanTF", ]
length(TF_gene$type) 
## 21 TFs

turquoisehubgene_TF_exprs = Intestine_exprs[, match(TF_gene$gene_id, colnames(Intestine_exprs))]
dim(turquoisehubgene_TF_exprs) 
## 195 21

turquoisehubgene_TF_exprs[1:3, ]
colnames(turquoisehubgene_TF_exprs)
colnames(turquoisehubgene_TF_exprs) = CYP2D6_TF_lncRNA_nodes$Description[match(colnames(turquoisehubgene_TF_exprs),   
                                                                               CYP2D6_TF_lncRNA_nodes$gene_id)] 
colnames(turquoisehubgene_TF_exprs)





lncRNA_gene = CYP2D6_TF_lncRNA_nodes[CYP2D6_TF_lncRNA_nodes$type == "lncRNA", ]
length(lncRNA_gene$type) 
## 29 lncRNAs

turquoisehubgene_lncRNA_exprs = Intestine_exprs[, match(lncRNA_gene$gene_id, colnames(Intestine_exprs))]
dim(turquoisehubgene_lncRNA_exprs) 
## 195 29

turquoisehubgene_lncRNA_exprs[1:3, 1:3]
colnames(turquoisehubgene_lncRNA_exprs)
colnames(turquoisehubgene_lncRNA_exprs) = CYP2D6_TF_lncRNA_nodes$Description[match(colnames(turquoisehubgene_lncRNA_exprs),   
                                                                                   CYP2D6_TF_lncRNA_nodes$gene_id)] 
colnames(turquoisehubgene_lncRNA_exprs)




CYP2D6_gene = CYP2D6_TF_lncRNA_nodes[CYP2D6_TF_lncRNA_nodes$Description == "CYP2D6", ]
CYP2D6_gene 

turquoise_CYP2D6_exprs = Intestine_exprs[, match(CYP2D6_gene$gene_id, colnames(Intestine_exprs))]
length(turquoise_CYP2D6_exprs) 
## 195
head(turquoise_CYP2D6_exprs)

turquoise_CYP2D6_exprs = data.frame(turquoise_CYP2D6_exprs) 
head(turquoise_CYP2D6_exprs)

colnames(turquoise_CYP2D6_exprs) = "CYP2D6"
head(turquoise_CYP2D6_exprs)

### integration of exp matrix
turquoisehubgene_TF_lncRNA_CYP2D6_exprs = cbind(CYP2D6 = turquoise_CYP2D6_exprs,
                                                turquoisehubgene_TF_exprs,
                                                turquoisehubgene_lncRNA_exprs)





dim(turquoisehubgene_TF_lncRNA_CYP2D6_exprs)  
## 195 51


colnames(turquoisehubgene_TF_lncRNA_CYP2D6_exprs)

saveRDS(turquoisehubgene_TF_lncRNA_CYP2D6_exprs, file = "Bases de datos/turquoisehubgene_TF_lncRNA_CYP2D6_exprs.rds")
write.csv(turquoisehubgene_TF_lncRNA_CYP2D6_exprs,
          file = "Bases de datos/turquoisehubgene_TF_lncRNA_CYP2D6_exprs.csv",
          row.names = FALSE)


#---------------------Exportar datos para análisis en SPSS----------------------
### El exporte a SPSS para el análisis de todos los  genes está después de hacer
# el análisis de Bonferroni para los 80 reguladores con mayor weight


### Para los HUBgenes
turquoisehubgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/turquoisehubgene_TF_lncRNA_CYP2D6_exprs.rds")

# Se usa esta librería para generar el archivo nativo de SPSS
library(haven)

# Se genera la matriz a modificar
df_spss = turquoisehubgene_TF_lncRNA_CYP2D6_exprs

# Se limpian los nombres de las columnas para que haya compatibilidad estricta
# con SPSS. Se reemplazan los guiones por guiones bajos y se asegura que no 
# inicien con caracteres no válidos.

colnames(df_spss) = gsub("-", "_", colnames(df_spss))
colnames(df_spss) = make.names(colnames(df_spss), unique = TRUE)

# Se asegura que CYP2D6 mantenga su nombre exacto
colnames(df_spss)[1] = "CYP2D6"

# Se asegura que sea un dataframe con variables numéricas
df_spss = as.data.frame(df_spss)

# Se exporta a formato nativo de SPSS (.sav)
write_sav(df_spss, "Regresion por pasos/Intestino_completo_turquoise.sav")

write.csv(df_spss, "Regresion por pasos/Intestino_completo_turquoise.csv")


#-----------------------------Análisis de relación------------------------------
# En esta parte del código se determina la correlación biológica y la magnitud 
# estadística de cada interacción usando bicor.

# Debido a que hay muchos genes, si se imprime el texto en todas las celdas se 
# hará ilegible.

# Se calcula bicor y los p-valores sobre la matríz de los genes

### Para todos los genes
library(WGCNA)

dat_bicor = bicorAndPvalue(turquoiseallgene_TF_lncRNA_CYP2D6_exprs)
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
          file = "WGCNA/Intestino/CYP2D6_regulators_bicor_pvalues_allgenesturquoise.csv",
          row.names = FALSE)
textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico
# Son tantos genes que no se ve bien, se deben quitar los nombres de las columnas
png(filename = "WGCNA/Intestino/CYP2D6_regulatory_heatmap_turquoiseallgenes.png",
    width = 39,
    height = 38,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(turquoiseallgene_TF_lncRNA_CYP2D6_exprs),
  yLabels = colnames(turquoiseallgene_TF_lncRNA_CYP2D6_exprs),
  ySymbols = colnames(turquoiseallgene_TF_lncRNA_CYP2D6_exprs),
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
library(WGCNA)

dat_bicor = bicorAndPvalue(turquoisehubgene_TF_lncRNA_CYP2D6_exprs)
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
          file = "WGCNA/Intestino/CYP2D6_regulators_bicor_pvalues.csv",
          row.names = FALSE)

# Se hace el heatmap legible en las que se rotulan las celdas significativas
# p < 0.05

textMatrix = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))
sig_idx = which(p_values < 0.05)
textMatrix[sig_idx] = paste0(signif(correlations[sig_idx], 2))

# Se renderiza el gráfico

png(filename = "WGCNA/Intestino/CYP2D6_regulatory_heatmap.png",
    width = 12,
    height = 11,
    units = "in",
    res = 600)

par(mar = c(9, 9, 5, 2))

empty_text = matrix("", nrow = nrow(correlations), ncol = ncol(correlations))

labeledHeatmap(
  Matrix = correlations,
  xLabels = colnames(turquoisehubgene_TF_lncRNA_CYP2D6_exprs),
  yLabels = colnames(turquoisehubgene_TF_lncRNA_CYP2D6_exprs),
  ySymbols = colnames(turquoisehubgene_TF_lncRNA_CYP2D6_exprs),
  colorLabels = FALSE, 
  colors = blueWhiteRed(50),
  textMatrix = NULL,
  setStdMargins = FALSE,
  cex.lab = 0.42,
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
  file = "WGCNA/Intestino/CYP2D6_TF_lncRNA_nodesweight_turquoiseall.txt",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)
dim(nodes_liver_weight)
# 2228 genes

# Se excluye a CYP2D6
regulators = nodes_liver_weight[nodes_liver_weight$Description != "CYP2D6", ]

# Se ordena de mayor a menor por weight
regulators = regulators[order(regulators$weight, decreasing = TRUE), ]

# Se eleccionan los 80 con mayor weight
top80_nodes = head(regulators, 80)
dim(top80_nodes) #80
top80_genes = top80_nodes$Description
table(top80_nodes$type)
# humanTF  lncRNA 
# 25       55

# Se carga la matriz de expresión
turquoiseallgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/turquoiseallgene_TF_lncRNA_CYP2D6_exprs.rds")
dim(turquoiseallgene_TF_lncRNA_CYP2D6_exprs)
# 195 2226

# Se extrae el subconjunto de los genes que se analizarán para la corrección
top80_exprs = turquoiseallgene_TF_lncRNA_CYP2D6_exprs[, c("CYP2D6", top80_genes), drop = FALSE]
dim(top80_exprs)
# 195  81

# Se guarda la base
saveRDS(top80_exprs, file = "Bases de datos/Expresion_lncRNA_TF_CYP2D6_top80_turquoiseallgenes_intestinocompleto.rds")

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
          file = "Correccion_bonferroni/Tabla_intestino_todos_turquoiseall.csv",
          row.names = FALSE)

#-----------------Exportar a SPSS para regresión por pasos----------------------
# PARA TODOS LOS GENES

### Para todos los genes
top80_exprs = readRDS("Bases de datos/Expresion_lncRNA_TF_CYP2D6_top80_turquoiseallgenes_intestinocompleto.rds")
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
write_sav(df_spss, "Regresion por pasos/Intestino/Intestino_completo_top80_turquoiseall.sav")

write.csv(df_spss, "Regresion por pasos/Intestino/Intestino_completo_top80_turquoiseall.csv")

#-----------------Corrección de Bonferroni para los HUBgenes--------------------
### Para los HUBgenes
library(WGCNA)

turquoisehubgene_TF_lncRNA_CYP2D6_exprs = readRDS("Bases de datos/turquoisehubgene_TF_lncRNA_CYP2D6_exprs.rds")
dim(turquoisehubgene_TF_lncRNA_CYP2D6_exprs)
# 195  51

CYP2D6_TF_lncRNA_nodes = readRDS("WGCNA/Intestino/CYP2D6_TF_lncRNA_nodes_turquoise.rds")
dim(CYP2D6_TF_lncRNA_nodes)
# 51 7

dat_bicor = bicorAndPvalue(turquoisehubgene_TF_lncRNA_CYP2D6_exprs)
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
idx_nodes = match(regulators, CYP2D6_TF_lncRNA_nodes$Description)

cyp2d6_summary_bonferroni = data.frame(
  ENSEMBL = CYP2D6_TF_lncRNA_nodes$ENSEMBL[idx_nodes],
  Regulator_type = CYP2D6_TF_lncRNA_nodes$type[idx_nodes],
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
print(table(Tipo = cyp2d6_summary$Regulator_type, Significativo_Bonferroni = cyp2d6_summary$Sig_Bonferroni))

# Se guarda la tabla
write.csv(cyp2d6_summary_bonferroni,
          file = "Correccion_bonferroni/Tabla_intestino_todos_turquoise.csv",
          row.names = FALSE)

