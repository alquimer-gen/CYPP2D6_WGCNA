#===============================================================================
#                Análisis de enriquecimiento GO y KEGG
#===============================================================================
#---------------------------------Hígado----------------------------------------
#-------------------------------Preparación de datos----------------------------

blue_geneinfo = readRDS("WGCNA/Higado/blue_geneinfo.rds")
dim(blue_geneinfo)  
## 1358 genes 

head(blue_geneinfo)

# Aquí surge un problema, en el código original, se usa la función !is.na para
# buscar en la columna ensembl_symbol las filas en las que no haya un SYMBOL 
# oficial, sin embargo, en la columna equivalente de mi tabla que es Description
# todas la filas tienen texto, debido a que se copia el ENSEMBL ID en los que no
# tiene código oficial. Por lo tanto, se debe hacer una columna nueva que
# compare ENSEMBL con Description de mi tabla y ponga NA donde ambas filas sean
# idénticas para aplicar la función !is.na.

# Se identifican los genes en los que ENSEMBL y Description son iguales

no_symbol = (blue_geneinfo$Description == blue_geneinfo$ENSEMBL) | grepl("^ENSG",
                                                                        blue_geneinfo$Description)
table(no_symbol)
# FALSE  TRUE 
# 1150   208 (sin símbolo)

# Se crea la columna limpia asignando NA formal a los que no tienen símbolo

blue_geneinfo$oficial_symbol = blue_geneinfo$Description
blue_geneinfo$oficial_symbol[no_symbol] = NA

# Se aplica la función original

table(!is.na(blue_geneinfo$oficial_symbol)) 
## 1150 genes tienen SYMBOL en ensembl


#---------------------------- transform ID into ENTREZID -----------------------
library(org.Hs.eg.db)
# Paquete bioinformático estándar para análisis de sobre-representación (ORA)
# y enriquecimiento funcional (GO, KEGG, Reactome, Disease Ontology).
library(clusterProfiler)
# Herramienta especializada en probar ontologías génicas considerando la 
# topología del grafo dirigido acíclico (DAG).
library(topGO)  


if(F)
{
  # Lista los tipos de identificadores disponibles en el paquete ("ENSEMBL", 
  # "SYMBOL", "ENTREZID", "UNIPROT", etc.).
  keytypes(org.Hs.eg.db)
  # [1] "ACCNUM"       "ALIAS"        "ENSEMBL"      "ENSEMBLPROT"  "ENSEMBLTRANS" "ENTREZID"     "ENZYME"       "EVIDENCE"    
  # [9] "EVIDENCEALL"  "GENENAME"     "GENETYPE"     "GO"           "GOALL"        "IPI"          "MAP"          "OMIM"        
  # [17] "ONTOLOGY"     "ONTOLOGYALL"  "PATH"         "PFAM"         "PMID"         "PROSITE"      "REFSEQ"       "SYMBOL"      
  # [25] "UCSCKG"       "UNIPROT"     
  
  # bitr() (Biological Id TRanslator):
  # Función de clusterProfiler que toma el vector turquoise_geneinfo$ENSEMBL
  # (los IDs limpios sin versión decimal) y los convierte simultáneamente a 
  # Entrez Gene ID y Gene Symbol. Esto se hace así porque la mayoría de las 
  # funciones de enriquecimiento requieren de identificadores numéricos EntrezID
  eg = bitr(blue_geneinfo$ENSEMBL, 
            fromType = "ENSEMBL", 
            toType = c("ENTREZID", "SYMBOL"), 
            OrgDb = "org.Hs.eg.db")
  
  dim(eg)  
  # 1127 exitosos de 1358 genes 
  
  head(eg)
  
  # Se guardan los datos
  saveRDS(eg, file = "Enriquecimiento/Higado/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.rds")
  write.csv(eg, file = "Enriquecimiento/Higado/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.csv", row.names = F)
  
  
  head(blue_geneinfo)
  
  # Se crea una columna con SYMBOL en la base a partir de la columna SYMBOL de 
  # la base eg haciendo match() entre la columna ENSEMBL de la matriz original y
  # la matriz eg en la columna ENSEMBL, con esta función, los valores sin 
  # concordancia se asignan con NA.
  blue_geneinfo$org.Hs.eg.db_Symbol = eg$SYMBOL[match(blue_geneinfo$ENSEMBL, eg$ENSEMBL)]
  # Se hace algo similar que en el paso anterior pero para generar la columna
  # con el EntrezID usando las mismas columnas de ENSEMBL para hacer el match.
  blue_geneinfo$org.Hs.eg.db_Entrezid = eg$ENTREZID[match(blue_geneinfo$ENSEMBL, eg$ENSEMBL)]
  head(blue_geneinfo)
  
  # Se guarda la base de datos con las nuevas columnas.
  blue_geneinfo_add = data.frame(gene_id = blue_geneinfo$gene_id,
                                      # Se usó esta columna, pero en realidad, la
                                      # equivalente es oficial_symbol que tiene
                                      # NA en los genes que no tienen SYMBOL.
                                      Description = blue_geneinfo$Description, 
                                      ENSEMBL = blue_geneinfo$ENSEMBL,
                                      org.Hs.eg.db_Symbol = blue_geneinfo$org.Hs.eg.db_Symbol,
                                      org.Hs.eg.db_Entrezid = blue_geneinfo$org.Hs.eg.db_Entrezid,
                                      kME = blue_geneinfo$kME)
  head(blue_geneinfo_add)
  
  saveRDS(blue_geneinfo_add, file =  "Enriquecimiento/Higado/blue_geneinfo_ID_transform.rds")
  write.csv(blue_geneinfo_add, file = "EnriquecimientoHigado/blue_geneinfo_ID_transform.csv", row.names = F)
}



#--------------------------------- GO pathway ----------------------------------

eg = readRDS("Enriquecimiento/Higado/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.rds")
dim(eg) 
# 1127 genes tienen symbol y entrezid ID


# Función de clusterProfiler que evalúa mediante una distribución 
# hipergeométrica (prueba exacta de Fisher) si los genes del módulo aparecen en 
# términos ontológicos con una frecuencia significativamente mayor a la esperada
# por azar.

# Al usar ont = "ALL", se penaliza mucho más cualquier ruta en la que esté 
# CYP2D6, por lo que se optó hacerlo por separado para ver en cuáles términos
# si se encuentra. Esto sucede porque en el módulo hay pocos genes CYP por lo 
# que los términos referentes a estas enzimas son muy poco frecuentes. Por lo
# tanto, tienen un valor p < 0.05, pero un valor q > 0.05 (FDR) y son filtrados.

GO_result_total = enrichGO(eg$ENTREZID, # Se usa el número de EntrezID
                     # Base de datos de anotación genómica local para H. sapiens
                     OrgDb = org.Hs.eg.db,
                     # Evalúa simultáneamente los tres dominios de la ontología
                     # génica en una sola corrida: Biological Process, Cellular
                     # Component y Molecular Function.
                     ont = "ALL",
                     # Corrección de pruebas de hipótesis múltiples de Benjamini
                     # -Hochberg (control de la tasa de falsos descubrimientos
                     # o FDR).
                     pAdjustMethod = "BH",
                     # Umbral máximo para el valor p nominal.
                     pvalueCutoff = 0.05,
                     # mbral estricto para el valor q (FDR corregido). Solo se
                     # retienen términos con un error de falso positivo inferior al 5%.
                     qvalueCutoff = 0.05,
                     # Informa a la función el tipo de identificador de los genes
                     # de entrada.
                     keyType = "ENTREZID",
                     # Parámetro clave de interpretabilidad. Traduce
                     # automáticamente los IDs numéricos de Entrez dentro de la
                     # columna de genes enriquecidos (geneID) a sus nombres HGNC
                     # legibles (ej. muestra CYP2D6/CYP3A4/ALB en lugar de 1565/
                     # 1576/213).
                     readable = T)
# 
dim(GO_result_total) 
# ## 212 terms
head(GO_result_total)

## Biological Process (BP)

GO_result_bp = enrichGO(eg$ENTREZID,
                     OrgDb = org.Hs.eg.db,
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.05,
                     keyType = "ENTREZID",
                     readable = T)

dim(GO_result_bp)
## 113 terms
head(GO_result_bp)

## Cellular Component (CC)

GO_result_cc = enrichGO(eg$ENTREZID,
                        OrgDb = org.Hs.eg.db,
                        ont = "CC",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05,
                        keyType = "ENTREZID",
                        readable = T)

dim(GO_result_cc)
## 64 terms
head(GO_result_cc)

## Molecular Function (MF)

GO_result_mf = enrichGO(eg$ENTREZID,
                        OrgDb = org.Hs.eg.db,
                        ont = "MF",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05,
                        keyType = "ENTREZID",
                        readable = T)

dim(GO_result_mf)
## 35 terms
head(GO_result_mf)

# Se combinan los resultados
GO_result = merge_result(list(Biological_process = GO_result_bp,
                              Cellular_component = GO_result_cc,
                              Molecular_function = GO_result_mf))

saveRDS(GO_result_total, file =  "Enriquecimiento/Higado/blue_enrich_GO_original_total.rds")

saveRDS(GO_result, file =  "Enriquecimiento/Higado/blue_enrich_GO_original.rds")
write.csv(GO_result, file = "Enriquecimiento/Higado/blue_enrich_GO_original.csv", row.names = F)



#--------------------------------- KEGG pathway --------------------------------

# Evalúa la sobre-representación de los genes del módulo dentro de la base de 
# datos Kyoto Encyclopedia of Genes and Genomes. A diferencia de GO (que usa una
# base de datos local preinstalada), enrichKEGG consulta directamente la API web
# de KEGG en tiempo real.
KEGG_result <- enrichKEGG(gene = eg$ENTREZID,
                          # Código de tres letras asignado por KEGG a la especie
                          # humana (Homo sapiens).
                          organism = "hsa",
                          # Mismos filtros estadísticos aplicados en GO ($FDR < 
                          # 0.05$ tras corrección Benjamini-Hochberg).
                          pvalueCutoff = 0.05, 
                          pAdjustMethod = "BH",
                          qvalueCutoff  = 0.05)

dim(KEGG_result) 
## (KEGG_result) 
# [1]  9 14 terms

head(KEGG_result)

kk = setReadable(KEGG_result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

saveRDS(kk, file = "Enriquecimiento/Higado/blue_enrich_KEGG_original.rds")
write.csv(kk, file = "Enriquecimiento/Higado/blue_enrich_KEGG_original.csv", row.names = F)

#--------------Obtener las rutas GO y KEGG que incluyen a CYP2D6----------------
# Este código identifica todos los términos de Gene Ontology (GO) enriquecidos 
# en el módulo turquesa en los que participa CYP3A4, extrae el conjunto de genes
# que colaboran con él en esas funciones biológicas y recupera sus métricas de 
# red (kME, IDs) desde la tabla de anotación. 

library(stringr)

GO_result = readRDS("Enriquecimiento/Higado/blue_enrich_GO_original.rds")
blue_geneinfo = readRDS("Enriquecimiento/Higado/blue_geneinfo_ID_transform.rds")

head(blue_geneinfo)

dim(blue_geneinfo) 
## 1358 6


### CYP2D6 GO pathway

# Si se analizan los objetos GO_result_bp y GO_result_mf mediante la función
# CYP2D6_flag se encontrarán que si hay términos relacionados con CYP2D6, pero
# que no pasan el valor p.adjust, ya que es q > 0.05, se puede comprobar así:

# Para biological process
CYP2D6_flag_bp = sapply(GO_result_bp@result$geneID, 
                     function(x)
                     {"CYP2D6" %in% unlist(str_split(x, "/"))}
)
table(CYP2D6_flag_bp) # Hay 33 rutas
# FALSE  TRUE 
# 4252    33 

cyp2d6_bp_terms = GO_result_bp@result[CYP2D6_flag_bp, c("ID", "Description", "pvalue", "p.adjust", "qvalue")]
head(cyp2d6_bp_terms)
min(cyp2d6_bp_terms$p.adjust) # 0.75692
dim(cyp2d6_bp_terms) # 33 términos


# Para cellular component
CYP2D6_flag_cc = sapply(GO_result_cc@result$geneID, 
                        function(x)
                        {"CYP2D6" %in% unlist(str_split(x, "/"))}
)
table(CYP2D6_flag_cc) # 0 términos con CYP2D6


# Para molecular function
CYP2D6_flag_mf = sapply(GO_result_mf@result$geneID, 
                        function(x)
                        {"CYP2D6" %in% unlist(str_split(x, "/"))}
)
table(CYP2D6_flag_mf) # Hay 7 términos con CYP2D6
# FALSE  TRUE 
# 893     7

cyp2d6_mf_terms = GO_result_mf@result[CYP2D6_flag_mf, c("ID", "Description", "pvalue", "p.adjust", "qvalue")]
head(cyp2d6_mf_terms)
min(cyp2d6_mf_terms$p.adjust) # 0.9146073
dim(cyp2d6_mf_terms) # 7 términos

# Se convierte a dataframe el objeto que tiene los 3 objetos fusionados

GO_df = as.data.frame(GO_result)

# GO_result$geneID: Accede a la columna geneID del data frame. Dado que se 
# ejecutó readable = TRUE en enrichGO, esta columna #contiene los símbolos 
# génicos separados por diagonales (ej. "CYP3A4/CYP2D6/ALB").
# sapply(...): Itera sobre cada uno de los términos ontológicos enriquecidos.
CYP2D6_flag = sapply(GO_df$geneID, 
                     function(x)
                     # str_split(x, "/") + unlist(...): Divide la cadena de 
                     # texto en un vector individual de símbolos génicos. 
                     {"CYP2D6" %in% unlist(str_split(x, "/"))}
)

# Cuantifica cuántos términos ontológicos contienen a CYP2D6 (TRUE) frente a 
# cuántos no lo contienen (FALSE).
table(CYP2D6_flag) 
## 0 términps GO que incluyen CYP2D6

# Filtra el resultado de sobre-representación reteniendo únicamente las 42 filas
# donde CYP2D6_flag == TRUE.

#------------------No aplicable en este caso de hígado para CYP2D6--------------

# Esta parte no se hace para CYP2D6 en hígado porque en el módulo azul, los 
# términos relacionados con CYP2D6 no pasan los filtros estadísticos. Por esta
# razón no se hace la selección de todos los genes con los que interactúa el gen
# en la función GOenrich().

#El argumento asis = TRUE preserva la estructura de los datos sin recalcular 
# internamente los espacios del objeto S4 de clusterProfiler.
CYP2D6_GO = GO_result[CYP2D6_flag, asis = T] 

# Toma la columna geneID de los 42 términos filtrados, divide todas las cadenas
# separadas por / y las aplana (unlist) en un único vector de texto largo con 
# todos los genes involucrados en esas rutas.
GO_geneID = unlist(str_split(CYP2D6_GO$geneID, "/")) 
# duplicated(GO_geneID): Elimina las repeticiones (equivalente a ejecutar 
# unique(GO_geneID)), reteniendo cada gen una sola vez.
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
# Devuelve el número total de genes únicos que comparten al menos un término
# funcional de GO con CYP3A4.
length(GO_geneID_uniq) # 0

head(GO_geneID_uniq)
# match(GO_geneID_uniq, blue_geneinfo$org.Hs.eg.db_Symbol): Localiza la 
# fila exacta que le corresponde a cada símbolo en la tabla maestra 
# blue_geneinfo.
# Genera un nuevo data frame con los genes funcionalmente vinculados a CYP2D6, 
# conservando sus métricas de centralidad en la red (kME y conectividad).
CYP2D6_GOterm_gene = blue_geneinfo[match(GO_geneID_uniq, blue_geneinfo$org.Hs.eg.db_Symbol), ]

# identical(...): Control de calidad que evalúa si la longitud del vector de 
# genes únicos coincide exactamente con el número de filas del data frame 
# resultante (TRUE confirma que no hubo pérdidas ni desfases en la asignación).
identical(length(GO_geneID_uniq), nrow(CYP2D6_GOterm_gene))
head(CYP2D6_GOterm_gene)

## Se procede con KEGG

library(stringr)

KEGG_result = readRDS("Enriquecimiento/Higado/blue_enrich_KEGG_original.rds")
blue_geneinfo = readRDS("WGCNA/Higado/blue_geneinfo.rds")

head(blue_geneinfo)
dim(blue_geneinfo) 
## 1358 5


### CYP2D6 KEGG term
CYP2D6_flag = sapply(KEGG_result@result$geneID, 
                     function(x){"CYP2D6" %in% unlist(str_split(x, "/"))}
)

# En este fragmento como en el anterior se hace una reducción y priorización 
# funcional de la red sobre el módulo. 
# Se extraen únicamente los genes que comparten rutas metabólicas enriquecidas
# de KEGG relacionadas con CYP2D6, recuperando las métricas de centralidad en la
# red como kME.

table(CYP2D6_flag) 
## 4 KEGG terms include CYP2D6

CYP2D6_KEGG = KEGG_result
idx = unname(which(CYP2D6_flag))
CYP2D6_KEGG@result = KEGG_result@result[idx, ]
CYP2D6_KEGG@result[, c("ID", "Description", "Count", "p.adjust", "qvalue")]

# Se extraen los índices numéricos limpios de las 4 rutas

CYP2D6_idx = which(CYP2D6_flag)

# Se filtran sobre la base original

CYP2D6_KEGG_new = KEGG_result@result[CYP2D6_idx, ]
nrow(CYP2D6_KEGG_new) # 4 rutas válidas

# Extrae la columna geneID de las 6 rutas válidas, divide las cadenas por / y 
# las aplana (unlist) en un solo vector continuo de caracteres con todos los 
# símbolos génicos involucrados.
KEGG_geneID = unlist(str_split(CYP2D6_KEGG_new$geneID, "/"))  
# !duplicated(...): Elimina las redundancias de genes que aparecen en más de una
# ruta KEGG (equivalente a unique()), dejando una lista con cada gen una sola 
# vez.
KEGG_geneID_uniq = unique(KEGG_geneID)
length(KEGG_geneID_uniq) # 6 genes

head(KEGG_geneID_uniq) # "PIK3CB" "CYP2D6" "BAD"    "NOTCH1" "GSTK1"  "GNG10" 

# Revisar las rutas a las que pertenecen
CYP2D6_KEGG_new[, c("ID", "Description", "Count", "geneID")]
# ID                                  Description                  Count          geneID
# hsa01522 hsa01522                         Endocrine resistance     4      PIK3CB/CYP2D6/BAD/NOTCH1
# hsa00982 hsa00982            Drug metabolism - cytochrome P450     2      CYP2D6/GSTK1
# hsa00980 hsa00980 Metabolism of xenobiotics by cytochrome P450     2      CYP2D6/GSTK1
# hsa04726 hsa04726                         Serotonergic synapse     2      CYP2D6/GNG10

CYP2D6_KEGGterm_gene = blue_geneinfo[match(KEGG_geneID_uniq, blue_geneinfo_add$org.Hs.eg.db_Symbol), ]
identical(length(KEGG_geneID_uniq), nrow(CYP2D6_KEGGterm_gene))
head(CYP2D6_KEGGterm_gene)

#------------------------GO KEGG visualización de rutas-------------------------

## GO terms ¡ª¡ª CYP2D6(0)
## KEGG terms ¡ª¡ª CYP3A4(4)

library(clusterProfiler)
library(topGO)  
library(ggplot2)

## bubble plot
## Gráfico de GO
# Se puede aplicar el gráfico al resultado en general del módulo pero no a la
# extracción de CYP2D6 ya que este gen no pasa los filtros estadísticos.


# Debido a que GO_result se construye de la combinación de los 3 grupos de GO
# (BP, CC y MF) al usar showCategory() se muestran el número de rutas por cada
# grupo por eso se ven 12 categorías en total. 
p1 = dotplot(GO_result, 
             x = "Count",
             # En esta opción se puede poner un número como 20 para indicar que
             # se grafiquen los 20 valores más altos. Pero también se puede
             # porner que se grafiquen las columnas de una base de datos por
             # ejemplo nrow(CYP2D6_GO)
             showCategory = 4, 
             color = "qvalue", 
             title="Enrichment GO Top 4 (BP, CC & MF)")

# Se puede agregar esta parte para generar 
p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 30)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 8,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )

dev.off()
ggsave("Enriquecimiento/Higado/GO_bp_cc_mf_top4.png", 
       plot = p1, width = 9, height = 4, dpi = 600)

p1 = dotplot(GO_result_total, 
             x = "Count",
             # En esta opción se puede poner un número como 20 para indicar que
             # se grafiquen los 20 valores más altos. Pero también se puede
             # porner que se grafiquen las columnas de una base de datos por
             # ejemplo nrow(CYP2D6_GO)
             showCategory = 15, 
             color = "qvalue", 
             title="Enrichment GO Top 20")

print(p1)
dev.off()
ggsave("Enriquecimiento/Higado/Enrichment_GO_Top15_clean.png", 
       plot = p1, 
       width = 8.5, 
       height = 8.5, 
       dpi = 600)

### Gráfico como en la Figura complementaria 2. Partiendo de GO_result_total
GO_result_total = readRDS("Enriquecimiento/Higado/blue_enrich_GO_original_total.rds")

# Se extrae el dataframe con los términos significativos (se puso como corte
# q < 0.05 y p < 0.05)
df_go = as.data.frame(GO_result_total)

# Se buscan los 10 términos Top con mayor "count" dentro de cada dominio (BP, CC y MF)
df_top_go = do.call(rbind, lapply(c("BP", "CC", "MF"), function(dom) {
  sub_df = df_go[df_go$ONTOLOGY == dom, ]
  sub_df = sub_df[order(sub_df$Count, decreasing = TRUE), ]
  head(sub_df, 10) # Aquí se puede cambiar el 10 por el número de rutas a mostrar.
}))

# Se fija el orden de los factores para que se agrupen los términos por dominio
df_top_go$ONTOLOGY = factor(df_top_go$ONTOLOGY, levels = c("BP", "CC", "MF"))
df_top_go = df_top_go[order(df_top_go$ONTOLOGY, df_top_go$Count), ]
df_top_go$Description = factor(df_top_go$Description, levels = unique(df_top_go$Description))

# Se genera el barplot estilo Figure S2, coloreado por ontology
p_go_bar = ggplot(df_top_go, aes(x = Count, y = Description, fill = ONTOLOGY)) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    name = "ONTOLOGY",
    values = c("BP" = "#F8766D", "CC" = "#00BA38", "MF" = "#619CFF")
  ) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  labs(
    x = "Num of Genes",
    y = NULL,
    title = "Enrichment GO of Blue Module Genes"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 7.5, lineheight = 0.85, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legent.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 8.5),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 15, unit = "pt")
  )

print(p_go_bar)

ggsave("Enriquecimiento/Higado/GO_blue_barplot_ONTOLOGY_FigS2.png",
       plot = p_go_bar,
       width = 8,
       height = 6,
       dpi = 600)

## Gráfico de KEGG

# En el caso de KEGG no hay enriquecimiento para CYP2D6 porque ninguna de las 
# rutas pasa el punto de corte estadístico. Por esta razón se puede hacer sobre
# los datos completos.

p1 = dotplot(KEGG_result, 
             x = "Count", 
             showCategory = 4, 
             color = "qvalue", 
             title="Enrichment KEGG - CYP2D6 Blue Module")

p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 30))

dev.off()
ggsave("Enriquecimiento/Higado/KEGG_enrich_blue_module.png",
       plot = p1,
       width = 7,
       height = 4,
       dpi = 600)

## barplot

p1 = barplot(GO_result_total[order(GO_result_total@result$qvalue), asis = T], 
             showCategory = 20, 
             color = "qvalue", 
             title="Enrichment GO Top 20 - Blue Module")

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 7,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 30, b = 20, l = 10, unit = "pt")
  )

print(p1)
dev.off()

ggsave("Enriquecimiento/Higado/GO_barplot_qvaluetop20_blue.png", 
       plot = p1, width = 7, height = 4, dpi = 600)

dim(GO_result) 
## 212 GO terms

dim(KEGG_result) 
## 9 KEGG terms


blue_geneinfo = readRDS("Enriquecimiento/Higado/blue_geneinfo_ID_transform.rds")
head(blue_geneinfo)

dim(blue_geneinfo) 
## 1358 6

# Este código genera el mismo gráfico que el anterior

####### bubble plot
p1 = dotplot(GO_result_total[order(GO_result_total@result$Count, decreasing = T), asis = T],
             x = "Count",
             showCategory = 20, 
             color = "p.adjust", 
             title="Enrichment GO Top20 of Blue Module Genes")

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 7,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 30, b = 20, l = 10, unit = "pt")
  )

print(p1)
dev.off()
ggsave("Enriquecimiento/Higado/GO_blue_module_p_adjust.png", 
       plot = p1, width = 9, height = 4, dpi = 600)

p1 = dotplot(KEGG_result[order(KEGG_result@result$Count, decreasing = T), asis = T], 
             x = "Count", 
             showCategory = nrow(KEGG_result), 
             color = "p.adjust", 
             title ="Enrichment KEGG All of Blue Module Genes")

print(p1)
dev.off()
ggsave("Enriquecimiento/Higado/KEGG_blue_p_ajust.png",
       plot = p1,
       width = 7,
       height = 5,
       dpi = 600)

####### barplot
### GO result
p1 = barplot(GO_result_total[order(GO_result_total@result$Count, decreasing = T), asis = T], 
             showCategory = 20, 
             color = "p.adjust", 
             title="Enrichment GO Top20 of Blue Module Genes") 
p1 = p1 + 
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    axis.text.y = element_text(size = 7.5, lineheight = 0.8, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )

print(p1)
dev.off()

ggsave("Enriquecimiento/Higado/GO_blue_barplot.png",
       plot = p1,
       width = 7,
       height = 5,
       dpi = 600)

### Barplot KEGG Total Module
p1 = barplot(KEGG_result[order(KEGG_result@result$Count, decreasing = T), asis = T], 
             showCategory = nrow(KEGG_result), 
             color = "p.adjust", 
             title="Enrichment KEGG All of Blue Module Genes")

p1 = p1 + 
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    axis.text.y = element_text(size = 9, lineheight = 0.8, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )
print(p1)
dev.off()

ggsave("Enriquecimiento/Higado/KEGG_blue_barplot_padjust.png",
       plot = p1,
       width = 7,
       height = 5,
       dpi = 600)

#------------------------------Intestino delgado--------------------------------
#------------------------------Preparación de datos-----------------------------

turquoise_geneinfo = readRDS("WGCNA/Intestino/turquoise_geneinfo.rds")
dim(turquoise_geneinfo)  
## 6184 genes 

head(turquoise_geneinfo)

no_symbol = (turquoise_geneinfo$Description == turquoise_geneinfo$ENSEMBL) | grepl("^ENSG",
                                                                         turquoise_geneinfo$Description)
table(no_symbol)
# FALSE  TRUE 
# 4775   1409 (sin símbolo)

# Se crea la columna limpia asignando NA formal a los que no tienen símbolo

turquoise_geneinfo$oficial_symbol = turquoise_geneinfo$Description
turquoise_geneinfo$oficial_symbol[no_symbol] = NA

# Se aplica la función original

table(!is.na(turquoise_geneinfo$oficial_symbol)) 
## 4775 genes tienen SYMBOL en ensembl


#---------------------------- transform ID into ENTREZID -----------------------
library(org.Hs.eg.db)
# Paquete bioinformático estándar para análisis de sobre-representación (ORA)
# y enriquecimiento funcional (GO, KEGG, Reactome, Disease Ontology).
library(clusterProfiler)
# Herramienta especializada en probar ontologías génicas considerando la 
# topología del grafo dirigido acíclico (DAG).
library(topGO)  


if(F)
{
  # Lista los tipos de identificadores disponibles en el paquete ("ENSEMBL", 
  # "SYMBOL", "ENTREZID", "UNIPROT", etc.).
  keytypes(org.Hs.eg.db)
  # [1] "ACCNUM"       "ALIAS"        "ENSEMBL"      "ENSEMBLPROT"  "ENSEMBLTRANS" "ENTREZID"     "ENZYME"       "EVIDENCE"    
  # [9] "EVIDENCEALL"  "GENENAME"     "GENETYPE"     "GO"           "GOALL"        "IPI"          "MAP"          "OMIM"        
  # [17] "ONTOLOGY"     "ONTOLOGYALL"  "PATH"         "PFAM"         "PMID"         "PROSITE"      "REFSEQ"       "SYMBOL"      
  # [25] "UCSCKG"       "UNIPROT"     
  
  # bitr() (Biological Id TRanslator):
  # Función de clusterProfiler que toma el vector turquoise_geneinfo$ENSEMBL
  # (los IDs limpios sin versión decimal) y los convierte simultáneamente a 
  # Entrez Gene ID y Gene Symbol. Esto se hace así porque la mayoría de las 
  # funciones de enriquecimiento requieren de identificadores numéricos EntrezID
  eg = bitr(turquoise_geneinfo$ENSEMBL, 
            fromType = "ENSEMBL", 
            toType = c("ENTREZID", "SYMBOL"), 
            OrgDb = "org.Hs.eg.db")
  
  dim(eg)  
  # 4809 exitosos de 6184 genes 
  
  head(eg)
  
  # Se guardan los datos
  saveRDS(eg, file = "Enriquecimiento/Intestino/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.rds")
  write.csv(eg, file = "Enriquecimiento/Intestino/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.csv", row.names = F)
  
  
  head(turquoise_geneinfo)
  
  # Se crea una columna con SYMBOL en la base a partir de la columna SYMBOL de 
  # la base eg haciendo match() entre la columna ENSEMBL de la matriz original y
  # la matriz eg en la columna ENSEMBL, con esta función, los valores sin 
  # concordancia se asignan con NA.
  turquoise_geneinfo$org.Hs.eg.db_Symbol = eg$SYMBOL[match(turquoise_geneinfo$ENSEMBL, eg$ENSEMBL)]
  # Se hace algo similar que en el paso anterior pero para generar la columna
  # con el EntrezID usando las mismas columnas de ENSEMBL para hacer el match.
  turquoise_geneinfo$org.Hs.eg.db_Entrezid = eg$ENTREZID[match(turquoise_geneinfo$ENSEMBL, eg$ENSEMBL)]
  head(turquoise_geneinfo)
  
  # Se guarda la base de datos con las nuevas columnas.
  turquoise_geneinfo_add = data.frame(gene_id = turquoise_geneinfo$gene_id,
                                 # Se usó esta columna, pero en realidad, la
                                 # equivalente es oficial_symbol que tiene
                                 # NA en los genes que no tienen SYMBOL.
                                 Description = turquoise_geneinfo$Description, 
                                 ENSEMBL = turquoise_geneinfo$ENSEMBL,
                                 org.Hs.eg.db_Symbol = turquoise_geneinfo$org.Hs.eg.db_Symbol,
                                 org.Hs.eg.db_Entrezid = turquoise_geneinfo$org.Hs.eg.db_Entrezid,
                                 kME = turquoise_geneinfo$kME)
  head(turquoise_geneinfo_add)
  
  saveRDS(turquoise_geneinfo_add, file =  "Enriquecimiento/Intestino/turquoise_geneinfo_ID_transform.rds")
  write.csv(turquoise_geneinfo_add, file = "Enriquecimiento/Intestino/turquoise_geneinfo_ID_transform.csv", row.names = F)
}



#--------------------------------- GO pathway ----------------------------------

eg = readRDS("Enriquecimiento/Intestino/clusterProfiler_ENSEMBL2ENTREZID2SYMBOL.rds")
dim(eg) 
# 4809 genes tienen symbol y entrezid ID


# Función de clusterProfiler que evalúa mediante una distribución 
# hipergeométrica (prueba exacta de Fisher) si los genes del módulo aparecen en 
# términos ontológicos con una frecuencia significativamente mayor a la esperada
# por azar.

# Al usar ont = "ALL", se penaliza mucho más cualquier ruta en la que esté 
# CYP2D6, por lo que se optó hacerlo por separado para ver en cuáles términos
# si se encuentra. Esto sucede porque en el módulo hay pocos genes CYP por lo 
# que los términos referentes a estas enzimas son muy poco frecuentes. Por lo
# tanto, tienen un valor p < 0.05, pero un valor q > 0.05 (FDR) y son filtrados.

GO_result_total = enrichGO(eg$ENTREZID, # Se usa el número de EntrezID
                           # Base de datos de anotación genómica local para H. sapiens
                           OrgDb = org.Hs.eg.db,
                           # Evalúa simultáneamente los tres dominios de la ontología
                           # génica en una sola corrida: Biological Process, Cellular
                           # Component y Molecular Function.
                           ont = "ALL",
                           # Corrección de pruebas de hipótesis múltiples de Benjamini
                           # -Hochberg (control de la tasa de falsos descubrimientos
                           # o FDR).
                           pAdjustMethod = "BH",
                           # Umbral máximo para el valor p nominal.
                           pvalueCutoff = 0.05,
                           # mbral estricto para el valor q (FDR corregido). Solo se
                           # retienen términos con un error de falso positivo inferior al 5%.
                           qvalueCutoff = 0.05,
                           # Informa a la función el tipo de identificador de los genes
                           # de entrada.
                           keyType = "ENTREZID",
                           # Parámetro clave de interpretabilidad. Traduce
                           # automáticamente los IDs numéricos de Entrez dentro de la
                           # columna de genes enriquecidos (geneID) a sus nombres HGNC
                           # legibles (ej. muestra CYP2D6/CYP3A4/ALB en lugar de 1565/
                           # 1576/213).
                           readable = T)
# 

dim(GO_result_total) 
# ## 202 terms
head(GO_result_total)

saveRDS(GO_result_total, file =  "Enriquecimiento/Intestino/turquoise_enrich_GO_original.rds")
write.csv(GO_result_total, file = "Enriquecimiento/Intestino/turquoise_enrich_GO_original.csv", row.names = F)

#--------------------------------- KEGG pathway --------------------------------

# Evalúa la sobre-representación de los genes del módulo dentro de la base de 
# datos Kyoto Encyclopedia of Genes and Genomes. A diferencia de GO (que usa una
# base de datos local preinstalada), enrichKEGG consulta directamente la API web
# de KEGG en tiempo real.
KEGG_result <- enrichKEGG(gene = eg$ENTREZID,
                          # Código de tres letras asignado por KEGG a la especie
                          # humana (Homo sapiens).
                          organism = "hsa",
                          # Mismos filtros estadísticos aplicados en GO ($FDR < 
                          # 0.05$ tras corrección Benjamini-Hochberg).
                          pvalueCutoff = 0.05, 
                          pAdjustMethod = "BH",
                          qvalueCutoff  = 0.05)

dim(KEGG_result) 
## (KEGG_result) 
# [1]  48 14 terms

head(KEGG_result)

kk = setReadable(KEGG_result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
head(kk)

saveRDS(kk, file = "Enriquecimiento/Intestino/turquoise_enrich_KEGG_original.rds")
write.csv(kk, file = "Enriquecimiento/Intestino/turquoise_enrich_KEGG_original.csv", row.names = F)

#--------------Obtener las rutas GO y KEGG que incluyen a CYP2D6----------------
# Este código identifica todos los términos de Gene Ontology (GO) enriquecidos 
# en el módulo turquesa en los que participa CYP3A4, extrae el conjunto de genes
# que colaboran con él en esas funciones biológicas y recupera sus métricas de 
# red (kME, IDs) desde la tabla de anotación. 

library(stringr)

GO_result = readRDS("Enriquecimiento/Intestino/turquoise_enrich_GO_original.rds")
turquoise_geneinfo = readRDS("Enriquecimiento/Intestino/turquoise_geneinfo_ID_transform.rds")

head(turquoise_geneinfo)

dim(turquoise_geneinfo) 
## 6184 6


### CYP2D6 GO pathway


# GO_result$geneID: Accede a la columna geneID del data frame. Dado que se 
# ejecutó readable = TRUE en enrichGO, esta columna #contiene los símbolos 
# génicos separados por diagonales (ej. "CYP3A4/CYP2D6/ALB").
# sapply(...): Itera sobre cada uno de los términos ontológicos enriquecidos.
CYP2D6_flag = sapply(GO_result@result$geneID, 
                     function(x)
                       # str_split(x, "/") + unlist(...): Divide la cadena de 
                       # texto en un vector individual de símbolos génicos. 
                     {"CYP2D6" %in% unlist(str_split(x, "/"))}
)

# Cuantifica cuántos términos ontológicos contienen a CYP2D6 (TRUE) frente a 
# cuántos no lo contienen (FALSE).
table(CYP2D6_flag) 
## 30 términps GO que incluyen CYP2D6

#------------------No aplicable en este caso de hígado para CYP2D6--------------

# Esta parte no se hace para CYP2D6 en hígado porque en el módulo azul, los 
# términos relacionados con CYP2D6 no pasan los filtros estadísticos. Por esta
# razón no se hace la selección de todos los genes con los que interactúa el gen
# en la función GOenrich().

#El argumento asis = TRUE preserva la estructura de los datos sin recalcular 
# internamente los espacios del objeto S4 de clusterProfiler.
CYP2D6_GO = GO_result[CYP2D6_flag, asis = T] 

# Toma la columna geneID de los 42 términos filtrados, divide todas las cadenas
# separadas por / y las aplana (unlist) en un único vector de texto largo con 
# todos los genes involucrados en esas rutas.
GO_geneID = unlist(str_split(CYP2D6_GO$geneID, "/")) 
# duplicated(GO_geneID): Elimina las repeticiones (equivalente a ejecutar 
# unique(GO_geneID)), reteniendo cada gen una sola vez.
GO_geneID_uniq = GO_geneID[!duplicated(GO_geneID)] 
# Devuelve el número total de genes únicos que comparten al menos un término
# funcional de GO con CYP3A4.
length(GO_geneID_uniq) # 448

head(GO_geneID_uniq)
# match(GO_geneID_uniq, blue_geneinfo$org.Hs.eg.db_Symbol): Localiza la 
# fila exacta que le corresponde a cada símbolo en la tabla maestra 
# blue_geneinfo.
# Genera un nuevo data frame con los genes funcionalmente vinculados a CYP2D6, 
# conservando sus métricas de centralidad en la red (kME y conectividad).
CYP2D6_GOterm_gene = turquoise_geneinfo[match(GO_geneID_uniq, turquoise_geneinfo$org.Hs.eg.db_Symbol), ]

# identical(...): Control de calidad que evalúa si la longitud del vector de 
# genes únicos coincide exactamente con el número de filas del data frame 
# resultante (TRUE confirma que no hubo pérdidas ni desfases en la asignación).
identical(length(GO_geneID_uniq), nrow(CYP2D6_GOterm_gene))
head(CYP2D6_GOterm_gene)

saveRDS(CYP2D6_GOterm_gene, file = "Enriquecimiento/Intestino/turquoise_genes_GO_relation.rds")

## Se procede con KEGG

library(stringr)

KEGG_result = readRDS("Enriquecimiento/Intestino/turquoise_enrich_KEGG_original.rds")
turquoise_geneinfo = readRDS("WGCNA/Intestino/turquoise_geneinfo.rds")

head(turquoise_geneinfo)
dim(turquoise_geneinfo) 
## 6184 5


### CYP2D6 KEGG term
CYP2D6_flag = sapply(KEGG_result@result$geneID, 
                     function(x){"CYP2D6" %in% unlist(str_split(x, "/"))}
)

# En este fragmento como en el anterior se hace una reducción y priorización 
# funcional de la red sobre el módulo. 
# Se extraen únicamente los genes que comparten rutas metabólicas enriquecidas
# de KEGG relacionadas con CYP2D6, recuperando las métricas de centralidad en la
# red como kME.

table(CYP2D6_flag) 
## 4 KEGG terms include CYP2D6

CYP2D6_KEGG = KEGG_result
idx = unname(which(CYP2D6_flag))
CYP2D6_KEGG@result = KEGG_result@result[idx, ]
CYP2D6_KEGG@result[, c("ID", "Description", "Count", "p.adjust", "qvalue")]

# Se extraen los índices numéricos limpios de las 4 rutas

CYP2D6_idx = which(CYP2D6_flag)

# Se filtran sobre la base original

CYP2D6_KEGG_new = KEGG_result@result[CYP2D6_idx, ]
nrow(CYP2D6_KEGG_new) # 4 rutas válidas

# Extrae la columna geneID de las 6 rutas válidas, divide las cadenas por / y 
# las aplana (unlist) en un solo vector continuo de caracteres con todos los 
# símbolos génicos involucrados.
KEGG_geneID = unlist(str_split(CYP2D6_KEGG_new$geneID, "/"))  
# !duplicated(...): Elimina las redundancias de genes que aparecen en más de una
# ruta KEGG (equivalente a unique()), dejando una lista con cada gen una sola 
# vez.
KEGG_geneID_uniq = unique(KEGG_geneID)
length(KEGG_geneID_uniq) # 78 genes

head(KEGG_geneID_uniq) # "PIK3CB" "CYP2D6" "BAD"    "NOTCH1" "GSTK1"  "GNG10" 

CYP2D6_KEGGterm_gene = turquoise_geneinfo[match(KEGG_geneID_uniq, turquoise_geneinfo_add$org.Hs.eg.db_Symbol), ]
identical(length(KEGG_geneID_uniq), nrow(CYP2D6_KEGGterm_gene))
head(CYP2D6_KEGGterm_gene)

saveRDS(CYP2D6_KEGGterm_gene, file = "Enriquecimiento/Intestino/turquoise_genes_KEGG_relation.rds")

# Revisar las rutas a las que pertenecen
CYP2D6_KEGG_new[, c("ID", "Description", "Count", "geneID")]
# ID                                  Description Count
# hsa00980 hsa00980 Metabolism of xenobiotics by cytochrome P450    31
# hsa00982 hsa00982            Drug metabolism - cytochrome P450    29
# hsa04726 hsa04726                         Serotonergic synapse    32
# hsa01522 hsa01522                         Endocrine resistance    21

#------------------------GO KEGG visualización de rutas-------------------------

## GO terms ¡ª¡ª CYP2D6(0)
## KEGG terms ¡ª¡ª CYP3A4(4)

library(clusterProfiler)
library(topGO)  
library(ggplot2)
library(stringr)

## bubble plot GO

p1 = dotplot(CYP2D6_GO, 
             x = "Count",
             showCategory = 20, 
             color = "qvalue", 
             title="Enrichment GO Top 20 - CYP2D6 Intestine")

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 8,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )

print(p1)
dev.off()
ggsave("Enriquecimiento/Intestino/GO_CYP2D6_top20_qvalue.png", 
       plot = p1, width = 9, height = 4, dpi = 600)

## Gráfico bubble de KEGG

p1 = dotplot(CYP2D6_KEGG, 
             x = "Count", 
             showCategory = nrow(CYP2D6_KEGG), 
             color = "qvalue", 
             title="Enrichment KEGG All - CYP2D6")
p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 30))

print(p1)
dev.off()

ggsave("Enriquecimiento/Intestino/KEGG_enrich_CYP2D6_qvalue.png",
       plot = p1,
       width = 7,
       height = 4,
       dpi = 600)

## barplot GO

p1 = barplot(CYP2D6_GO[order(CYP2D6_GO@result$qvalue), asis = T], 
             showCategory = 20, 
             color = "qvalue", 
             title="Enrichment GO Top 20 - CYP2D6") 

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 7,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 30, b = 20, l = 10, unit = "pt")
  )

print(p1)
dev.off()

ggsave("Enriquecimiento/Intestino/GO_barplot_qvaluetop20_CYP2D6.png", 
       plot = p1, width = 7, height = 4, dpi = 600)


### Gráfico como en la Figura complementaria 2. Partiendo de GO_result_total

# Se extrae el dataframe con los términos significativos (se puso como corte
# q < 0.05 y p < 0.05)
df_go = as.data.frame(CYP2D6_GO)

# Se buscan los 10 términos Top con mayor "count" dentro de cada dominio (BP, CC y MF)
df_top_go = do.call(rbind, lapply(c("BP", "CC", "MF"), function(dom) {
  sub_df = df_go[df_go$ONTOLOGY == dom, ]
  sub_df = sub_df[order(sub_df$Count, decreasing = TRUE), ]
  head(sub_df, 10) # Aquí se puede cambiar el 10 por el número de rutas a mostrar.
}))

# Se fija el orden de los factores para que se agrupen los términos por dominio
df_top_go$ONTOLOGY = factor(df_top_go$ONTOLOGY, levels = c("BP", "CC", "MF"))
df_top_go = df_top_go[order(df_top_go$ONTOLOGY, df_top_go$Count), ]
df_top_go$Description = factor(df_top_go$Description, levels = unique(df_top_go$Description))

# Se genera el barplot estilo Figure S2, coloreado por ontology
p_go_bar = ggplot(df_top_go, aes(x = Count, y = Description, fill = ONTOLOGY)) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    name = "ONTOLOGY",
    values = c("BP" = "#F8766D", "CC" = "#00BA38", "MF" = "#619CFF")
  ) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  labs(
    x = "Num of Genes",
    y = NULL,
    title = "Enrichment GO of CYP2D6 Turquoise Module Genes"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 7.5, lineheight = 0.85, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legent.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 8.5),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 15, unit = "pt")
  )

print(p_go_bar)

ggsave("Enriquecimiento/Intestino/GO_turquoise_CYP2D6_barplot_ONTOLOGY_FigS2.png",
       plot = p_go_bar,
       width = 8,
       height = 8,
       dpi = 600)
#-------------------------------------------------------------------------------

#### Barplot KEGG

p1 = barplot(CYP2D6_KEGG[order(CYP2D6_KEGG@result$qvalue), asis = T], 
             showCategory = nrow(CYP2D6_KEGG), 
             color = "qvalue", 
             title="Enrichment KEGG All") 

print(p1)
dev.off()

ggsave("Enriquecimiento/Intestino/KEGG_barplot_qvalue_CYP2D6.png", 
       plot = p1, width = 7, height = 4, dpi = 600)

dim(GO_result) 
## 202 GO terms

dim(KEGG_result) 
## 48 KEGG terms


turquoise_geneinfo = readRDS("Enriquecimiento/Intestino/turquoise_geneinfo_ID_transform.rds")
head(turquoise_geneinfo)

dim(turquoise_geneinfo) 
## 6184 6


########## Todo el módulo turquesa
####### bubble plot GO
p1 = dotplot(GO_result[order(GO_result@result$Count, decreasing = T), asis = T],
             x = "Count",
             showCategory = 20, 
             color = "p.adjust", 
             title="Enrichment GO Top 20 of Turquoise Module Genes")

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 7,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 30, b = 20, l = 10, unit = "pt")
  )

print(p1)
dev.off()
ggsave("Enriquecimiento/Intestino/GO_turquoise_module_p_adjust.png", 
       plot = p1, width = 9, height = 4, dpi = 600)

######### KEGG bubble plot módulo turquesa

p1 = dotplot(KEGG_result[order(KEGG_result@result$Count, decreasing = T), asis = T], 
             x = "Count", 
             showCategory = nrow(KEGG_result), 
             color = "p.adjust", 
             title ="Enrichment KEGG All of Turquoise Module Genes")

p1 = p1 + scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    # 2. Reducir tamaño de letra y ajustar espaciado entre renglones del texto envuelto
    axis.text.y = element_text(
      size = 7,          # Tamaño de letra (ajústalo entre 7 y 9)
      lineheight = 0.85, # Espaciado vertical entre líneas del mismo término
      color = "black"
    ),
    
    # 3. Extender el margen exterior izquierdo para dar espacio al texto
    # Margen: c(arriba, derecha, abajo, izquierda)
    plot.margin = margin(t = 10, r = 30, b = 20, l = 10, unit = "pt")
  )

print(p1)
dev.off()
ggsave("Enriquecimiento/Intestino/KEGG_turquoise_pajust.png",
       plot = p1,
       width = 7,
       height = 7,
       dpi = 600)

####### barplot
### GO result
p1 = barplot(GO_result[order(GO_result@result$Count, decreasing = T), asis = T], 
             showCategory = 20, 
             color = "p.adjust", 
             title="Enrichment GO Top20 of Turquoise Module Genes") 
p1 = p1 + 
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    axis.text.y = element_text(size = 7.5, lineheight = 0.8, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )

print(p1)
dev.off()

ggsave("Enriquecimiento/Intestino/GO_turquoise_barplot.png",
       plot = p1,
       width = 7,
       height = 5,
       dpi = 600)

### Barplot KEGG Total Module
p1 = barplot(KEGG_result[order(KEGG_result@result$Count, decreasing = T), asis = T], 
             showCategory = nrow(KEGG_result), 
             color = "p.adjust", 
             title="Enrichment KEGG All of Turquoise Module Genes")

p1 = p1 + 
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  theme(
    axis.text.y = element_text(size = 9, lineheight = 0.8, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 25, unit = "pt")
  )
print(p1)
dev.off()

ggsave("Enriquecimiento/Intestino/KEGG_turquoise_barplot_padjust.png",
       plot = p1,
       width = 7,
       height = 7,
       dpi = 600)

### Gráfico como en la Figura complementaria 2. Partiendo de GO_result_total
GO_result_total = readRDS("Enriquecimiento/Intestino/turquoise_enrich_GO_original.rds")

# Se extrae el dataframe con los términos significativos (se puso como corte
# q < 0.05 y p < 0.05)
df_go = as.data.frame(GO_result_total)

# Se buscan los 10 términos Top con mayor "count" dentro de cada dominio (BP, CC y MF)
df_top_go = do.call(rbind, lapply(c("BP", "CC", "MF"), function(dom) {
  sub_df = df_go[df_go$ONTOLOGY == dom, ]
  sub_df = sub_df[order(sub_df$Count, decreasing = TRUE), ]
  head(sub_df, 10) # Aquí se puede cambiar el 10 por el número de rutas a mostrar.
}))

# Se fija el orden de los factores para que se agrupen los términos por dominio
df_top_go$ONTOLOGY = factor(df_top_go$ONTOLOGY, levels = c("BP", "CC", "MF"))
df_top_go = df_top_go[order(df_top_go$ONTOLOGY, df_top_go$Count), ]
df_top_go$Description = factor(df_top_go$Description, levels = unique(df_top_go$Description))

# Se genera el barplot estilo Figure S2, coloreado por ontology
p_go_bar = ggplot(df_top_go, aes(x = Count, y = Description, fill = ONTOLOGY)) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    name = "ONTOLOGY",
    values = c("BP" = "#F8766D", "CC" = "#00BA38", "MF" = "#619CFF")
  ) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 50)) +
  labs(
    x = "Num of Genes",
    y = NULL,
    title = "Enrichment GO of Turquoise Module Genes"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 7.5, lineheight = 0.85, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legent.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 8.5),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 15, unit = "pt")
  )

print(p_go_bar)

ggsave("Enriquecimiento/Intestino/GO_turquoise_barplot_ONTOLOGY_FigS2.png",
       plot = p_go_bar,
       width = 8,
       height = 6,
       dpi = 600)

