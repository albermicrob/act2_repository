# análisis de expresión diferencial rna-seq: obeso1 vs normopeso
# actividad grupal (mubio03 act2) --> máster en bioinformática UNIR
# adriana toyos vañó
# pipeline a usar: salmon (terminal) --> tximport (agregación a gen) --> DESeq2 --> figuras
# estilo: tidyverse + paletas de fishualize

setwd("/Users/adritv/unir/omicas/Act2_omics_grupal/TallerGrupal_Ficheros")   # pega aquí lo que te dio pwd
list.files("quant")

# 1. preparamos el entorno, instalamos todos los paquetes que hagan falta antes de empezar

if (!require("BiocManager", quietly = TRUE)){ # comprobamos si el paquete está instalado sin cargarlo
    install.packages("BiocManager") # si no está, se instala
    BiocManager::install("DESeq2", force = TRUE)} # instalamos el programa que vamos a utilizar para el análisis diferencial de genes
    BiocManager::install("tximport")
library(DESeq2)
library(tximport)
# tximport is an R/Bioconductor package that imports transcript-level RNA-seq quantification estimates 
# (from tools like Salmon, kallisto, or RSEM) and summarizes them into gene-level count, abundance, 
# and length matrices for downstream analysis in packages like DESeq2, edgeR, and limma-voom

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"), update = FALSE)

sapply(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"), requireNamespace, quietly = TRUE)

if(!require(ggplot2)){
    install.packages("ggplot2")
    library(ggplot2)
}

if(!require(readr)){
    install.packages("readr")
    library(readr)
}

BiocManager::install("tximport")

library(tximport)

pak::pkg_install(c("fishualize"))
library(fishualize)

# cargar el ultimo tidyverse para darle prioridad a sus funciones
library(tidyverse)

rm(list = ls()) # limpiamos por si acaso las variables antes de empezar

# asegurar qeu estas en dir de trabajo!!

# 2. asignar parámetros (todo lo que se puede cambiar)
grupo_ref <- "Normopeso" # denominador del log2FC
grupo_test <- "Obeso1" # numerador del log2FC (log2FC > 0 = más expresado en Obeso1)
umbral_padj <- 0.05 # FDR (Benjamini-Hochberg)
umbral_lfc <- 1 # log2FC mínimo (= cambio de 2 veces) --> revisar con la tabla de la sección 8
paleta_fish <- "Bodianus_pulchellus" # ver opciones con fishualize::fish_palettes()

# colores por grupo (los mismos en todas las figuras)
col_grupos <- setNames(fish(2, option = paleta_fish, begin = 0.2, end = 0.8), c(grupo_ref, grupo_test))

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# estilo para gráficos
tema <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
# theme_bw() es un estilo predefinido de ggplot2
# plot.title = element_text(face = "bold") pone el título en negrita
# legend.position = "bottom" coloca la leyenda debajo del gráfico en lugar de a la derecha, y así deja más espacio horizontal, que en un póster se agradece.

# función para guardar figuras
guardar <- function(p, nombre, w = 6, h = 5) {
  ggsave(file.path("figures", paste0(nombre, ".png")), p, width = w, height = h, dpi = 300)
  p # para verlo en plots 
}

# 3. leer los datos --> deja la columna del grupo lista para DESeq2
# read_csv("Design.csv") lee el fichero (readr --> tidyverse)
# show_col_types = FALSE evita que readr imprima en la consola el tipo de cada columna --> solo estético
# |> pipe para lo siguiente
design <- read_csv("Design.csv", show_col_types = FALSE) |>
    mutate(Condition = str_remove(Condition, "Sobrepeso/"), # "Sobrepeso/Obeso1" -> "Obeso1"
        Condition = factor(Condition, levels = c("Normopeso", "Obeso1", "Obeso2")))
design

# 4. quedarse solo con la comparativa asignada --> Obeso1 vs Normopeso
meta <- design |> # crea meta a partir de design --> es la tabla de metadatos que verá DESeq2
  filter(Condition %in% c(grupo_ref, grupo_test)) |> # filter() se queda solo con las filas que cumplen la condición
  mutate(Condition = factor(Condition, levels = c(grupo_ref, grupo_test))) |> 
  # mutate() vuelve a crear el factor, ahora solo con 2 niveles que nos interesan
  # normopeso va primero, así que es la referencia del log2FC.
  column_to_rownames("Sample") # convierte la columna Sample en nombres de fila
meta

# 4. importa Salmon y agrega transcritos a nivel de GEN (tximport)
tx2gene <- read_tsv("Transcrito_a_Gen.tsv", col_names = c("TXNAME", "GENEID"), show_col_types = FALSE)
# lee la tabla tsv

nrow(tx2gene) # return the number of rows or columns present in an array-like object
n_distinct(tx2gene$GENEID) # n_distinct() counts the number of unique combinations in a set of one or more vectors

files <- set_names(file.path("quant", rownames(meta), "quant.sf"), rownames(meta))
# file.path() construye rutas como "quant/HomerSimpson/quant.sf"
# set_names() pone a cada ruta el nombre de su muestra, para que las columnas de la matriz se llamen como los personajes
stopifnot(all(file.exists(files))) # comprueba que todo existe, si no se detiene

txi <- tximport(files, type = "salmon", tx2gene = tx2gene) # lee los quant.sf de salmon y suma los transcritos de cada gen
dim(txi$counts) # tiene que salir 37 genes x 5 muestras, comprobación --> [1] 37  5 

conteos_gen <- txi$counts |> round() |> as.data.frame() |> rownames_to_column("gene")
# redondea los conteos, los convierte en tabla con el nombre del gen como columna y los guarda en results/
write_csv(conteos_gen, "results/conteos_gen.csv")

# crea el objeto de DESeq2 (dds)
dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ Condition)
# txi: los conteos por gen y las longitudes de los transcritos
# colData = meta: a qué grupo pertenece cada muestra
# design = ~ Condition: la fórmula del modelo, es decir, "compara la expresión según la condición"
dds

# 5. ¿y hace falta normalizar? tamaño de librería y size factors
# Con tximport, DESeq2 usa factores de normalización por gen y muestra (corrigen también la
# longitud media de los transcritos)
dds <- estimateSizeFactors(dds)

lib <- tibble(Sample = colnames(dds),
    Condition = meta$Condition,
    lecturas = colSums(counts(dds)),
    size_factor = estimateSizeFactorsForMatrix(counts(dds)))
# size_factor: el factor por el que DESeq2 divide los conteos de cada 
# muestra para hacerlas comparables --> un valor de 1 significa que no hay que corregir nada
lib
write_csv(lib, "results/tamano_libreria_size_factors.csv") # guarda en results/

p_lib <- ggplot(lib, aes(x = Sample, y = lecturas, fill = Condition)) +
  geom_col() +
  geom_text(aes(label = sprintf("SF = %.3f", size_factor)), vjust = -0.4, size = 3) +
  scale_fill_manual(values = col_grupos) +
  labs(title = "Tamaño de librería por muestra", x = NULL,
       y = "Lecturas asignadas (conteos)", fill = "Grupo") +
  tema + theme(axis.text.x = element_text(angle = 45, hjust = 1))
guardar(p_lib, "01_tamano_libreria") # usamos la funcion definida al principio

# 6. filtrado de genes con muy pocos conteos
# Los genes con casi ninguna lectura no aportan información estadística
# el filtro del tutorial del profesor del tema 6 (>10 conteos en >=3 muestras) es demasiado estricto para
# unas 1300 lecturas por muestra, así que se exige >=10 conteos en al menos tantas
# muestras como tiene el grupo más pequeño (Obeso1 = 2).
n_min <- min(table(meta$Condition)) # tamaño del grupo más pequeño
keep  <- rowSums(counts(dds) >= 10) >= n_min # TRUE/FALSE para cada gen
cat("Genes antes del filtro:", nrow(dds), "| después:", sum(keep), "\n")
dds <- dds[keep, ] # se quedan solo los genes que pasan el filtro

# 7. análisis exploratorio --> transformación, PCA y distancias entre muestras
# Los conteos crudos tienen una varianza que crece con la media (los genes muy
# expresados "dominan") --> la transformación VST la estabiliza y deja los datos en
# una escala ~log2, adecuada para PCA, distancias y heatmaps
# - vst() es una versión rápida que necesita >1000 genes, con 37 se usa la completa
# - blind = TRUE la transformación no conoce los grupos (exploración sin sesgo)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
vsd

# 7.1 PCA --> resume la variación de los 37 genes en 2 ejes (PC1 y PC2).
# Si las muestras se separan por grupo en PC1, la condición es la principal fuente de variación.
library(ggrepel)
pca <- plotPCA(vsd, intgroup = "Condition", ntop = nrow(vsd), returnData = TRUE) # ntop = todos los genes
pct <- round(100 * attr(pca, "percentVar"), 1) # % de varianza explicada por PC1 y PC2

p_pca <- ggplot(pca, aes(PC1, PC2, colour = Condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3.5, show.legend = FALSE) + # etiquetas que no se solapan
  scale_colour_manual(values = col_grupos) +
  labs(title = "PCA de las muestras (VST, todos los genes)",
       x = paste0("PC1: ", pct[1], "% varianza"),
       y = paste0("PC2: ", pct[2], "% varianza"),
       colour = "Grupo") +
  tema
guardar(p_pca, "02_PCA")

# 7.2 Heatmap de distancias: cuanto más oscuro/claro (según paleta), más parecidas
# son dos muestras. El clustering agrupa automáticamente las más similares.
dist_mat <- as.matrix(dist(t(assay(vsd))))        # distancia euclídea entre muestras
ann_col  <- data.frame(Grupo = meta$Condition, row.names = rownames(meta))  # barra de color por grupo
library(pheatmap)
pheatmap(dist_mat,
         annotation_col    = ann_col,
         annotation_colors = list(Grupo = col_grupos),
         color             = rev(fish(50, option = paleta_fish)),
         main              = "Distancia euclídea entre muestras (VST)",
         filename          = "figures/03_distancias_muestras.png", width = 6, height = 5)



# 8 --> expresión con DESeq2
dds <- DESeq(dds, fitType = "local") # estima cuánto varía cada gen entre réplicas del mismo grupo
plotDispEsts(dds) # un control de que el ajuste ha ido bien y no hace falta ponerlo en el póster

# nombre del coeficiente que compara Obeso1 frente a Normopeso
coef_name <- paste0("Condition_", grupo_test, "_vs_", grupo_ref)
resultsNames(dds)   # comprobar que coef_name aparece aquí
# deberia salir "Condition_Obeso1_vs_Normopeso"

# resultados --> log2FC = log2(Obeso1 / Normopeso) y padj = p-valor corregido
res <- results(dds, contrast = c("Condition", grupo_test, grupo_ref), alpha = umbral_padj)
# alpha = 0.05 es el nivel de significación que DESeq2 usa para optimizar el filtrado interno de genes
summary(res)

# con pocas réplicas, los log2FC de genes poco expresados o
# muy variables pueden salir exagerados --> apeglm los "encoge" hacia 0 según su
# incertidumbre, dando estimaciones más fiables para ordenar e interpretar
res_shr <- tryCatch(
  lfcShrink(dds, coef = coef_name, type = "apeglm"),
  error = function(e) {
    message("apeglm no disponible (", conditionMessage(e), ") -> type = 'normal'")
    lfcShrink(dds, coef = coef_name, type = "normal")
  })
# lfcShrink() con pocas réplicas, algunos log2FC salen exagerados por ruido, 
# sobre todo en genes poco expresados --> el shrinkage "encoge" cada log2FC hacia 0 
# en función de lo incierto que sea --> os fiables casi no cambian y los dudosos bajan mucho

# hacemos la tabla de resultados ordenada, con el log2FC encogido y la categoría de cada gen
res_df <- as.data.frame(res) |>
  rownames_to_column("gene") |>
  as_tibble() |> # left_join(..., by = "gene") junta dos tablas emparejando filas por el nombre del gen
  left_join(as.data.frame(res_shr) |> rownames_to_column("gene") |>
    select(gene, log2FC_shrunk = log2FoldChange), by = "gene") |>
  mutate(categoria = case_when(
    padj < umbral_padj & log2FoldChange >  umbral_lfc ~ paste("Up en", grupo_test),
    padj < umbral_padj & log2FoldChange < -umbral_lfc ~ paste("Down en", grupo_test),
    TRUE ~ "NS")) |>
  # case_when() es un "si… entonces…" con varias condiciones, que se comprueban en orden:
  # si padj < 0,05 y log2FC > 1 → "Up en Obeso1";
  # si padj < 0,05 y log2FC < −1 → "Down en Obeso1";
  # TRUE ~ significa "en cualquier otro caso" → "NS" (no significativo)
  arrange(padj, desc(abs(log2FoldChange)))         # primero los más significativos
res_df

# justificar el umbral de log2FC elegido
res_df |>
  select(gene, baseMean, log2FoldChange, log2FC_shrunk, pvalue, padj, categoria) |>
  print(n = Inf) # printeamos todas del tibble

# histograma de p-valores --> lo esperable es una distribución plana con un pico cerca de 0
hist(res_df$pvalue, breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")

# Genes diferencialmente expresados (DEGs) según los umbrales de la sección 1
degs <- res_df |> filter(categoria != "NS")
cat("DEGs (padj <", umbral_padj, "y |log2FC| >", umbral_lfc, "):", nrow(degs),
    "| Up:", sum(degs$log2FoldChange > 0), "| Down:", sum(degs$log2FoldChange < 0), "\n")

# Tablas que usará todo el grupo (una única fuente de resultados)
write_csv(res_df, "results/deseq2_resultados.csv")
write_csv(degs, "results/deseq2_DEGs.csv")

# 9 --> tabla de expresión gen x personaje (conteos normalizados)
# pedida en el enunciado!! cuánto expresa cada personaje cada gen, ya normalizado,
# junto con el log2FC y el padj de la comparación.
tabla_expr <- counts(dds, normalized = TRUE) |>
  round(1) |>
  as.data.frame() |>
  rownames_to_column("gene") |>
  as_tibble() |>
  left_join(res_df |> select(gene, log2FoldChange, padj), by = "gene") |>
  arrange(padj)
print(tabla_expr, n = Inf)
write_csv(tabla_expr, "results/tabla_expresion_gen_x_personaje.csv")

# 10 --> visualización de resultados
# colores por categoría: Up = color de Obeso1, Down = color de Normopeso, NS = gris
col_cat <- setNames(c(col_grupos[[grupo_test]], col_grupos[[grupo_ref]], "grey70"),
  c(paste("Up en", grupo_test), paste("Down en", grupo_test), "NS"))

# volcano plot --> eje X = magnitud del cambio, eje Y = significación
# arriba a los lados = genes que cambian mucho y de forma significativa
p_volc <- ggplot(res_df, aes(log2FoldChange, -log10(padj), colour = categoria)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_vline(xintercept = c(-umbral_lfc, umbral_lfc), linetype = 2) +   # umbral de log2FC
  geom_hline(yintercept = -log10(umbral_padj), linetype = 2) +          # umbral de padj
  geom_text_repel(data = degs, aes(label = gene), size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = col_cat) +
  labs(title = paste("Volcano plot:", grupo_test, "vs", grupo_ref),
    x = paste0("log2 Fold Change (", grupo_test, " / ", grupo_ref, ")"),
    y = expression(-log[10]~"(padj)"),
    colour = NULL) +
  tema
guardar(p_volc, "04_volcano")
p_volc

# MA plot: eje X = expresión media, eje Y = cambio
# permite ver si los cambios dependen del nivel de expresión del gen
p_ma <- ggplot(res_df, aes(log10(baseMean), log2FoldChange, colour = categoria)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_hline(yintercept = 0) +
  geom_text_repel(data = degs, aes(label = gene), size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = col_cat) +
  labs(title = paste("MA plot:", grupo_test, "vs", grupo_ref),
    x = expression(log[10]~"(expresión media normalizada)"),
    y = "log2 Fold Change",
    colour = NULL) +
  tema
guardar(p_ma, "05_MA")

# heatmap de expresión de todos los genes
# z-score por gen: cada fila se centra en su media y se divide por su desviación,
# así se comparan patrones (más/menos que la media) y no niveles absolutos.
mat_z <- t(scale(t(assay(vsd))))
mat_z <- mat_z[complete.cases(mat_z), ] # quita genes sin variación
ann_row <- data.frame(DEG = ifelse(rownames(mat_z) %in% degs$gene, "Sí", "No"), row.names = rownames(mat_z))  # marca qué genes son DEGs
pheatmap(mat_z,
  annotation_col = ann_col,
  annotation_row = ann_row,
  annotation_colors = list(Grupo = col_grupos, DEG = c("Sí" = "black", "No" = "grey90")),
  color = fish(100, option = paleta_fish),
  fontsize_row = 7,
  main = paste("Expresión (z-score VST):", grupo_test, "vs", grupo_ref),
  filename = "figures/06_heatmap_genes.png", width = 6, height = 8)

# expresión de cada DEG por personaje: barras = media del grupo, puntos = cada muestra
if (nrow(degs) > 0) {
  df_degs <- counts(dds, normalized = TRUE)[degs$gene, , drop = FALSE] |>
    as.data.frame() |>
    rownames_to_column("gene") |>
    pivot_longer(-gene, names_to = "Sample", values_to = "conteos_norm") |>  # formato largo para ggplot
    left_join(meta |> rownames_to_column("Sample"), by = "Sample")

  medias <- df_degs |>
    group_by(gene, Condition) |>
    summarise(conteos_norm = mean(conteos_norm), .groups = "drop")

  p_degs <- ggplot(df_degs, aes(Condition, conteos_norm, fill = Condition)) +
    geom_col(data = medias, alpha = 0.5) +
    geom_point(size = 2.5, shape = 21, colour = "black") +
    geom_text_repel(aes(label = str_remove(Sample, "Simpson")), size = 2.5) +
    facet_wrap(~ gene, scales = "free_y") + # un panel por gen, cada uno con su escala
    scale_fill_manual(values = col_grupos) +
    labs(title = "Expresión de los genes diferencialmente expresados",
         x = NULL, y = "Conteos normalizados (DESeq2)", fill = "Grupo") +
    tema
  guardar(p_degs, "07_DEGs_por_personaje", w = 8, h = 6)
}

# 11 --> enriquecimiento funcional (ORA con GO Biological Process)
hacer_enriquecimiento <- TRUE
if (hacer_enriquecimiento && nrow(degs) > 0) {
  for (p in c("clusterProfiler", "org.Hs.eg.db", "enrichplot"))
    if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)

  ego <- enrichGO(gene = degs$gene,
    OrgDb = org.Hs.eg.db,
    keyType = "SYMBOL", # nuestros genes están como símbolo (LEP, FTO...)
    ont = "BP", # Biological Process
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    minGSSize = 5,
    maxGSSize = 500)
  ego_df <- if (is.null(ego)) data.frame() else as.data.frame(ego)
  cat("Términos GO:BP significativos:", nrow(ego_df), "\n")
  write_csv(ego_df, "results/enriquecimiento_GO_BP.csv")

  if (nrow(ego_df) > 0) {
    p_go <- dotplot(ego, showCategory = 10) +
      scale_colour_fish(option = paleta_fish, direction = -1, discrete = FALSE) +
      ggtitle(paste("GO:BP - DEGs", grupo_test, "vs", grupo_ref))
    guardar(p_go, "08_enriquecimiento_GO", w = 8, h = 6)
  }
}

# reproducibilidad
# guarda las versiones de R y de todos los paquetes usados (para el README/metodología)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Listo. Tablas en results/, figuras en figures/\n")

# install.packages("patchwork")   # solo una vez
library(patchwork)

hm_genes <- pheatmap(mat_z,
  annotation_col = ann_col,
  annotation_row = ann_row,
  annotation_colors = list(Grupo = col_grupos, DEG = c("Sí" = "black", "No" = "grey90")),
  color = fish(100, option = paleta_fish),
  fontsize_row = 7,
  main = paste("Expresión (z-score VST):", grupo_test, "vs", grupo_ref),
  silent = TRUE)

hm_dist <- pheatmap(dist_mat,
  annotation_col = ann_col,
  annotation_colors = list(Grupo = col_grupos),
  color = rev(fish(50, option = paleta_fish)),
  main = "Distancia euclídea entre muestras",
  silent = TRUE)   # crea el objeto sin dibujarlo

# Los heatmaps de pheatmap se "envuelven" para que patchwork los trate como un panel más
panel_dist  <- wrap_elements(full = hm_dist$gtable)
panel_genes <- wrap_elements(full = hm_genes$gtable)

figura <- (p_lib | p_pca | panel_dist) /
  (p_volc | p_ma) /
  (panel_genes | p_degs) +
  plot_layout(heights = c(1, 1, 1.6)) + # la última fila más alta (heatmap largo)
  plot_annotation(tag_levels = "A", # letras A, B, C... en cada panel
    title = "RNA-seq: Obeso1 vs Normopeso",
    theme = theme(plot.title = element_text(size = 18, face = "bold")))

figura
ggsave("figures/00_figura_combinada.png", figura, width = 16, height = 18, dpi = 300)
