# análisis de expresión diferencial rna-seq: obeso1 vs normopeso
# actividad grupal (mubio03 act2) --> máster en bioinformática UNIR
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
umbral_lfc <- 1 # |log2FC| mínimo (= cambio de 2 veces); revisar con la tabla de la sección 8
paleta_fish <- "Hypsypops_rubicundus" # ver opciones con fishualize::fish_palettes()

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# colores por grupo (los mismos en todas las figuras)
col_grupos <- setNames(fish(2, option = paleta_fish, begin = 0.2, end = 0.8), c(grupo_ref, grupo_test))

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
