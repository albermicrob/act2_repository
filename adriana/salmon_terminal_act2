# Proceso de uso de salmon para análisis de RNA-seq
Para la cuantificación se eligió **Salmon** en lugar de alineadores contra genoma como STAR o HISAT2, porque la referencia proporcionada es un transcriptoma 
(`Referencia.fasta`, 706 transcritos de 37 genes) y no un genoma con su anotación GTF, que es lo que esos alineadores necesitan. Salmon no hace 
un alineamiento completo base a base, sino un **mapeo selectivo**: identifica con qué transcritos es compatible cada lectura y reparte estadísticamente 
las lecturas ambiguas (las que encajan en varias isoformas de un mismo gen) mediante un algoritmo de máxima verosimilitud. Esto lo hace mucho más rápido y 
adecuado para estimar niveles de expresión. Además, su salida se integra directamente con `tximport`, que permite agregar las estimaciones de transcrito a 
nivel de gen usando la tabla `Transcrito_a_Gen.tsv`.

## Crear entorno
Comprueba la version y que está conda okay
```bash
conda --version
```
Crea el entorno
```bash
mamba create -n rnaseq -c conda-forge -c bioconda salmon fastqc multiqc -y
```
Activamos el entorno y comprobamos la versión de salmon 
```bash
mamba activate rnaseq
salmon --version
```
> [!NOTE]
> Si da un error tipo PackagesNotFoundError o nothing provides salmon, significa que no hay versión ARM --> borra el intento y crea el entorno en modo Intel
```bash
conda env remove -n rnaseq -y
CONDA_SUBDIR=osx-64 mamba create -n rnaseq -c conda-forge -c bioconda salmon fastqc multiqc -y
conda activate rnaseq
conda config --env --set subdir osx-64
salmon --version
```
### Comprobar 
Tienen que salir Design.csv, Fastqs, Genes, Referencia.fasta y Transcrito_a_Gen.tsv.

## Proceso de Salmon
### Índice
Antes de cuantificar se construye un índice del transcriptoma con, donde `-t` indica el fichero de transcritos de referencia e `-i` la carpeta en la que se 
guarda el índice. Este paso divide cada transcrito en fragmentos cortos de secuencia (*k-mers*, de 31 nucleótidos por defecto) 
y registra en qué transcritos aparece cada uno, de modo que después Salmon puede identificar rápidamente el posible origen de cada lectura buscando sus *k-mers* en el 
índice, en lugar de compararla con los 706 transcritos completos. El índice se genera una única vez y se reutiliza para cuantificar las 8 muestras.
```bash
salmon index -t Referencia.fasta -i salmon_idx
```
Recomiendo comprobar si se ha creado con `ls salmon_idx`

### Carpeta resultados
Crea la carpeta quant/, donde irán los resultados. -p hace que no dé error si ya existe (es el equivalente al showWarnings = FALSE de R).
```bash
mkdir -p quant
```

### Bucle de análisis
Ahora repite el bloque de dentro una vez por personaje, y en cada vuelta la variable s toma un nombre distinto.
Para no escribir 8 veces el mismo comando cambiando solo el nombre, se reducen ademas errores.
```bash
for s in AbrahamSimpson HomerSimpson MargeSimpson PattyBouvier SelmaBouvier BartSimpson LisaSimpson MaggieSimpson; do
  echo "== Cuantificando $s"
  salmon quant -i salmon_idx -l A \
    -1 Fastqs/${s}_R1.fastq.gz -2 Fastqs/${s}_R2.fastq.gz \
    --validateMappings -p 4 -o quant/${s}
done
```
Separamos por partes:
- `echo "== Cuantificando $s"` imprime qué muestra está procesando. Sirve para seguir el progreso y, si algo falla, saber en cuál
- `salmon quant` cuantifica una muestra, es el paso principal: cuenta cuántas lecturas vienen de cada transcrito
- `-i salmon_idx` usa el indice creado, para no trener que reindexar
- `-l A` tipo de librería automático: salmon detecta solo si la librería es stranded y en qué orientación van las lecturas--> el tipo que detecta queda en **lib_format_counts.json**
- `-1 ... -2 ...` Lectura 1 y lectura 2 de cada pareja: los datos son paired-end: cada fragmento de ARN se ha leído por los dos extremos (usar ambas lecturas hace la asignación más precisa)
- `${s}` se sustituye por el nombre del personaje: ie, Fastqs/HomerSimpson_R1.fastq.gz --> las llaves marcan dónde acaba el nombre de la variable (sin ellas, bash buscaría una variable llamada s_R1)
- `--validateMappings` confirma cada mapeo con un alineamiento real
- `-p 4` usa cuatro procesadores
- `-o quant/${s}` output es en carpeta nueva quant/

### Final del análsis
Listamos para ver que aparezcan todas las carpetas que se deberian haber creado
```bash
ls quant
```
Hacemos un _mapping rate_. Es el porcentaje de lecturas que Salmon ha podido asignar a algún transcrito. Es el indicador principal de calidad del alineamiento (criterio 1.2): si fuera bajo, querría decir que la referencia no corresponde a las lecturas.
```bash
grep -h "Mapping rate" quant/*/logs/salmon_quant.log
```
Hacer al final un `pwd` para tener el working directory y poder ponerlo en R
