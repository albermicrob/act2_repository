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

# Ejecutar
## Index
La indexación se hizo bien y generó un índice con 679 referencias a partir de los 706 transcritos de partida. La diferencia es poerque Salmon ha eliminado 27 transcritos con secuencia idéntica a la de otro. Todos los duplicados eliminados eran isoformas del mismo gen, por lo que no afectan a la cuantificación agregada a nivel de gen. Además, Salmon recorta las colas de poli-A de 4 transcritos, ya que son secuencias repetitivas que no ayudan a identificar el origen de las lecturas.

### Cuantificación con Salmon
Las muestras se cuantificaron con `salmon quant` en modo de alineamiento selectivo, detectando automáticamente el tipo de librería. Salmon identificó una librería de tipo **ISF**: las dos lecturas de cada pareja se orientan una hacia la otra (*Inward*), la librería conserva la información de hebra (*Stranded*) y la lectura 1 procede de la hebra del transcrito (*Forward*).

Las cinco muestras de la comparativa nuestra (Obeso1 vs Normopeso) se cuantificaron isn problema, con más del 99,5 % de los fragmentos asignados en todos los casos

| Muestra | Grupo | Fragmentos | Cuantificados | % |
|---|---|---|---|---|
| AbrahamSimpson | Obeso1 | 1320 | 1318 | 99,85 |
| HomerSimpson | Obeso1 | 1320 | 1319 | 99,92 |
| BartSimpson | Normopeso | 1328 | 1326 | 99,85 |
| LisaSimpson | Normopeso | 1320 | 1314 | 99,55 |
| MaggieSimpson | Normopeso | 1328 | 1324 | 99,70 |

En cambio, la cuantificación falló en las tres muestras del grupo Obeso2 (MargeSimpson, PattyBouvier y SelmaBouvier) con el error `Incompatible record set sizes`. Al revisar los ficheros he visto que en las tres muestras el fichero R2 contiene 24 lecturas más que el R1. En datos *paired-end* cada lectura de R1 debe tener su pareja en R2, así que esta descompensación indica que los ficheros están mal emparejados. **Como estas muestras no son parte de nuetsra comparativa, no se incluyeron en el análisis, lo pongo para que quede constancia del problema como resultado del control de calidad.**

### ls quant
Al hacer `ls quant` aparecen ocho carpetas en vez de solo las que ha funcionado el análisis con salmon, porque las carpetas se crean antes de realizar el proceso. 
Para comprobar que no se ha completado el proceso uso:
```bash
for d in quant/*/; do
  if [ -f "${d}quant.sf" ]; then echo "OK      $d"; else echo "SIN quant.sf  $d"; fi
done
```
En Marge, Patty y Selma llegó a crear la carpeta pero falló justo después, así que están vacías o incompletas (no tienen quant.sf):
```bash
OK      quant/AbrahamSimpson/
OK      quant/BartSimpson/
OK      quant/HomerSimpson/
OK      quant/LisaSimpson/
OK      quant/MaggieSimpson/
SIN quant.sf  quant/MargeSimpson/
SIN quant.sf  quant/PattyBouvier/
SIN quant.sf  quant/SelmaBouvier/
```




