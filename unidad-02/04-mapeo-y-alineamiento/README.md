
## Genomas de referencia, estructuras y preparación para análisis

### 1. Buscar el genoma de referencia

[Entramos a la base de datos de genomas de referencia de NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/)

- Ahí tendremos un buscador por nombres taxonómicos, género, familia and so on..

- Buscaremos el genoma de referencia de la especie *Conus crotchii*. Nos vamos a detalles (view details). Luego vamos a FTP y copiamos el link del archivo que tiene las secuencias a nivel cromosoma (*fna.gz)

### 2. Descargar el genoma

Entramos en la carpeta de referencia:

```bash
cd 02_referencia
```

Descargamos el ensamblaje y lo guardamos como `genoma.fna.gz`:

```bash
wget -O genoma.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/058/385/245/GCA_058385245.2_Acrotchii_CV1598_hap2/GCA_058385245.2_Acrotchii_CV1598_hap2_genomic.fna.gz
```

Descomprimimos el archivo:

```bash
gunzip genoma.fna.gz
```

### 3. Examinar las secuencias del ensamblaje

Obtenemos sus nombres y longitudes en pares de bases:

```bash
seqkit fx2tab -n -i -l genoma.fna > tamanos_secuencias.tsv
```

Mostramos las primeras 50 secuencias:

```bash
head -n 50 tamanos_secuencias.tsv
```

Contamos cuántas secuencias contiene el ensamblaje:

```bash
wc -l tamanos_secuencias.tsv
```

Cada fila corresponde a una secuencia del ensamblaje, que puede ser un cromosoma, un scaffold o un contig.

### 4. Renombrar las secuencias

Para facilitar la práctica, asignamos nombres consecutivos: `chromosome1`, `chromosome2`, etc.

```bash
awk '/^>/ {$0=">chromosome" ++n} {print}' genoma.fna > genoma_renombrado.fna
```

La numeración sigue el orden del FASTA original.

Comprobamos los nuevos nombres y longitudes:

```bash
seqkit fx2tab -n -i -l genoma_renombrado.fna > tamanos_secuencias_renombradas.tsv
```

```bash
head tamanos_secuencias_renombradas.tsv
```

### 5. Seleccionar un cromosoma para la práctica

Para reducir el tiempo de cálculo, trabajaremos únicamente con la secuencia renombrada como **chromosome1**.

Creamos el índice del genoma:

```bash
samtools faidx genoma_renombrado.fna
```

Extraemos el cromosoma:

```bash
samtools faidx genoma_renombrado.fna chromosome35 > chromosome35.fna
```

Comprobamos su nombre y longitud:

```bash
seqkit fx2tab -n -i -l chromosome35.fna
```

Creamos su índice FASTA:

```bash
samtools faidx chromosome1.fna
```

[Referencia chromosome35](https://www.dropbox.com/scl/fi/bu5mw794v15ns5k6i5rhl/chromosome35.fna?rlkey=rrfn3hml6xeo6cxeublbdlcue&st=sh9e52zq&dl=0)

[Indice chromosome35](https://www.dropbox.com/scl/fi/1zu6agu9d2gkp0av6167b/chromosome35.fna.fai?rlkey=9k21uqdoykv4tb4jgxidcwx16&st=hniw7ipx&dl=0)

### 6. Preparar la referencia para minimap2

Creamos un índice para alinear lecturas cortas pareadas:

```bash
minimap2 -x sr -d chromosome1.mmi chromosome1.fna
```

| Parámetro | Qué hace |
|---|---|
| `-x sr` | Utiliza la configuración para lecturas cortas. |
| `-d` | Guarda el índice de minimap2. |

### 7. Alinear las lecturas limpias y generar archivos SAM

Regresamos desde `02_referencia` a la carpeta principal del proyecto:

```bash
cd ..
```

Creamos la carpeta de alineamientos:

```bash
mkdir -p 05_alineamientos
```

#### Muestra CV1105

Alineamos las lecturas pareadas contra el cromosoma seleccionado:

```bash
minimap2 -t 4 -ax sr \
    02_referencia/chromosome1.mmi \
    04_lecturas_limpias/CV1105_trimmed_R1.fq.gz \
    04_lecturas_limpias/CV1105_trimmed_R2.fq.gz \
    > 05_alineamientos/CV1105.sam
```

#### Muestra CV1122: guardar únicamente las lecturas alineadas

Para mostrar esta alternativa, añadimos `--sam-hit-only`, que omite las lecturas no alineadas.

```bash
minimap2 -t 4 -ax sr --sam-hit-only \
    02_referencia/chromosome1.mmi \
    04_lecturas_limpias/CV1122_trimmed_R1.fq.gz \
    04_lecturas_limpias/CV1122_trimmed_R2.fq.gz \
    > 05_alineamientos/CV1122.sam
```

| Parámetro | Qué hace |
|---|---|
| `-t 4` | Utiliza cuatro hilos de alineamiento. |
| `-a` | Genera la salida en formato SAM. |
| `-x sr` | Utiliza la configuración para lecturas cortas pareadas. |
| `--sam-hit-only` | Omite las lecturas no alineadas. Se utiliza aquí para CV1122. |
| `>` | Guarda la salida en el archivo indicado. |

**SAM** es un formato de texto que contiene los alineamientos y sus características.

En CV1122, si solo una lectura de una pareja se alinea, se conserva esa lectura y se omite la no alineada.

Estos comandos todavía no filtran por MAPQ, duplicación ni profundidad.

### 8. Convertir de SAM a BAM y ordenar por coordenada

`samtools sort` permite realizar ambas operaciones en un solo comando:

```bash
samtools sort -@ 4 \
    -o 05_alineamientos/CV1105_sorted.bam \
    05_alineamientos/CV1105.sam
```

```bash
samtools sort -@ 4 \
    -o 05_alineamientos/CV1122_sorted.bam \
    05_alineamientos/CV1122.sam
```

**BAM** almacena los alineamientos en formato binario comprimido. Los archivos quedan ordenados por su posición en la referencia.

| Parámetro | Qué hace |
|---|---|
| `sort` | Ordena los alineamientos por coordenada. |
| `-@ 4` | Utiliza cuatro hilos adicionales de procesamiento y compresión. |
| `-o` | Indica el archivo de salida. |

Creamos los índices de los BAM:

```bash
samtools index CV1105_sorted.bam
```

```bash
samtools index CV1122_sorted.bam
```

Se generan los archivos:

```text
CV1105.sorted.bam.bai
CV1122.sorted.bam.bai
```

Los índices permiten acceder rápidamente a una región sin recorrer todo el archivo.

### 9. Convertir de BAM a CRAM

**CRAM** permite almacenar los alineamientos utilizando compresión basada en la referencia. Habitualmente ocupa menos espacio que BAM.

Primero aseguramos que la referencia FASTA tenga su índice:

```bash
samtools faidx 02_referencia/chromosome1.fna
```

Convertimos los BAM ordenados:

```bash
samtools view -@ 4 -C \
    -T 02_referencia/chromosome35.fna \
    -o 05_alineamientos/CV1105_sorted.cram \
    05_alineamientos/CV1105_sorted.bam
```

[Archivo cram CV1105](https://www.dropbox.com/scl/fi/4msfdwd3cb6jvtwwzuib4/CV1105.sorted.cram?rlkey=pgmu1a4ekhfo6my5oncwkczns&st=z5clrexf&dl=0)

```bash
samtools view -@ 4 -C \
    -T 02_referencia/chromosome35.fna \
    -o 05_alineamientos/CV1122_sorted.cram \
    05_alineamientos/CV1122_sorted.bam
```

[Archivo cram CV1122](https://www.dropbox.com/scl/fi/xtg8dk0y83u26q4lfbud5/CV1122.sorted.cram?rlkey=k4j49gc7h5euu8867y1zyg84u&st=e7vwd0n4&dl=0)


| Parámetro | Qué hace |
|---|---|
| `view` | Lee y convierte archivos de alineamiento. |
| `-@ 4` | Utiliza cuatro hilos adicionales de compresión. |
| `-C` | Genera la salida en formato CRAM. |
| `-T` | Proporciona la referencia FASTA. |
| `-o` | Indica el archivo CRAM de salida. |

**La referencia para CRAM es `chromosome1.fna`, no el índice de minimap2 `chromosome1.mmi`.**

Conservamos el FASTA exacto utilizado y su archivo `.fai`. No debemos sustituirlo por otra versión, cambiar sus secuencias o renombrarlas después.

### 10. Crear los índices de los CRAM

Como los BAM de entrada estaban ordenados por coordenada, los CRAM también lo están y pueden indexarse directamente:

```bash
samtools index 05_alineamientos/CV1105_sorted.cram
```

```bash
samtools index 05_alineamientos/CV1122_sorted.cram
```

Se generan los archivos:

```text
CV1105_sorted.cram.crai
CV1122_sorted.cram.crai
```

El recorrido realizado es:

```text
Lecturas FASTQ
      ↓ minimap2
Alineamiento SAM
      ↓ samtools sort
BAM ordenado e indexado
      ↓ samtools view -C -T
CRAM ordenado e indexado
```

### 11. Comprobar los archivos CRAM

Realizamos una comprobación rápida de sus cabeceras y del final de los archivos:

```bash
samtools quickcheck -v CV1105.sorted.cram
```

```bash
samtools quickcheck -v CV1122.sorted.cram
```

Si no muestran mensajes y terminan correctamente, pasan esta comprobación básica. Este comando no revisa todos los registros internos.

También podemos leer completamente los CRAM con su referencia y contar sus registros:

```bash
samtools view -c -T 02_referencia/chromosome35.fna CV1105.sorted.cram
```

```bash
samtools view -c -T 02_referencia/chromosome35.fna CV1122.sorted.cram
```

Comparamos los recuentos con los BAM correspondientes:

```bash
samtools view -c CV1105.sorted.bam
```

```bash
samtools view -c CV1122.sorted.bam
```

### 11. Contar los registros de alineamiento

Utilizamos la referencia del cromosoma 35, con su índice `.fai` ya creado.

```bash
samtools view -c \
    -T 02_referencia/chromosome35.fna \
    05_alineamientos/CV1105_sorted.cram
```

```bash
samtools view -c \
    -T 02_referencia/chromosome35.fna \
    05_alineamientos/CV1122_sorted.cram
```

El resultado indica el número de registros de alineamiento de cada archivo.

### 12. Obtener estadísticas del alineamiento

```bash
samtools flagstat \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05_alineamientos/CV1105_sorted.cram \
    > 05_alineamientos/CV1105_flagstat.txt
```

```bash
samtools flagstat \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05_alineamientos/CV1122_sorted.cram \
    > 05_alineamientos/CV1122_flagstat.txt
```

Mostramos los informes:

```bash
cat 05_alineamientos/CV1105_flagstat.txt
```

```bash
cat 05_alineamientos/CV1122_flagstat.txt
```

`flagstat` resume los registros alineados, secundarios, suplementarios, duplicados y las categorías de parejas.

Si se omitieron las lecturas no alineadas mediante `--sam-hit-only`, estas no aparecen en el informe.

### 13. Calcular la cobertura media del cromosoma 35

Incluimos todas las posiciones del cromosoma, también las que tienen cobertura cero.

#### CV1105

```bash
samtools depth -aa \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05_alineamientos/CV1105_sorted.cram \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1105:", suma/posiciones, "X"}' \
    > 05_alineamientos/CV1105_cobertura_media.txt
```

#### CV1122

```bash
samtools depth -aa \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05_alineamientos/CV1122_sorted.cram \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1122:", suma/posiciones, "X"}' \
    > 05_alineamientos/CV1122_cobertura_media.txt
```

Mostramos los resultados:

```bash
cat 05_alineamientos/CV1105_cobertura_media.txt
```

```bash
cat 05_alineamientos/CV1122_cobertura_media.txt
```

| Elemento | Qué hace |
|---|---|
| `-aa` | Incluye todas las posiciones, también las de cobertura cero. |
| `reference=02_referencia/chromosome35.fna` | Indica la referencia usada para crear los CRAM. |
| `suma+=$3` | Suma la profundidad de cada posición. |
| `posiciones++` | Cuenta las posiciones analizadas. |
| `suma/posiciones` | Calcula la cobertura media. |

Por ejemplo, una cobertura media de **12,5 X** significa que cada posición está cubierta, en promedio, por 12,5 lecturas.
### Documentación

- [minimap2](https://lh3.github.io/minimap2/minimap2.html)
- [SAMtools sort](https://www.htslib.org/doc/samtools-sort.html)
- [SAMtools view: conversión a CRAM](https://www.htslib.org/doc/samtools-view.html)
- [SAMtools index](https://www.htslib.org/doc/samtools-index.html)
- [SAMtools quickcheck](https://www.htslib.org/doc/samtools-quickcheck.html)
