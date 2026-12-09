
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
samtools faidx genoma_renombrado.fna chromosome1 > chromosome1.fna
```

Comprobamos su nombre y longitud:

```bash
seqkit fx2tab -n -i -l chromosome1.fna
```

Creamos su índice FASTA:

```bash
samtools faidx chromosome1.fna
```

### 6. Preparar la referencia para minimap2

Creamos un índice para alinear lecturas cortas pareadas:

```bash
minimap2 -x sr -d chromosome1.mmi chromosome1.fna
```

| Parámetro | Qué hace |
|---|---|
| `-x sr` | Utiliza la configuración para lecturas cortas. |
| `-d` | Guarda el índice de minimap2. |

### 7. Alinear las lecturas limpias

Regresamos a la carpeta principal del proyecto:

```bash
cd ..
```

Creamos la carpeta de alineamientos:

```bash
mkdir -p 05_alineamientos
```

Alineamos las lecturas pareadas contra el cromosoma seleccionado:

```bash
minimap2 -t 4 -ax sr \
    02_referencia/chromosome1.mmi \
    04_lecturas_limpias/CV1105_trimmed_R1.fq.gz \
    04_lecturas_limpias/CV1105_trimmed_R2.fq.gz \
    > 05_alineamientos/CV1105.sam
```

| Parámetro | Qué hace |
|---|---|
| `-t 4` | Utiliza cuatro hilos de procesamiento. |
| `-a` | Genera el alineamiento en formato SAM. |
| `-x sr` | Utiliza la configuración para lecturas cortas pareadas. |
| `>` | Guarda la salida en el archivo indicado. |

### 8. Ordenar el alineamiento y guardarlo en BAM

```bash
samtools sort -@ 4 \
    -o 05_alineamientos/CV1105_sorted.bam \
    05_alineamientos/CV1105.sam
```

Este comando ordena los alineamientos por coordenada y los guarda en formato BAM comprimido.

Creamos su índice:

```bash
samtools index 05_alineamientos/CV1105_sorted.bam
```

### 9. Obtener estadísticas del alineamiento

```bash
samtools flagstat 05_alineamientos/CV1105_sorted.bam \
    > 05_alineamientos/CV1105_flagstat.txt
```

Mostramos el informe:

```bash
cat 05_alineamientos/CV1105_flagstat.txt
```

### 10. Calcular la cobertura media del alineamiento

La cobertura indica cuántas lecturas cubren una posición del genoma. Calculamos su promedio para todo el cromosoma, incluyendo las posiciones sin lecturas:

```bash
samtools depth -aa 05_alineamientos/CV1105_sorted.bam | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media:", suma/posiciones, "X"}'
```

| Elemento | Qué hace |
|---|---|
| `samtools depth` | Calcula la profundidad de lectura en cada posición. |
| `-aa` | Incluye todas las posiciones, también las de cobertura cero. |
| `suma+=$3` | Suma las profundidades de la tercera columna. |
| `posiciones++` | Cuenta las posiciones analizadas. |
| `suma/posiciones` | Calcula la cobertura media. |

Por ejemplo:

```text
Cobertura media: 12.5 X
```

Esto significa que cada posición está cubierta, en promedio, por **12,5 lecturas**. Algunas posiciones pueden tener más cobertura y otras menos, incluso cero.
