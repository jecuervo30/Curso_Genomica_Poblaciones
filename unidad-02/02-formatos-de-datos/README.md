

# Formatos y características de los datos genómicos

## 1. Formatos de los datos genómicos

Los formatos genómicos almacenan distintos tipos de información: secuencias, calidad de las lecturas o variantes genéticas.

### FASTA: secuencias de ADN

Cada secuencia comienza con una cabecera identificada por `>`, seguida de los nucleótidos. No incluye valores de calidad.

```text
>chromosome1
ATGCTAGCTAGCTACGATCG
>chromosome2
GGCATCGATCGTTACGATCA
>chromosome3
TTAACCGGTTAAGCTAGCTA
```

Este archivo contiene tres secuencias. Los nombres son ilustrativos: las secuencias mostradas son fragmentos cortos, no cromosomas completos.

### FASTQ: lecturas y sus calidades

Cada registro ocupa cuatro líneas:

```text
@lectura_001
ATGCTAGCTA
+
IIIIIIIIII
```

1. Identificador de la lectura, precedido por `@`.
2. Secuencia de nucleótidos.
3. Separador `+`.
4. Calidad de cada base, codificada mediante caracteres.

En la codificación Phred+33, `I` representa Q40: una probabilidad estimada de error de 0,0001, equivalente al 0,01 % por base.

En secuenciación pareada, los archivos **R1 y R2** contienen las lecturas de los dos extremos de los mismos fragmentos de ADN.

### VCF: variantes genéticas y genotipos

Contiene las posiciones de las variantes, los alelos y los genotipos de los individuos respecto a un genoma de referencia.

```text
#CHROM       POS   ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  Individuo1  Individuo2  Individuo3
chromosome1  1000  .   A    G    60    PASS    .     GT      0/0         0/1         1/1
chromosome2  2500  .   C    T    50    PASS    .     GT      0/1         1/1         ./.
chromosome3  4000  .   A    G,T  70    PASS    .     GT      0/2         1/2         2/2
```

**Columnas principales:**

- **CHROM:** cromosoma o secuencia.
- **POS:** posición de la variante, contando desde 1.
- **REF:** alelo de referencia.
- **ALT:** alelo o alelos alternativos.
- **QUAL:** calidad de la variante.
- **FILTER:** resultado de los filtros; `PASS` indica que pasó los filtros aplicados.
- **INFO:** información adicional.
- **FORMAT:** campos incluidos para cada individuo; `GT` representa el genotipo.

#### Genotipos homocigotos y heterocigotos

En un organismo diploide, cada individuo tiene dos copias de cada cromosoma autosómico. En VCF, **0** representa el alelo de referencia y **1, 2…** los alelos alternativos, en el orden de la columna ALT.

Para **REF = A** y **ALT = G**:

| Genotipo VCF | Alelos | Interpretación |
|---|---|---|
| `0/0` | A/A | Homocigoto de referencia |
| `0/1` | A/G | Heterocigoto |
| `1/1` | G/G | Homocigoto alternativo |
| `./.` | Desconocidos | Genotipo faltante |

Para **REF = A** y **ALT = G,T**:

| Genotipo VCF | Alelos | Interpretación |
|---|---|---|
| `0/2` | A/T | Heterocigoto |
| `1/2` | G/T | Heterocigoto con dos alelos alternativos |
| `2/2` | T/T | Homocigoto para el segundo alelo alternativo |

El separador `/` indica que el genotipo no está faseado. El separador `|` indica que está faseado: se conoce la asignación de los alelos a los haplotipos.

#### Frecuencias alélicas y probabilidades de genotipos

Supongamos una población con dos alelos:

- Frecuencia del alelo **A**: p = 0,7.
- Frecuencia del alelo **G**: q = 0,3.
- Por tanto, **p + q = 1**.

Bajo equilibrio de Hardy–Weinberg, las probabilidades esperadas de los genotipos son:

| Genotipo | Cálculo | Probabilidad esperada |
|---|---|---|
| A/A | p² = 0,7 × 0,7 | 0,49 = 49 % |
| A/G | 2pq = 2 × 0,7 × 0,3 | 0,42 = 42 % |
| G/G | q² = 0,3 × 0,3 | 0,09 = 9 % |

Estas son probabilidades poblacionales esperadas bajo ese modelo, no probabilidades de que el genotipo asignado a un individuo sea correcto.

#### Probabilidades de genotipo en un VCF

Algunos programas incluyen el campo **GP**, que expresa las probabilidades estimadas de los genotipos para cada individuo.

Ejemplo para **REF = A** y **ALT = G**:

```text
FORMAT  Individuo1
GT:GP   0/1:0.02,0.95,0.03
```

En este sitio bialélico diploide, los valores de GP corresponden, en orden, a:

| Genotipo | Probabilidad estimada |
|---|---|
| `0/0` — A/A | 0,02 = 2 % |
| `0/1` — A/G | 0,95 = 95 % |
| `1/1` — G/G | 0,03 = 3 % |

El genotipo asignado es **A/G**, el de mayor probabilidad. El campo GP es opcional y depende del programa y del modelo utilizados.

### Esquema general

```text
Lecturas originales
 FASTQ R1 + FASTQ R2
          │
          ▼
Control de calidad y limpieza
          │
          ▼
 Alineamiento contra una
    referencia FASTA
          │
          ▼
   Alineamientos BAM
          │
          ▼
   Llamado de variantes
          │
          ▼
     Variantes VCF
          │
          ▼
 Filtrado y preparación
 de matrices de análisis
```

**Compresión:** las extensiones `.fasta.gz`, `.fq.gz` y `.vcf.gz` indican archivos comprimidos. La compresión no cambia el tipo de información que contienen.
## 2. Genomas de referencia, estructuras y preparación para análisis

![Estructura](esquema_cromosomas.svg)

NOTA: *Esquema didáctico con tamaños y posiciones simulados.
No corresponde a una especie real.*

- **FASTA:** contiene las secuencias de ADN.
- **GFF3/GTF:** describe las coordenadas y anotaciones de genes y exones.
- **VCF:** contiene las variantes genéticas y los genotipos.

# Preparación genoma de referencia para análisis de genómica de poblaciones

[Entramos a la base de datos de genomas de referencia de NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/)

- Ahí tendremos un buscador por nombres taxonómicos, género, familia and so on..

- Buscaremos el genoma de referencia de la especie *Conus crotchii*. Nos vamos a detalles (view details). Luego vamos a FTP y copiamos el link del archivo que tiene las secuencias a nivel cromosoma (*fna.gz)

cd 02_referencia

wget link_genoma_regerencia.fna.gz

- Tendremos un genoma comprimido, descomprimirlo

gunzip link_genoma_regerencia.fna.gz

- podríamos ver las estadísticas del genoma, con eso podríamos decidir que usar como referencia.

seqkit fx2tab -n -i -l genoma.fna > tamanos_secuencias.tsv

– podemos ver los cromosomas, cuantos son y su tamaño en numero de pares de base (pb)
– Para mas comodidad, podríamos renombre los cromosomas en números consecutivos, por ejemplo.

awk '/^>/ {$0=">chromosome" ++n} {print}' genoma.fna > genoma_renombrado.fna

seqkit fx2tab -n -i -l genoma_renombrado.fna > tamanos_secuencias_renombradas.tsv

– Nosotros para hacer 
