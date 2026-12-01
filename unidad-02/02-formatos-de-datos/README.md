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

FASTA se utiliza para almacenar genomas de referencia, cromosomas, genes y otras secuencias.

### FASTQ: lecturas y sus calidades

Almacena las lecturas de secuenciación y la calidad de cada base. Cada registro ocupa cuatro líneas:

```text
@lectura_001
ATGCTAGCTA
+
IIIIIIIIII
```

1. **Identificador:** comienza con `@`.
2. **Secuencia:** nucleótidos de la lectura.
3. **Separador:** símbolo `+`.
4. **Calidades:** un carácter por cada base de la secuencia.

Los caracteres de la cuarta línea codifican valores de calidad Phred: cuanto mayor es el valor, mayor es la confianza en la identificación de la base.

En secuenciación pareada, los archivos **R1 y R2** contienen las lecturas obtenidas desde los dos extremos de los mismos fragmentos de ADN.

```text
Fragmento de ADN
┌────────────────────────────────────┐
│                                    │
└────────────────────────────────────┘
 R1 ───────►              ◄─────── R2
```

### VCF: variantes genéticas y genotipos

Almacena las posiciones de las variantes, los alelos y los genotipos de los individuos respecto a un genoma de referencia.

El siguiente extracto simplificado muestra algunas de sus columnas:

```text
#CHROM       POS   ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  Individuo1  Individuo2  Individuo3
chromosome1  1000  .   A    G    60    PASS    .     GT      0/0         0/1         1/1
chromosome2  2500  .   C    T    50    PASS    .     GT      0/1         1/1         ./.
chromosome3  4000  .   A    G,T  70    PASS    .     GT      0/2         1/2         2/2
```

**Columnas principales:**

| Columna | Información |
|---|---|
| CHROM | Cromosoma o secuencia |
| POS | Posición de la variante, contando desde 1 |
| ID | Identificador de la variante; `.` indica que no se proporciona |
| REF | Alelo de referencia |
| ALT | Alelo o alelos alternativos |
| QUAL | Calidad de la variante |
| FILTER | Resultado de los filtros; `PASS` indica que pasó los filtros aplicados |
| INFO | Información adicional |
| FORMAT | Campos incluidos para cada individuo; `GT` representa el genotipo |

#### Genotipos homocigotos y heterocigotos

En un organismo diploide, un individuo tiene dos copias de cada cromosoma autosómico y, por tanto, dos alelos en cada posición.

- **Homocigoto:** tiene dos alelos iguales.
- **Heterocigoto:** tiene dos alelos diferentes.

En VCF, **0** representa el alelo de referencia y **1, 2…** los alelos alternativos, en el orden de la columna ALT.

Para **REF = A** y **ALT = G**:

| Genotipo VCF | Alelos | Interpretación |
|---|---|---|
| `0/0` | A/A | Homocigoto de referencia |
| `0/1` | A/G | Heterocigoto |
| `1/1` | G/G | Homocigoto alternativo |
| `./.` | Desconocidos | Genotipo faltante |

Si hay dos alelos alternativos, por ejemplo **REF = A** y **ALT = G,T**:

| Genotipo VCF | Alelos | Interpretación |
|---|---|---|
| `0/2` | A/T | Heterocigoto |
| `1/2` | G/T | Heterocigoto con dos alelos alternativos |
| `2/2` | T/T | Homocigoto para el segundo alelo alternativo |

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
