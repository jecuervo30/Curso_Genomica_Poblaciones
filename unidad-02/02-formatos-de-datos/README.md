

# Formatos y características de los datos genómicos

## 1. Formatos de los datos genómicos

Los datos genómicos se almacenan en diferentes formatos según la información que contienen y la etapa del análisis.

### FASTA: secuencias de referencia

Contiene secuencias de ADN, ARN o proteínas. Cada secuencia comienza con una cabecera identificada por `>`, seguida de la secuencia. No incluye valores de calidad.

```text
>chromosome1
ATGCTAGCTAGCTACGATCG
```

Se utiliza para almacenar genomas de referencia, cromosomas, genes y otras secuencias.

### FASTQ: lecturas y sus calidades

Almacena las lecturas de secuenciación y la calidad de cada base. Cada registro ocupa cuatro líneas:

```text
@lectura_001
ATGCTAGCTA
+
IIIIIIIIII
```

1. Identificador de la lectura, precedido por `@`.
2. Secuencia de nucleótidos.
3. Separador `+`.
4. Caracteres que representan la calidad de cada base.

En datos pareados, los archivos **R1 y R2** contienen las lecturas obtenidas desde los dos extremos de los mismos fragmentos de ADN.

### ONT: lecturas largas de Oxford Nanopore

ONT es una tecnología de secuenciación, no un formato de archivo. Produce lecturas de longitudes variables que pueden abarcar miles de bases.

- **POD5:** almacena la señal eléctrica registrada durante la secuenciación.
- **FASTQ:** almacena las bases y sus calidades después del *basecalling*, que transforma la señal en una secuencia.

```text
Señal eléctrica          Interpretación             Lecturas
    POD5          ─────►  basecalling  ─────►         FASTQ
```

### VCF: variantes genéticas

Almacena variantes respecto a una referencia y puede incluir los genotipos de los individuos.

```text
#CHROM       POS   ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  Individuo1
chromosome1  1000  .   A    G    60    PASS    .     GT      0/1
```

En este ejemplo:

- La variante está en la posición **1000** de `chromosome1`.
- **REF = A:** base presente en la referencia.
- **ALT = G:** alelo alternativo.
- **GT = 0/1:** individuo diploide heterocigoto, con un alelo de referencia y uno alternativo.

### Esquema general

```text
LECTURAS DE SECUENCIACIÓN
│
├── Lecturas cortas pareadas: FASTQ R1 + FASTQ R2
│
└── Lecturas largas ONT: señal POD5 → basecalling → FASTQ
                         │
                         ▼
              Control de calidad y limpieza
                         │
                         ▼
                 Alineamiento contra
                una referencia FASTA
                         │
                         ▼
                 Alineamientos BAM
                         │
                         ▼
                  Llamado de variantes
                         │
                         ▼
                    Variantes VCF
```

**Compresión:** las extensiones `.fasta.gz`, `.fq.gz` o `.vcf.gz` indican archivos comprimidos. La compresión no cambia el tipo de información que contienen.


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
