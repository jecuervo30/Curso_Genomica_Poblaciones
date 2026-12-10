# 06. Filtrado de variantes

## Objetivo

Aprender a evaluar y filtrar una matriz de variantes antes de estudiar la estructura poblacional mediante PCA y ADMIXTURE.

Trabajaremos con 107 individuos de *Ixodes ricinus* y variantes del cromosoma `Iricinus_Scaffold_14`.

[Descargar el VCF de la práctica](https://www.dropbox.com/scl/fi/5fvnc63hozwzzxuo8dm9v/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz?rlkey=8n90v04pyzenfa0zmicr6jmsn&st=l4k7wuck&dl=1).

Guardamos el archivo descargado en:

```text
06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

El VCF tiene procesamiento previo. Lo utilizaremos como matriz inicial y conservaremos el original.

En esta práctica no repetiremos la selección de regiones mediante la BED.

## Organización de los archivos

```text
06_variantes/
└── Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz

07_variantes_filtradas/
└── informes/
```

Todos los comandos se ejecutan desde la carpeta principal del proyecto, donde se encuentran `06_variantes` y `07_variantes_filtradas`.

## ¿Qué vamos a filtrar?

| Nivel | Qué evaluamos | Qué hacemos si no cumple |
|---|---|---|
| Genotipo | La profundidad de lectura de un individuo en una posición. | Convertimos ese genotipo en dato faltante. |
| Variante | El tipo de variante, la proporción de datos faltantes y la frecuencia alélica. | Eliminamos el sitio si no cumple los criterios. |

## 1. Evaluar la matriz inicial

### 1.1. Crear la carpeta de resultados e informes

```bash
mkdir -p 07_variantes_filtradas/informes
```

### 1.2. Revisar el procesamiento registrado en la cabecera

```bash
bcftools view -h \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    | grep -Ei 'command|source|version' \
    > 07_variantes_filtradas/informes/procesamiento_previo.txt
```

Mostramos el resultado:

```bash
cat 07_variantes_filtradas/informes/procesamiento_previo.txt
```

La cabecera puede registrar programas y comandos anteriores, aunque no necesariamente contiene todo el historial del archivo.

### 1.3. Guardar los nombres de las muestras

```bash
bcftools query -l \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > 07_variantes_filtradas/informes/muestras_iniciales.txt
```

Contamos las muestras:

```bash
wc -l 07_variantes_filtradas/informes/muestras_iniciales.txt
```

Esperamos encontrar **107 muestras**.

### 1.4. Obtener estadísticas iniciales

```bash
bcftools stats -s - \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

| Elemento | Qué hace |
|---|---|
| `bcftools stats` | Genera estadísticas del archivo de variantes. |
| `-s -` | Incluye estadísticas por muestra para todas las muestras. |
| `>` | Guarda el informe en un archivo de texto. |

Mostramos el resumen general:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

Guardaremos estas cifras para compararlas con los resultados posteriores al filtrado.

## 2. Seleccionar SNPs bialélicos

Un SNP bialélico presenta dos alelos en una posición, por ejemplo A y G.

En individuos diploides podemos encontrar tres genotipos:

| Genotipo | Copias de G |
|---|---:|
| A/A | 0 |
| A/G | 1 |
| G/G | 2 |

Seleccionaremos estos marcadores para preparar una matriz compatible con el flujo de trabajo de PLINK y ADMIXTURE.

```bash
bcftools view \
    -v snps \
    -m 2 \
    -M 2 \
    -Oz \
    -o 07_variantes_filtradas/chr14_01_snps.vcf.gz \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

| Parámetro | Qué hace |
|---|---|
| `-v snps` | Conserva únicamente SNPs. |
| `-m 2` | Exige al menos dos alelos, contando REF. |
| `-M 2` | Permite como máximo dos alelos, contando REF. |
| `-Oz` | Escribe un VCF comprimido con BGZF. |
| `-o` | Indica el archivo de salida. |

Conservamos posiciones con un alelo de referencia y un único alelo alternativo, ambos de una base.

## 3. Filtrar los genotipos por profundidad: 10–60×

La profundidad se evalúa para cada individuo en cada sitio, utilizando el campo `FORMAT/DP`.

```bash
vcftools \
    --gzvcf 07_variantes_filtradas/chr14_01_snps.vcf.gz \
    --minDP 10 \
    --maxDP 60 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_02_profundidad
```

| Parámetro | Qué hace |
|---|---|
| `--minDP 10` | Convierte en faltantes los genotipos con profundidad inferior a 10. |
| `--maxDP 60` | Convierte en faltantes los genotipos con profundidad superior a 60. |
| `--recode` | Genera un nuevo VCF. |
| `--recode-INFO-all` | Conserva las anotaciones INFO, que actualizaremos en el siguiente paso. |
| `--out` | Define el prefijo de salida. |

El archivo generado es:

```text
07_variantes_filtradas/chr14_02_profundidad.recode.vcf
```

Por ejemplo:

| Genotipo original | Profundidad | Resultado |
|---|---:|---|
| `0/1` | 5 | `./.` |
| `0/1` | 20 | `0/1` |
| `1/1` | 80 | `./.` |

**Se enmascaran genotipos individuales; no se elimina automáticamente la variante completa.**

Los límites de 10–60× son los elegidos para esta práctica. Un mínimo de 10× puede eliminar muchos genotipos en muestras de baja cobertura.

Este filtro evalúa profundidad; no añade un umbral de calidad de genotipo `GQ`.

## 4. Actualizar las anotaciones

Después de convertir genotipos en faltantes, recalculamos los recuentos y las frecuencias alélicas.

```bash
bcftools +fill-tags \
    07_variantes_filtradas/chr14_02_profundidad.recode.vcf \
    -Oz \
    -o 07_variantes_filtradas/chr14_03_anotaciones.vcf.gz \
    -- -t AC,AN,AF,MAF,F_MISSING
```

| Anotación | Qué representa |
|---|---|
| `AC` | Número de copias del alelo alternativo en los genotipos disponibles. |
| `AN` | Número total de copias de alelos disponibles. |
| `AF` | Frecuencia del alelo alternativo. |
| `MAF` | Frecuencia del alelo menos frecuente. |
| `F_MISSING` | Proporción de genotipos faltantes en el sitio. |

## 5. Excluir sitios con más del 10 % de datos faltantes

```bash
vcftools \
    --gzvcf 07_variantes_filtradas/chr14_03_anotaciones.vcf.gz \
    --max-missing 0.9 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_04_missing
```

`--max-missing 0.9` exige que al menos el **90 % de los individuos tenga un genotipo disponible** en cada sitio.

Con 107 individuos:

| Genotipos disponibles | Datos disponibles | Resultado |
|---|---:|---|
| 107 | 100 % | Se conserva el sitio. |
| 97 | 90,65 % | Se conserva el sitio. |
| 96 | 89,72 % | Se elimina el sitio. |

Aplicamos este filtro después del filtro de profundidad porque los genotipos enmascarados ahora cuentan como faltantes.

**Este comando filtra sitios; no elimina individuos con muchos datos faltantes.**

## 6. Excluir variantes con MAF inferior a 0,05

```bash
vcftools \
    --vcf 07_variantes_filtradas/chr14_04_missing.recode.vcf \
    --maf 0.05 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_05_maf
```

`--maf 0.05` conserva los sitios donde el alelo menos frecuente representa al menos el **5 % de las copias de alelos disponibles**.

Por ejemplo:

| Frecuencia de A | Frecuencia de G | MAF | Resultado |
|---:|---:|---:|---|
| 0,50 | 0,50 | 0,50 | Se conserva. |
| 0,90 | 0,10 | 0,10 | Se conserva. |
| 0,98 | 0,02 | 0,02 | Se elimina. |

Este filtro elimina variantes raras. Lo utilizaremos para preparar la matriz de esta práctica de PCA y ADMIXTURE; otros análisis pueden necesitar conservarlas.

## 7. Guardar e indexar el VCF filtrado

Actualizamos las anotaciones y comprimimos el resultado:

```bash
bcftools +fill-tags \
    07_variantes_filtradas/chr14_05_maf.recode.vcf \
    -Oz \
    -o 07_variantes_filtradas/chr14_filtrado.vcf.gz \
    -- -t AC,AN,AF,MAF,F_MISSING
```

Creamos el índice:

```bash
bcftools index \
    07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Contamos los sitios conservados:

```bash
bcftools index -n \
    07_variantes_filtradas/chr14_filtrado.vcf.gz
```

## 8. Evaluar el resultado del filtrado

```bash
bcftools stats -s - \
    07_variantes_filtradas/chr14_filtrado.vcf.gz \
    > 07_variantes_filtradas/informes/estadisticas_filtradas.txt
```

Mostramos el resumen final:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_filtradas.txt
```

Consultamos el resumen inicial:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

Comparamos cuántas variantes había al inicio y cuántas permanecen después del filtrado.

Si no quedan variantes, debemos revisar el efecto de los filtros antes de continuar.

## 9. ¿Cuándo aplicamos Hardy–Weinberg?

El filtro propuesto es:

```text
--hwe 0.001
```

Excluye los sitios con un valor p inferior a 0,001 en la prueba de equilibrio de Hardy–Weinberg.

**No lo aplicaremos conjuntamente a los 107 individuos de distintos países.** La mezcla de poblaciones con frecuencias alélicas diferentes puede producir desviaciones del equilibrio: efecto Wahlund.

Primero realizaremos un PCA exploratorio después de los filtros anteriores y del LD pruning. Posteriormente evaluaremos Hardy–Weinberg dentro de poblaciones justificadas por el muestreo y la estructura observada.

El país de origen no equivale necesariamente a una población panmíctica.

Conservaremos el conjunto sin filtro HWE para comparar los resultados.

## Resumen del procedimiento

```text
VCF inicial
    ↓
Selección de SNPs bialélicos
    ↓
Genotipos con profundidad entre 10 y 60×
    ↓
Actualización de anotaciones
    ↓
Sitios con al menos un 90 % de genotipos disponibles
    ↓
MAF ≥ 0,05
    ↓
VCF filtrado
```

## Archivo de salida

El archivo que utilizaremos en la siguiente práctica es:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

El nombre de este archivo se mantiene para que coincida con los comandos de la siguiente sección.

Continuamos en [07. Matrices para análisis](../07-matrices-para-analisis/README.md).

## Documentación

- [BCFtools](https://samtools.github.io/bcftools/bcftools.html)
- [VCFtools](https://vcftools.github.io/man_latest.html)
