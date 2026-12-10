## Objetivo

Aprender a evaluar y filtrar una matriz de variantes antes de estudiar la estructura poblacional mediante PCA y ADMIXTURE.

Trabajaremos con 107 individuos de *Ixodes ricinus* y variantes del cromosoma [`Iricinus_Scaffold_14`](https://www.dropbox.com/scl/fi/5fvnc63hozwzzxuo8dm9v/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz?rlkey=8n90v04pyzenfa0zmicr6jmsn&st=l4k7wuck&dl=0)

Utilizaremos estos archivos:

```text
06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
02_referencia/Iricinus_Scaffold_14_noRepeats_goodMappability.bed
```

El VCF tiene procesamiento previo. Lo utilizaremos como matriz inicial de la práctica y conservaremos el original.

La [BED](https://www.dropbox.com/scl/fi/dx17t9lcra2botcum2pso/Iricinus_Scaffold_14_noRepeats_goodMappability.bed?rlkey=pjvpo3i807e19c6ehz6i6hb8o&st=ztetpmkr&dl=0) contiene las regiones que queremos conservar: sin repeticiones y con buena mapeabilidad. Debe corresponder al mismo ensamblaje utilizado para generar el VCF.

## ¿Qué vamos a filtrar?

| Nivel | Qué evaluamos | Qué hacemos si no cumple |
|---|---|---|
| Genotipo | La profundidad de lectura de un individuo en una posición. | Convertimos ese genotipo en dato faltante. |
| Variante | El tipo de variante, la proporción de datos faltantes y la frecuencia alélica. | Eliminamos el sitio si no cumple los criterios. |
| Región genómica | Si la posición está incluida en la BED. | Excluimos las variantes situadas fuera de las regiones seleccionadas. |

## 1. Evaluar la matriz inicial

Ejecutamos todos los comandos desde la carpeta principal del proyecto.

### 1.1. Crear las carpetas de resultados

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

## 2. Conservar las regiones seleccionadas en la BED

```bash
bcftools view \
    -T 02_referencia/Iricinus_Scaffold_14_noRepeats_goodMappability.bed \
    -Oz \
    -o 07_variantes_filtradas/chr14_01_regiones.vcf.gz \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

| Parámetro | Qué hace |
|---|---|
| `-T` | Conserva las variantes cuya posición está dentro de los intervalos de la BED. |
| `-Oz` | Escribe un VCF comprimido con BGZF. |
| `-o` | Indica el archivo de salida. |

**La BED contiene regiones que conservaremos.**

## 3. Seleccionar SNPs bialélicos

```bash
bcftools view \
    -v snps \
    -m 2 \
    -M 2 \
    -Oz \
    -o 07_variantes_filtradas/chr14_02_snps.vcf.gz \
    07_variantes_filtradas/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

| Parámetro | Qué hace |
|---|---|
| `-v snps` | Conserva únicamente SNPs. |
| `-m 2` | Exige al menos dos alelos, contando REF. |
| `-M 2` | Permite como máximo dos alelos, contando REF. |

Conservamos posiciones con un alelo de referencia y un único alelo alternativo, ambos de una base.

## 4. Filtrar los genotipos por profundidad: 10–60×

La profundidad se evalúa para cada individuo en cada sitio, utilizando el campo `FORMAT/DP`.

```bash
vcftools \
    --gzvcf 07_variantes_filtradas/chr14_02_snps.vcf.gz \
    --minDP 10 \
    --maxDP 60 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_03_profundidad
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
07_variantes_filtradas/chr14_03_profundidad.recode.vcf
```

**Se enmascaran genotipos individuales; no se elimina automáticamente la variante completa.**

Los límites de 10–60× son los elegidos para esta práctica. Un mínimo de 10× puede eliminar muchos genotipos en muestras de baja cobertura.

## 5. Actualizar las anotaciones

Después de convertir genotipos en faltantes, recalculamos los recuentos y las frecuencias alélicas.

```bash
bcftools +fill-tags \
    07_variantes_filtradas/chr14_03_profundidad.recode.vcf \
    -Oz \
    -o 07_variantes_filtradas/chr14_04_anotaciones.vcf.gz \
    -- -t AC,AN,AF,MAF,F_MISSING
```

| Anotación | Qué representa |
|---|---|
| `AC` | Número de copias del alelo alternativo en los genotipos disponibles. |
| `AN` | Número total de copias de alelos disponibles. |
| `AF` | Frecuencia del alelo alternativo. |
| `MAF` | Frecuencia del alelo menos frecuente. |
| `F_MISSING` | Proporción de genotipos faltantes en el sitio. |

## 6. Excluir sitios con más del 10 % de datos faltantes

```bash
vcftools \
    --gzvcf 07_variantes_filtradas/chr14_04_anotaciones.vcf.gz \
    --max-missing 0.9 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_05_missing
```

`--max-missing 0.9` exige que al menos el **90 % de los individuos tenga un genotipo disponible** en cada sitio.

Con 107 individuos, se necesitan al menos **97 genotipos disponibles**.

Aplicamos este filtro después del filtro de profundidad porque los genotipos enmascarados ahora cuentan como faltantes.

Este comando filtra sitios; no elimina individuos con muchos datos faltantes.

## 7. Excluir variantes con MAF inferior a 0,05

```bash
vcftools \
    --vcf 07_variantes_filtradas/chr14_05_missing.recode.vcf \
    --maf 0.05 \
    --recode \
    --recode-INFO-all \
    --out 07_variantes_filtradas/chr14_06_maf
```

`--maf 0.05` conserva los sitios donde el alelo menos frecuente representa al menos el **5 % de las copias de alelos disponibles**.

Este filtro elimina variantes raras. Lo utilizaremos para preparar la matriz de esta práctica de PCA y ADMIXTURE; otros análisis pueden necesitar conservarlas.

## 8. Guardar e indexar el VCF filtrado

Actualizamos las anotaciones y comprimimos el resultado:

```bash
bcftools +fill-tags \
    07_variantes_filtradas/chr14_06_maf.recode.vcf \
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

## 9. Evaluar el resultado del filtrado

```bash
bcftools stats -s - \
    07_variantes_filtradas/chr14_filtrado.vcf.gz \
    > 07_variantes_filtradas/informes/estadisticas_filtradas.txt
```

Mostramos el resumen:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_filtradas.txt
```

Comparamos con el resumen inicial:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

Si no quedan variantes, debemos revisar el efecto de cada filtro antes de continuar.

## 10. ¿Cuándo aplicamos Hardy–Weinberg?

El filtro propuesto es:

```text
--hwe 0.001
```

Excluye los sitios con un valor p inferior a 0,001 en la prueba de equilibrio de Hardy–Weinberg.

**No lo aplicaremos conjuntamente a los 107 individuos de distintos países.** La mezcla de poblaciones con frecuencias alélicas diferentes puede producir desviaciones del equilibrio: efecto Wahlund.

Primero realizaremos un PCA exploratorio después de los filtros anteriores y del LD pruning. Posteriormente evaluaremos Hardy–Weinberg dentro de poblaciones justificadas por el muestreo y la estructura observada.

El país de origen no equivale necesariamente a una población panmíctica.

Conservaremos el conjunto sin filtro HWE para comparar los resultados.

## Archivo de salida

El archivo que utilizaremos para preparar las matrices es:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Continuamos en [07. Matrices para análisis](../07-matrices-para-analisis/README.md).

## Documentación

- [BCFtools](https://samtools.github.io/bcftools/bcftools.html)
- [VCFtools](https://vcftools.github.io/man_latest.html)
