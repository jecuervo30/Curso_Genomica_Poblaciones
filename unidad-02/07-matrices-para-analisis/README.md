# 07. Matrices para análisis

## Objetivo

Convertir el VCF filtrado al formato de PLINK, reducir el desequilibrio de ligamiento y preparar dos matrices para comparar los análisis con y sin filtro de Hardy–Weinberg.

Partimos del archivo generado en la práctica anterior:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Este archivo ya contiene los filtros de profundidad, datos faltantes y frecuencia alélica aplicados en la práctica anterior.

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 1. Crear la carpeta de matrices

```bash
mkdir -p 08_matrices
```

Guardaremos aquí las matrices de genotipos y sus informes.

## 2. Preparar una copia con el cromosoma identificado como 14

Para facilitar la compatibilidad con PLINK y ADMIXTURE, utilizaremos el nombre numérico `14` en una copia de trabajo.

El VCF filtrado conserva el nombre original `Iricinus_Scaffold_14`.

### Crear una tabla de equivalencias

```bash
printf 'Iricinus_Scaffold_14\t14\n' \
    > 08_matrices/equivalencia_cromosoma.txt
```

La tabla relaciona el nombre original con el nuevo:

```text
Iricinus_Scaffold_14    14
```

### Cambiar el nombre del cromosoma y asignar IDs a los SNPs

```bash
bcftools annotate \
    --rename-chrs 08_matrices/equivalencia_cromosoma.txt \
    --set-id '%CHROM:%POS:%REF:%FIRST_ALT' \
    -Oz \
    -o 08_matrices/chr14_para_plink.vcf.gz \
    07_variantes_filtradas/chr14_filtrado.vcf.gz
```

| Parámetro | Qué hace |
|---|---|
| `--rename-chrs` | Cambia el nombre del cromosoma según la tabla de equivalencias. |
| `--set-id` | Asigna un identificador que incluye cromosoma, posición y alelos. |
| `-Oz` | Genera un VCF comprimido con BGZF. |
| `-o` | Indica el archivo de salida. |

Por ejemplo, un identificador puede ser:

```text
14:1050:A:G
```

Representa un SNP del cromosoma 14, posición 1050, con REF = A y ALT = G.

Estos cambios modifican las etiquetas, no las coordenadas ni los genotipos. Los identificadores de las muestras se mantienen.

## 3. Convertir el VCF a formato PLINK

Utilizaremos PLINK v1.9:

```bash
plink \
    --vcf 08_matrices/chr14_para_plink.vcf.gz \
    --double-id \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14
```

| Parámetro | Qué hace |
|---|---|
| `--vcf` | Lee el VCF. |
| `--double-id` | Utiliza el identificador de cada muestra como FID e IID. |
| `--keep-allele-order` | Conserva el orden de los alelos durante la conversión. |
| `--make-bed` | Genera los archivos binarios de PLINK. |
| `--out` | Define el prefijo de salida. |

Se generan:

```text
08_matrices/chr14.bed
08_matrices/chr14.bim
08_matrices/chr14.fam
```

| Archivo | Contenido |
|---|---|
| `.bed` | Matriz binaria de genotipos. |
| `.bim` | Información de los marcadores: cromosoma, identificador, posición y alelos. |
| `.fam` | Información e identificadores de los individuos. |

Los tres archivos forman un conjunto y deben mantenerse juntos.

**El `.bed` de PLINK y la BED de intervalos genómicos son formatos diferentes**, aunque comparten la extensión.

## 4. Revisar el número de individuos y marcadores

Número de individuos:

```bash
wc -l 08_matrices/chr14.fam
```

Número de marcadores:

```bash
wc -l 08_matrices/chr14.bim
```

Esperamos conservar **107 individuos**, porque los pasos anteriores filtraron genotipos y sitios, sin eliminar muestras.

Cada fila del archivo `.fam` corresponde a un individuo y cada fila del `.bim` corresponde a un marcador.

## 5. Evaluar los datos faltantes

```bash
plink \
    --bfile 08_matrices/chr14 \
    --missing \
    --out 08_matrices/chr14_missing
```

| Parámetro | Qué hace |
|---|---|
| `--bfile` | Lee los archivos `.bed`, `.bim` y `.fam` del prefijo indicado. |
| `--missing` | Calcula los datos faltantes por individuo y por marcador. |
| `--out` | Define el prefijo de los informes. |

Se generan:

```text
08_matrices/chr14_missing.imiss
08_matrices/chr14_missing.lmiss
```

| Archivo | Qué muestra |
|---|---|
| `.imiss` | Proporción de datos faltantes por individuo. |
| `.lmiss` | Proporción de datos faltantes por marcador. |

Revisamos las primeras filas:

```bash
head 08_matrices/chr14_missing.imiss
```

```bash
head 08_matrices/chr14_missing.lmiss
```

La columna `F_MISS` indica la proporción de genotipos faltantes.

Por ejemplo:

| F_MISS | Interpretación |
|---:|---|
| 0,01 | 1 % de genotipos faltantes. |
| 0,10 | 10 % de genotipos faltantes. |
| 0,30 | 30 % de genotipos faltantes. |

Este paso genera informes; no elimina muestras ni variantes.

El filtro por datos faltantes de la práctica anterior se aplicó a los sitios. Eso no garantiza que todos los individuos tengan una proporción baja de datos faltantes.

Si decidimos excluir individuos, debemos volver a evaluar las frecuencias alélicas y los datos faltantes por sitio antes de continuar.

## 6. Reducir el desequilibrio de ligamiento: LD pruning

Los SNPs pueden presentar genotipos correlacionados. Si incluimos muchos marcadores que aportan información similar, algunas regiones pueden tener un peso excesivo en los análisis.

El LD pruning selecciona un subconjunto de SNPs menos redundante.

```bash
plink \
    --bfile 08_matrices/chr14 \
    --indep-pairwise 50 10 0.1 \
    --out 08_matrices/chr14_LD
```

| Valor | Qué significa |
|---|---|
| `50` | Ventana de 50 SNPs. |
| `10` | Desplazamiento de 10 SNPs entre ventanas. |
| `0.1` | Umbral de correlación entre genotipos, expresado como r². |

PLINK evalúa las asociaciones dentro de las ventanas y elimina SNPs de forma iterativa cuando se supera el umbral.

**La ventana está expresada en número de SNPs, no en pares de bases.**

Se generan:

```text
08_matrices/chr14_LD.prune.in
08_matrices/chr14_LD.prune.out
```

| Archivo | Contenido |
|---|---|
| `.prune.in` | Identificadores de los SNPs seleccionados para conservar. |
| `.prune.out` | Identificadores de los SNPs excluidos durante el pruning. |

Este comando genera las listas; todavía no crea la matriz reducida.

El pruning reduce las asociaciones evaluadas dentro de esas ventanas. No garantiza que todos los marcadores del conjunto sean completamente independientes.

## 7. Crear la matriz sin filtro Hardy–Weinberg

Conservamos los SNPs seleccionados por el LD pruning:

```bash
plink \
    --bfile 08_matrices/chr14 \
    --extract 08_matrices/chr14_LD.prune.in \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14_sinHWE_LD
```

| Parámetro | Qué hace |
|---|---|
| `--bfile` | Lee la matriz anterior al pruning. |
| `--extract` | Conserva los SNPs incluidos en `.prune.in`. |
| `--keep-allele-order` | Conserva el orden de los alelos. |
| `--make-bed` | Genera la nueva matriz binaria. |
| `--out` | Define el prefijo de salida. |

Se generan:

```text
08_matrices/chr14_sinHWE_LD.bed
08_matrices/chr14_sinHWE_LD.bim
08_matrices/chr14_sinHWE_LD.fam
```

Esta matriz contiene los filtros anteriores y el LD pruning, pero no tiene filtro Hardy–Weinberg.

## 8. Crear una segunda matriz con filtro Hardy–Weinberg

### ¿Qué evalúa este filtro?

La prueba de Hardy–Weinberg compara los recuentos de genotipos observados con los esperados bajo el modelo de equilibrio.

Una desviación puede relacionarse con errores de genotipado, pero también con procesos biológicos o con la mezcla de poblaciones.

Por eso, un valor p bajo no demuestra por sí solo que un SNP esté mal genotipado.

### ¿Qué haremos en esta práctica?

Prepararemos una segunda matriz aplicando:

```text
--hwe 0.001
```

Este filtro elimina los sitios con un valor p inferior a 0,001.

**Lo aplicaremos a los 107 individuos juntos como ejercicio de sensibilidad**, para observar qué cambia en los análisis.

Esta aplicación conjunta puede eliminar sitios asociados a la estructura poblacional por el efecto Wahlund. No sustituye una evaluación de HWE dentro de poblaciones apropiadas.

### Aplicar el filtro

Partimos de la matriz sin HWE y con LD reducido:

```bash
plink \
    --bfile 08_matrices/chr14_sinHWE_LD \
    --hwe 0.001 \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14_conHWE_LD
```

Se generan:

```text
08_matrices/chr14_conHWE_LD.bed
08_matrices/chr14_conHWE_LD.bim
08_matrices/chr14_conHWE_LD.fam
```

En este comando no estamos separando las muestras por país: PLINK evalúa conjuntamente los individuos de la matriz.

### ¿Por qué partimos del mismo conjunto con LD reducido?

Queremos comparar el efecto de excluir SNPs por HWE sin introducir, además, diferencias causadas por dos selecciones independientes de LD pruning.

Por eso:

```text
Matriz filtrada
       ↓
Un único LD pruning
       ↓
Matriz sin HWE
       ↓
Excluir SNPs con p de HWE < 0,001
       ↓
Matriz con HWE
```

La matriz con HWE contiene un subconjunto de los SNPs presentes en la matriz sin HWE.

## 9. Comprobar las matrices finales

### Número de individuos

Sin HWE:

```bash
wc -l 08_matrices/chr14_sinHWE_LD.fam
```

Con HWE:

```bash
wc -l 08_matrices/chr14_conHWE_LD.fam
```

Ambas matrices deben conservar los mismos **107 individuos**.

Comprobamos también sus identificadores y orden:

```bash
cmp \
    08_matrices/chr14_sinHWE_LD.fam \
    08_matrices/chr14_conHWE_LD.fam
```

Si los archivos son idénticos, `cmp` termina sin mostrar diferencias.

### Número de SNPs

Antes del LD pruning:

```bash
wc -l 08_matrices/chr14.bim
```

Después del pruning y sin HWE:

```bash
wc -l 08_matrices/chr14_sinHWE_LD.bim
```

Después del pruning y con HWE:

```bash
wc -l 08_matrices/chr14_conHWE_LD.bim
```

El conjunto con HWE debe tener un número de SNPs igual o inferior al conjunto sin HWE.

Estos filtros eliminan marcadores; no eliminan individuos.

Si no quedan SNPs en alguna matriz, debemos revisar los resultados antes de continuar.

## Archivos para PCA y ADMIXTURE

### Matriz sin HWE

```text
08_matrices/chr14_sinHWE_LD.bed
08_matrices/chr14_sinHWE_LD.bim
08_matrices/chr14_sinHWE_LD.fam
```

### Matriz con HWE

```text
08_matrices/chr14_conHWE_LD.bed
08_matrices/chr14_conHWE_LD.bim
08_matrices/chr14_conHWE_LD.fam
```

Conservaremos también la matriz anterior al pruning.

## Metadata para las gráficas

Guardamos la tabla de correspondencias en:

```text
08_matrices/metadata_chr14_107.txt
```

Contiene tres columnas separadas por tabulaciones:

```text
Archivo	ID_muestra	Pais
```

| Columna | Uso |
|---|---|
| `Archivo` | Unir la metadata con los identificadores originales de las muestras en PLINK. |
| `ID_muestra` | Mostrar el identificador real de la muestra. |
| `Pais` | Colorear y agrupar las muestras en las gráficas. |

La metadata se unirá por identificador y se ordenará según cada resultado. No asumiremos que sus filas tienen el mismo orden que los archivos de análisis.

## Siguiente práctica

En el punto 8 calcularemos y graficaremos:

- PCA sin HWE y con HWE.
- ADMIXTURE sin HWE y con HWE.

Compararemos el número de SNPs conservados y los patrones de estructura obtenidos.

**Una menor separación entre grupos después de aplicar HWE no demuestra que el resultado sea mejor:** el filtro puede haber eliminado información asociada a las diferencias entre poblaciones.

Los análisis corresponden únicamente al cromosoma 14.

## Documentación

- [BCFtools](https://samtools.github.io/bcftools/bcftools.html)
- [PLINK: formatos de entrada](https://www.cog-genomics.org/plink/1.9/input)
- [PLINK: datos faltantes](https://www.cog-genomics.org/plink/1.9/basic_stats#missing)
- [PLINK: LD pruning](https://www.cog-genomics.org/plink/1.9/ld)
- [PLINK: filtro Hardy–Weinberg](https://www.cog-genomics.org/plink/1.9/filter#hwe)
