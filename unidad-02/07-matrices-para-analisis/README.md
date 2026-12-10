
## Objetivo

Convertir el VCF filtrado al formato de PLINK y preparar una matriz con menor desequilibrio de ligamiento para los ejercicios de PCA y ADMIXTURE.

Partimos del archivo generado en la práctica anterior:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 1. Crear la carpeta de matrices

```bash
mkdir -p 08_matrices
```

## 2. Preparar una copia con el cromosoma identificado como 14

Para facilitar la compatibilidad con PLINK y ADMIXTURE, utilizaremos el nombre numérico `14` en una copia de trabajo.

El VCF filtrado conserva el nombre original `Iricinus_Scaffold_14`.

Creamos una tabla de equivalencias:

```bash
printf 'Iricinus_Scaffold_14\t14\n' \
    > 08_matrices/equivalencia_cromosoma.txt
```

Cambiamos el nombre del cromosoma y asignamos identificadores a los SNPs:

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

Por ejemplo:

```text
14:1050:A:G
```

Representa un SNP del cromosoma 14, posición 1050, con REF = A y ALT = G.

Este cambio modifica las etiquetas, no las coordenadas ni los genotipos.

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

Esperamos conservar 107 individuos, porque los pasos anteriores filtraron genotipos y sitios, sin eliminar muestras.

## 5. Evaluar los datos faltantes

```bash
plink \
    --bfile 08_matrices/chr14 \
    --missing \
    --out 08_matrices/chr14_missing
```

Se generan:

```text
08_matrices/chr14_missing.imiss
08_matrices/chr14_missing.lmiss
```

| Archivo | Qué muestra |
|---|---|
| `.imiss` | Proporción de datos faltantes por individuo. |
| `.lmiss` | Proporción de datos faltantes por marcador. |

Podemos revisar las primeras filas:

```bash
head 08_matrices/chr14_missing.imiss
```

```bash
head 08_matrices/chr14_missing.lmiss
```

La columna `F_MISS` indica la proporción de genotipos faltantes.

Este paso genera informes; no elimina muestras ni variantes.

Si detectamos individuos con muchos datos faltantes, revisaremos su exclusión antes de continuar. Si eliminamos individuos, debemos volver a evaluar las frecuencias alélicas y los datos faltantes por sitio.

## 6. Reducir el desequilibrio de ligamiento: LD pruning

Los SNPs próximos pueden presentar genotipos correlacionados. El LD pruning selecciona un subconjunto menos redundante para los ejercicios de PCA y ADMIXTURE.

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

PLINK elimina SNPs de forma iterativa para reducir las asociaciones que superan ese umbral dentro de las ventanas.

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

## 7. Crear la matriz con los SNPs seleccionados

```bash
plink \
    --bfile 08_matrices/chr14 \
    --extract 08_matrices/chr14_LD.prune.in \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14_filtrado_LD
```

| Parámetro | Qué hace |
|---|---|
| `--bfile` | Lee los archivos `.bed`, `.bim` y `.fam` del prefijo indicado. |
| `--extract` | Conserva los SNPs incluidos en la lista `.prune.in`. |
| `--make-bed` | Genera la nueva matriz binaria. |
| `--out` | Define el prefijo de salida. |

## 8. Comprobar la matriz final

Número de individuos:

```bash
wc -l 08_matrices/chr14_filtrado_LD.fam
```

Número de SNPs después del pruning:

```bash
wc -l 08_matrices/chr14_filtrado_LD.bim
```

Para comparar, consultamos el número anterior al pruning:

```bash
wc -l 08_matrices/chr14.bim
```

El LD pruning reduce el número de SNPs; no elimina individuos.

## Archivos para PCA y ADMIXTURE

Utilizaremos:

```text
08_matrices/chr14_filtrado_LD.bed
08_matrices/chr14_filtrado_LD.bim
08_matrices/chr14_filtrado_LD.fam
```

Conservaremos también la matriz anterior al pruning.

Para las gráficas utilizaremos la tabla `metadata_chr14_107.txt`, con las columnas:

```text
Archivo	ID_muestra	Pais
```

La columna `Archivo` permitirá unir los resultados con los identificadores del VCF y de PLINK. Los IDs reales servirán para las etiquetas y el país para los colores y agrupaciones.

La metadata se unirá por identificador y se ordenará según cada resultado; no asumiremos que las filas mantienen siempre el mismo orden.

**Estos resultados corresponden únicamente al cromosoma 14.**

## Documentación

- [BCFtools](https://samtools.github.io/bcftools/bcftools.html)
- [PLINK: formatos de entrada](https://www.cog-genomics.org/plink/1.9/input)
- [PLINK: LD pruning](https://www.cog-genomics.org/plink/1.9/ld)
