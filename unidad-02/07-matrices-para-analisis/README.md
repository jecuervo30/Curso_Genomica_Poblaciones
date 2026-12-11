# Preparación de matrices y PCA con y sin Hardy–Weinberg

## Objetivo

Comparar cómo cambia el PCA al aplicar el filtro de Hardy–Weinberg `--hwe 0.001`.

Partimos del VCF filtrado:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Ejecutamos todos los comandos desde la carpeta principal del proyecto.

**En este ejercicio aplicaremos HWE a los 107 individuos juntos como prueba de sensibilidad.** Al mezclar poblaciones, este filtro puede eliminar sitios asociados a la estructura poblacional. El resultado con HWE no debe interpretarse automáticamente como un conjunto de mayor calidad.

## 1. Crear las carpetas

```bash
mkdir -p 08_matrices 09_PCA
```

## 2. Preparar el VCF para PLINK

### 2.1. Crear la equivalencia del nombre del cromosoma

Utilizaremos el nombre numérico `14` en una copia de trabajo:

```bash
printf 'Iricinus_Scaffold_14\t14\n' \
    > 08_matrices/equivalencia_cromosoma.txt
```

### 2.2. Cambiar el nombre del cromosoma y asignar IDs a los SNPs

```bash
bcftools annotate \
    --rename-chrs 08_matrices/equivalencia_cromosoma.txt \
    --set-id '%CHROM:%POS:%REF:%FIRST_ALT' \
    -Oz \
    -o 08_matrices/chr14_para_plink.vcf.gz \
    07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Los SNPs tendrán identificadores como:

```text
14:1050:A:G
```

El VCF original conserva sus nombres y coordenadas.

## 3. Convertir a formato PLINK

Utilizamos PLINK v1.9:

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
| `--vcf` | Lee el archivo VCF. |
| `--double-id` | Utiliza el identificador de la muestra como FID e IID. |
| `--keep-allele-order` | Conserva el orden de los alelos durante la conversión. |
| `--make-bed` | Genera la matriz binaria de PLINK. |
| `--out` | Define el prefijo de salida. |

Se generan:

```text
08_matrices/chr14.bed
08_matrices/chr14.bim
08_matrices/chr14.fam
```

El archivo `.bed` de PLINK contiene genotipos binarios. Es diferente de una BED de intervalos genómicos.

Comprobamos el número de individuos y SNPs:

```bash
wc -l 08_matrices/chr14.fam
```

```bash
wc -l 08_matrices/chr14.bim
```

## 4. Reducir el desequilibrio de ligamiento

Seleccionamos un subconjunto de SNPs menos correlacionados:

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
| `0.1` | Umbral de correlación entre genotipos, r². |

La lista de SNPs seleccionados queda en:

```text
08_matrices/chr14_LD.prune.in
```

## 5. Crear la matriz sin filtro HWE

Conservamos los SNPs seleccionados por el pruning:

```bash
plink \
    --bfile 08_matrices/chr14 \
    --extract 08_matrices/chr14_LD.prune.in \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14_sinHWE_LD
```

Esta matriz ya tiene los filtros de profundidad, datos faltantes, MAF y LD, pero no tiene filtro HWE.

## 6. Crear la matriz con filtro HWE

Partimos de la misma matriz con LD reducido:

```bash
plink \
    --bfile 08_matrices/chr14_sinHWE_LD \
    --hwe 0.001 \
    --keep-allele-order \
    --make-bed \
    --out 08_matrices/chr14_conHWE_LD
```

`--hwe 0.001` excluye los SNPs con un valor p inferior a 0,001 en la prueba de equilibrio de Hardy–Weinberg.

Este comando evalúa conjuntamente a los individuos incluidos en la matriz; no separa las muestras por país.

**La matriz con HWE será un subconjunto de los SNPs de la matriz sin HWE.**

### Comparar el número de SNPs

Sin HWE:

```bash
wc -l 08_matrices/chr14_sinHWE_LD.bim
```

Con HWE:

```bash
wc -l 08_matrices/chr14_conHWE_LD.bim
```

### Comprobar el número de individuos

```bash
wc -l 08_matrices/chr14_sinHWE_LD.fam
```

```bash
wc -l 08_matrices/chr14_conHWE_LD.fam
```

Ambas matrices deben conservar los mismos 107 individuos. El filtro HWE elimina sitios, no individuos.

## 7. Calcular el PCA sin HWE

```bash
plink \
    --bfile 08_matrices/chr14_sinHWE_LD \
    --pca 10 \
    --threads 4 \
    --out 09_PCA/chr14_sinHWE
```

## 8. Calcular el PCA con HWE

```bash
plink \
    --bfile 08_matrices/chr14_conHWE_LD \
    --pca 10 \
    --threads 4 \
    --out 09_PCA/chr14_conHWE
```

| Parámetro | Qué hace |
|---|---|
| `--bfile` | Lee la matriz binaria de PLINK. |
| `--pca 10` | Calcula los primeros 10 componentes principales. |
| `--threads 4` | Permite utilizar hasta cuatro hilos. |
| `--out` | Define el prefijo de salida. |

## 9. Archivos para las gráficas

| Análisis | Coordenadas de los individuos | Valores propios |
|---|---|---|
| Sin HWE | `09_PCA/chr14_sinHWE.eigenvec` | `09_PCA/chr14_sinHWE.eigenval` |
| Con HWE | `09_PCA/chr14_conHWE.eigenvec` | `09_PCA/chr14_conHWE.eigenval` |

Para colorear por país utilizaremos:

```text
08_matrices/metadata_chr14_107.txt
```

La metadata se unirá por el identificador `Archivo`, sin asumir que sus filas tienen el mismo orden que los resultados.

## 10. ¿Qué compararemos?

- Cuántos SNPs elimina el filtro HWE.
- Si cambia la agrupación de los individuos.
- Si cambia la separación entre muestras de diferentes países.
- Si se mantienen los individuos alejados del resto.

El signo de un componente puede invertirse entre PCA: una gráfica reflejada no implica por sí sola un cambio biológico.

Una menor separación después de aplicar HWE puede indicar que hemos eliminado marcadores asociados a diferencias entre poblaciones. No demuestra que el PCA filtrado sea mejor.

Para utilizar HWE como criterio de control de calidad, debemos evaluarlo dentro de poblaciones apropiadas y considerar su tamaño muestral.

## Documentación

- [PLINK: filtro Hardy–Weinberg](https://www.cog-genomics.org/plink/1.9/filter#hwe)
- [PLINK: LD pruning](https://www.cog-genomics.org/plink/1.9/ld)
- [PLINK: PCA](https://www.cog-genomics.org/plink/1.9/strat#pca)
