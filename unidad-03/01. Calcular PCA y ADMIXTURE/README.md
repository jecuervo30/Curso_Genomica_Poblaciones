

# 01. Calcular PCA y ADMIXTURE

## Objetivo

Calcular PCA y ADMIXTURE con las matrices preparadas en la Unidad 2, comparando los resultados con y sin filtro Hardy–Weinberg.

## Archivos de partida

Necesitamos los tres archivos de cada matriz:

```text
08_matrices/chr14_sinHWE_LD.bed
08_matrices/chr14_sinHWE_LD.bim
08_matrices/chr14_sinHWE_LD.fam

08_matrices/chr14_conHWE_LD.bed
08_matrices/chr14_conHWE_LD.bim
08_matrices/chr14_conHWE_LD.fam
```

Las matrices ya tienen LD pruning. No repetiremos los filtros.

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 1. Crear las carpetas

```bash
mkdir -p 09_PCA 10_ADMIXTURE/sinHWE 10_ADMIXTURE/conHWE scripts
```

## 2. Calcular el PCA sin HWE

```bash
plink \
    --bfile 08_matrices/chr14_sinHWE_LD \
    --pca 10 \
    --threads 4 \
    --out 09_PCA/chr14_sinHWE
```

## 3. Calcular el PCA con HWE

Espera a que termine el comando anterior.

```bash
plink \
    --bfile 08_matrices/chr14_conHWE_LD \
    --pca 10 \
    --threads 4 \
    --out 09_PCA/chr14_conHWE
```

| Parámetro | Qué hace |
|---|---|
| `--bfile` | Lee el conjunto `.bed`, `.bim` y `.fam`. El prefijo se escribe sin extensión. |
| `--pca 10` | Calcula los primeros 10 componentes principales. |
| `--threads 4` | Permite utilizar hasta cuatro hilos. |
| `--out` | Define la carpeta y el prefijo de salida. |

### Resultados del PCA

```text
09_PCA/chr14_sinHWE.eigenvec
09_PCA/chr14_sinHWE.eigenval
09_PCA/chr14_sinHWE.log

09_PCA/chr14_conHWE.eigenvec
09_PCA/chr14_conHWE.eigenval
09_PCA/chr14_conHWE.log
```

| Archivo | Contenido |
|---|---|
| `.eigenvec` | Coordenadas de cada individuo. |
| `.eigenval` | Valores propios de los componentes calculados. |
| `.log` | Registro de ejecución. |

Comprobamos el número de individuos:

```bash
wc -l 09_PCA/chr14_sinHWE.eigenvec
```

```bash
wc -l 09_PCA/chr14_conHWE.eigenvec
```

Esperamos 107 filas en cada archivo.

## 4. Ejecutar ADMIXTURE sin HWE

Comenzaremos con K = 2: dos componentes ancestrales hipotéticos.

Entramos en la carpeta de resultados:

```bash
cd 10_ADMIXTURE/sinHWE
```

Ejecutamos:

```bash
admixture \
    --cv=5 \
    -j4 \
    -s 12345 \
    ../../08_matrices/chr14_sinHWE_LD.bed \
    2 \
    > K2.log 2>&1
```

| Parámetro | Qué hace |
|---|---|
| `--cv=5` | Realiza validación cruzada con cinco particiones. |
| `-j4` | Utiliza cuatro hilos. |
| `-s 12345` | Fija la semilla aleatoria. |
| `.bed` | Indica la matriz de entrada; necesita también los archivos `.bim` y `.fam`. |
| `2` | Define K = 2. |
| `> K2.log 2>&1` | Guarda los mensajes y errores en un registro. |

**Esperamos a que termine y reaparezca el prompt.**

Consultamos el registro:

```bash
tail -n 20 K2.log
```

Si hay errores, debemos resolverlos antes de continuar.

Regresamos a la carpeta principal:

```bash
cd ../..
```

## 5. Ejecutar ADMIXTURE con HWE

```bash
cd 10_ADMIXTURE/conHWE
```

```bash
admixture \
    --cv=5 \
    -j4 \
    -s 12345 \
    ../../08_matrices/chr14_conHWE_LD.bed \
    2 \
    > K2.log 2>&1
```

Esperamos a que termine y revisamos:

```bash
tail -n 20 K2.log
```

Regresamos a la carpeta principal:

```bash
cd ../..
```

### Resultados de ADMIXTURE

ADMIXTURE guarda los resultados en la carpeta desde la que se ejecuta.

```text
10_ADMIXTURE/
├── sinHWE/
│   ├── chr14_sinHWE_LD.2.Q
│   ├── chr14_sinHWE_LD.2.P
│   └── K2.log
└── conHWE/
    ├── chr14_conHWE_LD.2.Q
    ├── chr14_conHWE_LD.2.P
    └── K2.log
```

| Archivo | Contenido |
|---|---|
| `.Q` | Proporciones de ancestría por individuo. |
| `.P` | Frecuencias alélicas por componente ancestral. |
| `K2.log` | Registro de ejecución y error de validación cruzada. |

## 6. Revisar los resultados

Número de individuos en los archivos Q:

```bash
wc -l 10_ADMIXTURE/sinHWE/chr14_sinHWE_LD.2.Q
```

```bash
wc -l 10_ADMIXTURE/conHWE/chr14_conHWE_LD.2.Q
```

Esperamos 107 filas en cada uno.

Cada fila corresponde al individuo de la misma fila del archivo `.fam` utilizado como entrada.

Consultamos el error de validación cruzada:

```bash
grep 'CV error' 10_ADMIXTURE/sinHWE/K2.log
```

```bash
grep 'CV error' 10_ADMIXTURE/conHWE/K2.log
```

K = 2 es el primer ejercicio. No hemos demostrado que sea el número de componentes más apropiado. Posteriormente compararemos distintos K y varias semillas dentro de cada matriz.

## 7. Metadata para las gráficas

Guardamos la metadata en:

```text
08_matrices/metadata_chr14_107.txt
```

Debe contener estas columnas, separadas por tabulaciones:

```text
Archivo	ID_muestra	Pais
```

Usaremos `Archivo` para identificar las muestras, `ID_muestra` para las etiquetas y `Pais` para agrupar o colorear.

## Interpretación de la comparación

El filtro HWE se aplicó conjuntamente a individuos de diferentes poblaciones como prueba de sensibilidad. Puede eliminar variantes asociadas a la estructura poblacional; la matriz con HWE no es automáticamente mejor.

Los resultados corresponden únicamente al cromosoma 14.

## Continuación

- [02. Graficar ADMIXTURE](../02-graficar-ADMIXTURE/README.md)
- [03. Graficar PCA](../03-graficar-PCA/README.md)

## Documentación

- [PLINK: PCA](https://www.cog-genomics.org/plink/1.9/strat#pca)
- [Manual de ADMIXTURE](https://dalexander.github.io/admixture/admixture-manual.pdf)
