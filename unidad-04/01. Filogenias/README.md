# Inferencia filogenética a partir de variantes genómicas

## Objetivo

Convertir una matriz de SNPs en un alineamiento PHYLIP, seleccionar una submuestra aleatoria de posiciones e inferir un árbol de máxima verosimilitud con IQ-TREE 2.

Partimos del archivo:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 1. Instalar IQ-TREE 2 y Phyx mediante Conda

Activamos el entorno utilizado en el curso:

```bash
conda activate popgenomica
```

Instalamos los programas:

```bash
conda install \
    -c conda-forge \
    -c bioconda \
    "iqtree=2" \
    phyx
```

| Programa | Función |
|---|---|
| IQ-TREE 2 | Inferir el árbol filogenético. |
| Phyx | Seleccionar aleatoriamente columnas del alineamiento mediante `pxboot`. |

Comprobamos las instalaciones:

```bash
iqtree2 --version
```

```bash
pxboot -h
```

## 2. Crear las carpetas de trabajo

```bash
mkdir -p software 12_filogenia
```

| Carpeta | Contenido |
|---|---|
| `software` | Script de conversión `vcf2phylip.py`. |
| `12_filogenia` | Alineamientos y resultados filogenéticos. |

## 3. Descargar vcf2phylip

```bash
wget \
    -O software/vcf2phylip.py \
    "https://www.dropbox.com/scl/fi/iwarnyf4ypccoja1hjmc7/vcf2phylip.py?rlkey=85rq7zfbimgqs4f5hmovkhc03&st=fcpbbyl5&dl=1"
```

Las comillas rectas protegen los caracteres especiales del enlace. `dl=1` solicita la descarga del archivo.

Comprobamos que podemos ejecutarlo:

```bash
python software/vcf2phylip.py -h
```

Este programa convierte los genotipos del VCF en una matriz de secuencias para análisis filogenéticos.

## 4. Convertir el VCF a PHYLIP

La estructura básica del comando es:

```bash
python vcf2phylip.py -i myfile.vcf
```

En nuestra práctica utilizaremos:

```bash
python software/vcf2phylip.py \
    -i 07_variantes_filtradas/chr14_filtrado.vcf.gz \
    --output-folder 12_filogenia \
    --output-prefix chr14_filtrado
```

| Parámetro | Qué hace |
|---|---|
| `-i` | Indica el VCF de entrada; puede estar comprimido. |
| `--output-folder` | Define la carpeta de salida. |
| `--output-prefix` | Define el prefijo del alineamiento generado. |

Esperamos a que termine la conversión.

Se genera:

```text
12_filogenia/chr14_filtrado.min4.phy
```

`min4` indica el mínimo predeterminado de cuatro muestras con datos por sitio. No significa que el alineamiento tenga cuatro individuos.

En nuestra matriz ya exigimos previamente al menos un 90 % de genotipos disponibles por sitio.

### ¿Qué ocurre con los heterocigotos?

Se representan mediante códigos de ambigüedad IUPAC:

| Genotipo | Código |
|---|---|
| A/A | A |
| G/G | G |
| A/G | R |
| C/T | Y |

Cada fila representa un individuo y cada columna un sitio incluido en el alineamiento.

Estas secuencias representan genotipos mediante códigos de consenso; no son haplotipos faseados.

## 5. Revisar el tamaño del alineamiento

```bash
head -n 1 12_filogenia/chr14_filtrado.min4.phy
```

La primera línea indica:

```text
numero_de_individuos    numero_de_sitios
```

Esperamos encontrar 107 individuos. El número de sitios dependerá de los filtros y de la conversión.

## 6. Seleccionar aleatoriamente el 10 % de las posiciones

Para reducir el tiempo de cálculo, utilizaremos una submuestra del alineamiento.

Seleccionaremos el 10 % de las columnas sin reemplazo: no se duplican posiciones y se conservan las mismas columnas para todos los individuos.

```bash
pxboot \
    -s 12_filogenia/chr14_filtrado.min4.phy \
    -f 0.10 \
    -x 12345 \
    -o 12_filogenia/chr14_10porciento.fasta
```

| Parámetro | Qué hace |
|---|---|
| `-s` | Indica el alineamiento de entrada. |
| `-f 0.10` | Selecciona aleatoriamente el 10 % de las columnas mediante jackknife. |
| `-x 12345` | Fija la semilla para reproducir el muestreo con la misma entrada y versión del programa. |
| `-o` | Define el archivo de salida, en formato FASTA. |

Por ejemplo:

```text
Original:    107 individuos × 1.000.000 de posiciones
Submuestra:  107 individuos ×   100.000 posiciones
```

El archivo original no se modifica.

### Cambiar la proporción seleccionada

| Valor | Porcentaje conservado |
|---|---:|
| `-f 0.01` | 1 % |
| `-f 0.05` | 5 % |
| `-f 0.10` | 10 % |
| `-f 0.50` | 50 % |

Para comparar diferentes fracciones o semillas, utiliza nombres de salida distintos.

### Comprobar el número de individuos

```bash
grep -c '^>' 12_filogenia/chr14_10porciento.fasta
```

Esperamos conservar los 107 individuos.

**Este muestreo reduce la matriz de entrada; no sustituye al bootstrap utilizado para evaluar el soporte de las ramas.**

Seleccionar sitios aleatorios tampoco garantiza que sean independientes por ligamiento.

## 7. Inferir el árbol con IQ-TREE 2

IQ-TREE acepta directamente el archivo FASTA generado por `pxboot`.

### Corrección para una matriz formada por SNPs

Nuestro alineamiento procede de variantes y no incluye los sitios invariantes del cromosoma. Utilizaremos la corrección de sesgo de selección de sitios `+ASC`.

```bash
iqtree2 \
    -T AUTO \
    -ntmax 15 \
    -s 12_filogenia/chr14_10porciento.fasta \
    -st DNA \
    -m TESTNEW+ASC \
    -bb 1000 \
    -pre 12_filogenia/chr14_10porciento_ASC
```

| Parámetro | Qué hace |
|---|---|
| `-T AUTO` | Selecciona automáticamente el número de hilos. |
| `-ntmax 15` | Limita esa selección a un máximo de 15 hilos. |
| `-s` | Indica el alineamiento de entrada. |
| `-st DNA` | Especifica que analizamos nucleótidos. |
| `-m TESTNEW+ASC` | Selecciona un modelo e infiere el árbol incorporando la corrección ASC. |
| `-bb 1000` | Realiza 1.000 réplicas de ultrafast bootstrap. |
| `-pre` | Define el prefijo de los resultados. |

`TESTNEW` es equivalente a `MFP`.

En computadores con pocos recursos podemos utilizar `-T 4` en lugar de `-T AUTO -ntmax 15`.

Esperamos a que termine el análisis y revisamos el registro.

### Consideraciones sobre ASC

Si IQ-TREE detecta sitios constantes incompatibles con `+ASC`, debemos revisar el alineamiento y el tratamiento de las ambigüedades antes de continuar.

ASC considera la ausencia de sitios constantes, pero no elimina otros efectos del filtrado, como el sesgo introducido al excluir variantes con MAF inferior a 0,05.

### Alternativa: analizar la matriz completa

Si los recursos y el tiempo lo permiten, podemos utilizar el PHYLIP completo:

```bash
iqtree2 \
    -T AUTO \
    -ntmax 15 \
    -s 12_filogenia/chr14_filtrado.min4.phy \
    -st DNA \
    -m TESTNEW+ASC \
    -bb 1000 \
    -pre 12_filogenia/chr14_completo_ASC
```

Este análisis es opcional y utiliza un prefijo distinto para conservar ambos resultados.

## 8. Identificar los resultados

Para el análisis del 10 % encontraremos, entre otros:

| Archivo | Contenido |
|---|---|
| `chr14_10porciento_ASC.treefile` | Árbol de máxima verosimilitud con soportes. |
| `chr14_10porciento_ASC.iqtree` | Informe del análisis y modelo seleccionado. |
| `chr14_10porciento_ASC.log` | Registro de ejecución. |
| `chr14_10porciento_ASC.contree` | Árbol de consenso del ultrafast bootstrap. |

Todos se guardan en `12_filogenia`.

Revisamos el final del registro:

```bash
tail -n 30 12_filogenia/chr14_10porciento_ASC.log
```

El archivo principal para visualizar el árbol es:

```text
12_filogenia/chr14_10porciento_ASC.treefile
```

Podemos abrirlo en un visualizador de árboles, como iTOL o FigTree.

## 9. Interpretación

- Las puntas representan individuos.
- Las longitudes de rama reflejan cambios estimados bajo el modelo.
- Los valores de bootstrap indican soporte de las agrupaciones; no son probabilidades de que las ramas sean verdaderas.
- Sin un criterio de enraizamiento justificado, interpretaremos el árbol como no enraizado.

El árbol resume información de SNPs concatenados del cromosoma 14. La recombinación y el flujo génico pueden producir historias diferentes entre regiones.

El muestreo reduce el tiempo de cálculo, pero también la información disponible. Para evaluar su efecto, podemos comparar varias submuestras obtenidas con diferentes semillas y, cuando sea posible, el alineamiento completo.

## Documentación

- [vcf2phylip: conversión y parámetros](https://github.com/edgardomortiz/vcf2phylip)
- [Phyx: muestreo con pxboot](https://github.com/FePhyFoFum/phyx/blob/master/doc/Programs.md)
- [IQ-TREE: instalación y primeros pasos](https://iqtree.github.io/doc/Quickstart)
- [IQ-TREE: parámetros y modelos](https://iqtree.github.io/doc/Command-Reference)
- [IQ-TREE: corrección del sesgo de selección de sitios](https://iqtree.github.io/doc/Substitution-Models#ascertainment-bias-correction)
