
# Unidad 4. Inferencia filogenética a partir de variantes genómicas

## Objetivo

Convertir una matriz de SNPs en un alineamiento PHYLIP e inferir un árbol de máxima verosimilitud utilizando IQ-TREE 2.

Partimos del archivo:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
```

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 1. Instalar IQ-TREE 2 mediante Conda

Activamos el entorno utilizado en el curso:

```bash
conda activate popgenomica
```

Instalamos IQ-TREE de la serie 2:

```bash
conda install \
    -c conda-forge \
    -c bioconda \
    "iqtree=2"
```

Indicamos la versión principal para mantener la compatibilidad con el comando `iqtree2`.

Comprobamos la instalación:

```bash
iqtree2 --version
```

## 2. Crear las carpetas de trabajo

```bash
mkdir -p software 12_filogenia
```

| Carpeta | Contenido |
|---|---|
| `software` | Script de conversión `vcf2phylip.py`. |
| `12_filogenia` | Alineamiento PHYLIP y resultados de IQ-TREE. |

## 3. Descargar vcf2phylip

```bash
wget -O software/vcf2phylip.py “https://www.dropbox.com/scl/fi/iwarnyf4ypccoja1hjmc7/vcf2phylip.py?rlkey=85rq7zfbimgqs4f5hmovkhc03&st=fcpbbyl5&dl=0"
```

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

## 6. Inferir el árbol con IQ-TREE 2

### Comando básico

```bash
iqtree2 \
    -T AUTO \
    -ntmax 15 \
    -s 12_filogenia/chr14_filtrado.min4.phy \
    -st DNA \
    -m TESTNEW \
    -bb 1000 \
    -pre 12_filogenia/chr14_basico
```

| Parámetro | Qué hace |
|---|---|
| `-T AUTO` | Selecciona automáticamente el número de hilos. |
| `-ntmax 15` | Limita esa selección a un máximo de 15 hilos. |
| `-s` | Indica el alineamiento de entrada. |
| `-st DNA` | Especifica que analizamos nucleótidos. |
| `-m TESTNEW` | Selecciona un modelo de sustitución e infiere el árbol con el modelo elegido. Es equivalente a `-m MFP`. |
| `-bb 1000` | Realiza 1.000 réplicas de ultrafast bootstrap para evaluar el soporte de las ramas. |
| `-pre` | Define el prefijo de los resultados. |

En computadores con pocos recursos podemos utilizar `-T 4` en lugar de `-T AUTO -ntmax 15`.

### Corrección para una matriz formada únicamente por SNPs

Nuestro alineamiento procede de variantes y no incluye todos los sitios invariantes del cromosoma. Para considerar este sesgo de selección de sitios, utilizamos la corrección `+ASC`:

```bash
iqtree2 \
    -T AUTO \
    -ntmax 15 \
    -s 12_filogenia/chr14_filtrado.min4.phy \
    -st DNA \
    -m TESTNEW+ASC \
    -bb 1000 \
    -pre 12_filogenia/chr14_ASC
```

Este es el análisis con corrección por ausencia de sitios constantes.

**No es necesario ejecutar ambos comandos para completar la práctica.** El primero muestra la estructura básica y el segundo incorpora la corrección para SNPs.

Si IQ-TREE detecta sitios constantes incompatibles con `+ASC`, debemos revisar el alineamiento y su tratamiento de las ambigüedades antes de continuar.

La corrección ASC no elimina otros efectos del filtrado, como el sesgo introducido al excluir variantes con MAF inferior a 0,05.

## 7. Identificar los resultados

Para el análisis con ASC encontraremos, entre otros:

| Archivo | Contenido |
|---|---|
| `12_filogenia/chr14_ASC.treefile` | Árbol de máxima verosimilitud con soportes. |
| `12_filogenia/chr14_ASC.iqtree` | Informe del análisis y modelo seleccionado. |
| `12_filogenia/chr14_ASC.log` | Registro de ejecución. |
| `12_filogenia/chr14_ASC.contree` | Árbol de consenso del ultrafast bootstrap. |

El archivo principal para visualizar el árbol es:

```text
12_filogenia/chr14_ASC.treefile
```

Podemos abrirlo en un visualizador de árboles, como iTOL o FigTree.

## 8. Interpretación

- Las puntas representan individuos.
- Las ramas describen las relaciones inferidas bajo el modelo utilizado.
- Los valores de bootstrap indican soporte de las agrupaciones; no son probabilidades de que las ramas sean verdaderas.
- Sin un criterio de enraizamiento justificado, interpretaremos el árbol como no enraizado.

Este árbol resume información de SNPs concatenados del cromosoma 14. No representa necesariamente la historia completa de las poblaciones: la recombinación y el flujo génico pueden producir historias diferentes entre regiones.

## Documentación

- [vcf2phylip: conversión y parámetros](https://github.com/edgardomortiz/vcf2phylip)
- [IQ-TREE: instalación y primeros pasos](https://iqtree.github.io/doc/Quickstart)
- [IQ-TREE: parámetros y modelos](https://iqtree.github.io/doc/Command-Reference)
- [IQ-TREE: corrección del sesgo de selección de sitios](https://iqtree.github.io/doc/Substitution-Models#ascertainment-bias-correction)
