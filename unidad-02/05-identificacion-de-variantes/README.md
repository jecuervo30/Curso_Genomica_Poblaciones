
# 05. Identificación de variantes: preparación de los alineamientos

Antes de identificar variantes, filtraremos los alineamientos de **CV1105** y **CV1122**.

Trabajaremos desde la carpeta principal del proyecto. Los archivos de entrada son:

```text
05_alineamientos/CV1105.bam
05_alineamientos/CV1122.bam
```

Los archivos originales se conservan.

## 1. Crear las carpetas de trabajo

```bash
mkdir -p 05_alineamientos/temporales
mkdir -p 05_alineamientos/filtrados
mkdir -p 06_variantes/mascaras
```

## 2. Preparar y marcar los duplicados

Los duplicados pueden hacer que una misma molécula original parezca estar respaldada por varias lecturas independientes.

Primero agrupamos las lecturas por nombre, completamos la información de sus parejas y ordenamos por coordenada. Después identificamos los duplicados.

### CV1105

```bash
samtools sort -n \
    -o 05_alineamientos/temporales/CV1105_nombre.bam \
    05_alineamientos/CV1105.bam
```

```bash
samtools fixmate -m \
    05_alineamientos/temporales/CV1105_nombre.bam \
    05_alineamientos/temporales/CV1105_fixmate.bam
```

```bash
samtools sort \
    -o 05_alineamientos/temporales/CV1105_coordenadas.bam \
    05_alineamientos/temporales/CV1105_fixmate.bam
```

```bash
samtools markdup -s \
    -f 05_alineamientos/filtrados/CV1105_duplicados.txt \
    05_alineamientos/temporales/CV1105_coordenadas.bam \
    05_alineamientos/temporales/CV1105_markdup.bam
```

### CV1122

```bash
samtools sort -n \
    -o 05_alineamientos/temporales/CV1122_nombre.bam \
    05_alineamientos/CV1122.bam
```

```bash
samtools fixmate -m \
    05_alineamientos/temporales/CV1122_nombre.bam \
    05_alineamientos/temporales/CV1122_fixmate.bam
```

```bash
samtools sort \
    -o 05_alineamientos/temporales/CV1122_coordenadas.bam \
    05_alineamientos/temporales/CV1122_fixmate.bam
```

```bash
samtools markdup -s \
    -f 05_alineamientos/filtrados/CV1122_duplicados.txt \
    05_alineamientos/temporales/CV1122_coordenadas.bam \
    05_alineamientos/temporales/CV1122_markdup.bam
```

| Comando | Qué hace |
|---|---|
| `sort -n` | Agrupa las lecturas por nombre. |
| `fixmate -m` | Completa la información de las parejas y añade etiquetas necesarias para identificar duplicados. |
| `sort` | Ordena los alineamientos por coordenada. |
| `markdup` | Marca los duplicados; todavía no los elimina. |
| `-s -f` | Genera un informe de duplicación y lo guarda en un archivo. |

## 3. Filtrar los alineamientos

Para esta práctica conservaremos alineamientos con **MAPQ ≥ 20**, marcados como pertenecientes a parejas correctamente alineadas.

Excluiremos lecturas no alineadas, alineamientos secundarios, suplementarios, duplicados y lecturas marcadas como fallidas en el control de calidad.

```bash
samtools view -b -q 20 -f 2 -F 3844 \
    -o 05_alineamientos/filtrados/CV1105_filtrado.bam \
    05_alineamientos/temporales/CV1105_markdup.bam
```

```bash
samtools view -b -q 20 -f 2 -F 3844 \
    -o 05_alineamientos/filtrados/CV1122_filtrado.bam \
    05_alineamientos/temporales/CV1122_markdup.bam
```

| Parámetro | Qué hace |
|---|---|
| `-b` | Genera un archivo BAM. |
| `-q 20` | Conserva alineamientos con calidad de mapeo igual o superior a 20. |
| `-f 2` | Exige la marca de pareja correctamente alineada. |
| `-F 3844` | Excluye las categorías indicadas anteriormente. |
| `-o` | Indica el archivo de salida. |

**MAPQ evalúa la confianza en la ubicación de una lectura. Es diferente de la calidad de sus bases.**

### ¿Qué significa `-F 3844`?

Excluye los alineamientos que tengan **al menos una** de las siguientes marcas:

| Marca —flag— | Valor | Qué excluye |
|---|---:|---|
| `UNMAP` | 4 | Lectura sin alinear. |
| `SECONDARY` | 256 | Alineamiento alternativo de una lectura. |
| `QCFAIL` | 512 | Lectura marcada como fallida en el control de calidad. |
| `DUP` | 1024 | Lectura marcada como duplicada. |
| `SUPPLEMENTARY` | 2048 | Alineamiento de un segmento adicional de una lectura dividida. |
| **Suma** | **3844** | **4 + 256 + 512 + 1024 + 2048** |

**Basta con tener una de estas marcas para quedar excluido.** No es necesario tenerlas todas.

`-F 3844` utiliza las marcas existentes en el BAM: no identifica duplicados ni evalúa por sí mismo la calidad de las bases o del mapeo.

## 4. Crear los índices

```bash
samtools index 05_alineamientos/filtrados/CV1105_filtrado.bam
```

```bash
samtools index 05_alineamientos/filtrados/CV1122_filtrado.bam
```

## 5. Revisar los alineamientos filtrados

```bash
samtools flagstat 05_alineamientos/filtrados/CV1105_filtrado.bam \
    > 05_alineamientos/filtrados/CV1105_flagstat.txt
```

```bash
samtools flagstat 05_alineamientos/filtrados/CV1122_filtrado.bam \
    > 05_alineamientos/filtrados/CV1122_flagstat.txt
```

```bash
cat 05_alineamientos/filtrados/CV1105_flagstat.txt
```

```bash
cat 05_alineamientos/filtrados/CV1122_flagstat.txt
```

## 6. Calcular la cobertura media después del filtrado

Contamos únicamente bases con **calidad ≥ 20**, incluyendo las posiciones del cromosoma que tienen cobertura cero.

```bash
samtools depth -aa -s -q 20 -Q 20 \
    05_alineamientos/filtrados/CV1105_filtrado.bam \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1105:", suma/posiciones, "X"}'
```

```bash
samtools depth -aa -s -q 20 -Q 20 \
    05_alineamientos/filtrados/CV1122_filtrado.bam \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1122:", suma/posiciones, "X"}'
```

| Parámetro de `samtools depth` | Qué hace |
|---|---|
| `-aa` | Incluye todas las posiciones, también las de cobertura cero. |
| `-s` | Evita contar dos veces el tramo donde se solapan las lecturas de una misma pareja. |
| `-q 20` | Cuenta bases con calidad ≥ 20. |
| `-Q 20` | Cuenta alineamientos con MAPQ ≥ 20. |

**Atención:** en `samtools view`, `-q` se refiere a MAPQ; en `samtools depth`, `-q` se refiere a calidad de base.

## 7. Seleccionar posiciones por profundidad

La profundidad se filtra por **posición del genoma**, no eliminando lecturas individuales según la profundidad.

Como ejemplo para la práctica, seleccionaremos posiciones con **entre 5 y 40 lecturas**, ambas incluidas. Estos límites deben revisarse según la cobertura de cada muestra: no son valores universales.

Creamos un BED por individuo:

```bash
samtools depth -aa -s -q 20 -Q 20 \
    05_alineamientos/filtrados/CV1105_filtrado.bam \
    | awk 'BEGIN {OFS="\t"} $3>=5 && $3<=40 {print $1, $2-1, $2}' \
    | bedtools merge -i - \
    > 06_variantes/mascaras/CV1105_profundidad_5_40.bed
```

```bash
samtools depth -aa -s -q 20 -Q 20 \
    05_alineamientos/filtrados/CV1122_filtrado.bam \
    | awk 'BEGIN {OFS="\t"} $3>=5 && $3<=40 {print $1, $2-1, $2}' \
    | bedtools merge -i - \
    > 06_variantes/mascaras/CV1122_profundidad_5_40.bed
```

| Elemento | Qué hace |
|---|---|
| `$3>=5 && $3<=40` | Selecciona posiciones con profundidad entre 5 y 40. |
| `$1` | Nombre del cromosoma. |
| `$2-1, $2` | Convierte cada posición a un intervalo BED de una base. |
| `bedtools merge` | Une posiciones contiguas en intervalos. |

Estos BED contienen las **regiones que cumplen el criterio de profundidad**. Todavía no incluyen un filtro de regiones repetitivas.

## 8. Comprobar cuánto ADN conserva cada máscara

```bash
awk '{bases+=$3-$2} END {print "Bases seleccionadas CV1105:", bases+0}' \
    06_variantes/mascaras/CV1105_profundidad_5_40.bed
```

```bash
awk '{bases+=$3-$2} END {print "Bases seleccionadas CV1122:", bases+0}' \
    06_variantes/mascaras/CV1122_profundidad_5_40.bed
```

## Resultado

Disponemos de:

- Un **BAM filtrado e indexado por individuo**.
- Informes del alineamiento y de duplicación.
- Una **máscara BED de profundidad por individuo**.

La creación del BED no modifica el BAM. Utilizaremos estas máscaras para evaluar o filtrar los genotipos durante la identificación de variantes.

## Documentación

- [SAMtools markdup](https://www.htslib.org/doc/samtools-markdup.html)
- [SAMtools fixmate](https://www.htslib.org/doc/samtools-fixmate.html)
- [SAMtools view](https://www.htslib.org/doc/samtools-view.html)
- [SAMtools depth](https://www.htslib.org/doc/samtools-depth.html)
