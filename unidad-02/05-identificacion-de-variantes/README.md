# 05. Identificación de variantes: preparación de los alineamientos

Filtraremos los alineamientos de **CV1105** y **CV1122**, partiendo de los archivos CRAM ubicados en `05-alineamientos`.

Ejecutamos todos los comandos desde la carpeta principal del proyecto.

## Archivos de entrada

```text
05-alineamientos/CV1105_sorted.cram
05-alineamientos/CV1122_sorted.cram
```

Utilizaremos la referencia del cromosoma 35:

```text
02_referencia/chromosome35.fna
```

Su índice `.fai` ya está creado. Los CRAM originales se conservan.

## 1. Crear las carpetas de trabajo

```bash
mkdir -p 05-alineamientos/temporales
mkdir -p 05-alineamientos/filtrados
mkdir -p 06_variantes/mascaras
```

## 2. Preparar y marcar los duplicados

Los duplicados pueden hacer que una misma molécula original parezca estar respaldada por varias lecturas independientes.

Para identificarlos:

1. Leemos el CRAM utilizando su referencia.
2. Agrupamos los alineamientos por nombre.
3. Completamos la información de las parejas.
4. Ordenamos por coordenada.
5. Marcamos los duplicados y guardamos el resultado en CRAM.

Las barras verticales `|` pasan la salida de un comando al siguiente. No necesitamos un BAM de entrada.

### CV1105

```bash
samtools view -u \
    -T 02_referencia/chromosome35.fna \
    05-alineamientos/CV1105_sorted.cram \
    | samtools sort -n -u -T 05-alineamientos/temporales/CV1105_nombre - \
    | samtools fixmate -m -u - - \
    | samtools sort -u -T 05-alineamientos/temporales/CV1105_coordenadas - \
    | samtools markdup -u -s -f 05-alineamientos/filtrados/CV1105_duplicados.txt - - \
    | samtools view -C \
        -T 02_referencia/chromosome35.fna \
        -o 05-alineamientos/temporales/CV1105_markdup.cram -
```

### CV1122

```bash
samtools view -u \
    -T 02_referencia/chromosome35.fna \
    05-alineamientos/CV1122_sorted.cram \
    | samtools sort -n -u -T 05-alineamientos/temporales/CV1122_nombre - \
    | samtools fixmate -m -u - - \
    | samtools sort -u -T 05-alineamientos/temporales/CV1122_coordenadas - \
    | samtools markdup -u -s -f 05-alineamientos/filtrados/CV1122_duplicados.txt - - \
    | samtools view -C \
        -T 02_referencia/chromosome35.fna \
        -o 05-alineamientos/temporales/CV1122_markdup.cram -
```

| Comando o parámetro | Qué hace |
|---|---|
| `view -u` | Lee el CRAM y transmite alineamientos en formato binario sin comprimir. |
| `view -T` | Proporciona la referencia FASTA para leer o escribir CRAM. |
| `sort -n` | Ordena por nombre para reunir las lecturas de cada pareja. |
| `fixmate -m` | Completa la información de las parejas y añade etiquetas necesarias para identificar duplicados. |
| `sort` | Ordena nuevamente por coordenada. |
| `sort -T` | Establece el prefijo de sus archivos temporales. |
| `markdup` | Marca los duplicados; todavía no los elimina. |
| `markdup -s -f` | Genera y guarda un informe de duplicación. |
| `view -C` | Guarda el resultado en formato CRAM. |
| `-` | Representa la entrada o salida transmitida por la tubería. |

Aunque el CRAM original esté ordenado por coordenada, necesitamos ordenar por nombre para `fixmate` y después recuperar el orden por coordenada para `markdup`.

## 3. Filtrar los alineamientos

Conservamos alineamientos con **MAPQ ≥ 20**, marcados como pertenecientes a parejas correctamente alineadas.

Excluimos lecturas no alineadas, alineamientos secundarios, suplementarios, duplicados y lecturas marcadas como fallidas en el control de calidad.

### CV1105

```bash
samtools view -C -q 20 -f 2 -F 3844 \
    -T 02_referencia/chromosome35.fna \
    -o 05-alineamientos/filtrados/CV1105_filtrado.cram \
    05-alineamientos/temporales/CV1105_markdup.cram
```

### CV1122

```bash
samtools view -C -q 20 -f 2 -F 3844 \
    -T 02_referencia/chromosome35.fna \
    -o 05-alineamientos/filtrados/CV1122_filtrado.cram \
    05-alineamientos/temporales/CV1122_markdup.cram
```

| Parámetro | Qué hace |
|---|---|
| `-C` | Genera un archivo CRAM. |
| `-T` | Indica la referencia FASTA utilizada. |
| `-q 20` | Conserva alineamientos con MAPQ ≥ 20. |
| `-f 2` | Exige la marca de pareja correctamente alineada. |
| `-F 3844` | Excluye las categorías detalladas en la siguiente tabla. |
| `-o` | Indica el archivo de salida. |

**MAPQ evalúa la confianza en la ubicación de una lectura. Es diferente de la calidad de sus bases.**

### ¿Qué significa `-F 3844`?

Excluye los alineamientos que tengan **al menos una** de estas marcas:

| Marca —flag— | Valor | Qué excluye |
|---|---:|---|
| `UNMAP` | 4 | Lectura sin alinear. |
| `SECONDARY` | 256 | Alineamiento alternativo de una lectura. |
| `QCFAIL` | 512 | Lectura marcada como fallida en el control de calidad. |
| `DUP` | 1024 | Lectura marcada como duplicada. |
| `SUPPLEMENTARY` | 2048 | Alineamiento de un segmento adicional de una lectura dividida. |
| **Suma** | **3844** | **4 + 256 + 512 + 1024 + 2048** |

**Basta con tener una de estas marcas para quedar excluido.**

`-F 3844` utiliza las marcas existentes: no identifica duplicados por sí mismo. Por eso ejecutamos `markdup` antes.

## 4. Crear los índices de los CRAM filtrados

```bash
samtools index 05-alineamientos/filtrados/CV1105_filtrado.cram
```

```bash
samtools index 05-alineamientos/filtrados/CV1122_filtrado.cram
```

Se generan los índices:

```text
CV1105_filtrado.cram.crai
CV1122_filtrado.cram.crai
```

## 5. Revisar los alineamientos filtrados

Generamos los informes directamente desde los CRAM:

```bash
samtools flagstat \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1105_filtrado.cram \
    > 05-alineamientos/filtrados/CV1105_flagstat.txt
```

```bash
samtools flagstat \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1122_filtrado.cram \
    > 05-alineamientos/filtrados/CV1122_flagstat.txt
```

Mostramos los resultados:

```bash
cat 05-alineamientos/filtrados/CV1105_flagstat.txt
```

```bash
cat 05-alineamientos/filtrados/CV1122_flagstat.txt
```

## 6. Calcular la cobertura media después del filtrado

Contamos únicamente bases con **calidad ≥ 20**, incluyendo las posiciones del cromosoma con cobertura cero.

### CV1105

```bash
samtools depth -aa -s -q 20 -Q 20 \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1105_filtrado.cram \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1105:", suma/posiciones, "X"}' \
    > 05-alineamientos/filtrados/CV1105_cobertura_media.txt
```

### CV1122

```bash
samtools depth -aa -s -q 20 -Q 20 \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1122_filtrado.cram \
    | awk '{suma+=$3; posiciones++} END {if (posiciones>0) print "Cobertura media CV1122:", suma/posiciones, "X"}' \
    > 05-alineamientos/filtrados/CV1122_cobertura_media.txt
```

Mostramos los resultados:

```bash
cat 05-alineamientos/filtrados/CV1105_cobertura_media.txt
```

```bash
cat 05-alineamientos/filtrados/CV1122_cobertura_media.txt
```

| Parámetro de `samtools depth` | Qué hace |
|---|---|
| `-aa` | Incluye todas las posiciones, también las de cobertura cero. |
| `-s` | Evita contar dos veces el tramo donde se solapan las lecturas de una misma pareja. |
| `-q 20` | Cuenta bases con calidad ≥ 20. |
| `-Q 20` | Cuenta alineamientos con MAPQ ≥ 20. |
| `--input-fmt-option reference=...` | Proporciona la referencia para leer el CRAM. |

**Atención:** en `samtools view`, `-q` se refiere a MAPQ; en `samtools depth`, `-q` se refiere a calidad de base.

## 7. Seleccionar posiciones por profundidad

La profundidad se filtra por **posición del genoma**, no eliminando lecturas individuales según la profundidad.

Conservamos el ejemplo de la práctica: posiciones con **entre 5 y 40 lecturas**, ambas incluidas. Estos límites deben revisarse según la cobertura de cada muestra.

Creamos un BED por individuo a partir de su CRAM filtrado.

### CV1105

```bash
samtools depth -aa -s -q 20 -Q 20 \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1105_filtrado.cram \
    | awk 'BEGIN {OFS="\t"} $3>=5 && $3<=40 {print $1, $2-1, $2}' \
    | bedtools merge -i - \
    > 06_variantes/mascaras/CV1105_profundidad_5_40.bed
```

### CV1122

```bash
samtools depth -aa -s -q 20 -Q 20 \
    --input-fmt-option reference=02_referencia/chromosome35.fna \
    05-alineamientos/filtrados/CV1122_filtrado.cram \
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

Estos BED contienen las **regiones que cumplen el criterio de profundidad**. Todavía no incluyen una máscara de regiones repetitivas.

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

- Un **CRAM filtrado e indexado por individuo**.
- Informes de duplicación, alineamiento y cobertura media.
- Una **máscara BED de profundidad por individuo**.

La creación del BED no modifica los CRAM. Utilizaremos estas máscaras para evaluar o filtrar los genotipos durante la identificación de variantes.

Conservamos la referencia exacta `chromosome35.fna` y su índice `.fai`, necesarios para trabajar con estos CRAM.

## Documentación

- [SAMtools sort](https://www.htslib.org/doc/samtools-sort.html)
- [SAMtools fixmate](https://www.htslib.org/doc/samtools-fixmate.html)
- [SAMtools markdup](https://www.htslib.org/doc/samtools-markdup.html)
- [SAMtools view](https://www.htslib.org/doc/samtools-view.html)
- [SAMtools depth](https://www.htslib.org/doc/samtools-depth.html)
