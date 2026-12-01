# Limpieza y filtrado de lecturas de secuenciación

## ¿Por qué debemos limpiar las lecturas?

Las lecturas originales pueden contener errores de secuenciación, bases de baja calidad y restos de adaptadores utilizados durante la preparación de las bibliotecas. Estos problemas pueden dificultar el alineamiento y generar variantes falsas.

Por ejemplo, una base que realmente es **A** puede ser identificada por el secuenciador como **G**. Si interpretamos ese error como una diferencia biológica, podríamos confundirlo con una variante genética.

La limpieza permite recortar regiones problemáticas y descartar lecturas que no cumplen los criterios establecidos.

## ¿Qué revisamos en el control de calidad?

Programas como **FastQC** y **fastp** permiten evaluar distintas características de las lecturas:

| Característica | ¿Qué nos permite detectar? |
|---|---|
| Calidad por posición | Si la calidad disminuye hacia el final de las lecturas |
| Contenido de adaptadores | Restos de las secuencias utilizadas para preparar la biblioteca |
| Contenido de bases N | Posiciones donde no se pudo identificar la base |
| Distribución de longitudes | Lecturas de distintos tamaños o demasiado cortas |
| Contenido GC | Patrones inesperados que requieren investigar su origen |
| Duplicación de secuencias | Lecturas repetidas; su interpretación depende del tipo de experimento |

**Una advertencia en el informe no implica automáticamente que los datos deban descartarse.** Debemos interpretarla según el organismo, la biblioteca y la tecnología utilizada.

### Ejemplo: calidad por posición en FastQC

En el gráfico **Per base sequence quality**:

- El eje horizontal representa la posición dentro de las lecturas.
- El eje vertical representa la calidad Phred.
- Las cajas resumen la distribución de calidad de las bases en cada posición.

Cuanto mayor es la calidad Phred, menor es la probabilidad estimada de error:

| Calidad | Probabilidad estimada de error por base |
|---|---|
| Q10 | 10 % |
| Q20 | 1 % |
| Q30 | 0,1 % |
| Q40 | 0,01 % |

Este esquema muestra un ejemplo simulado de disminución de calidad hacia el final de las lecturas:

```text
Calidad media
Phred
  40 │ ●────●────●
  30 │           ╲──●────●
  20 │                     ╲──●
  10 │                          ╲──●
     └─────────────────────────────────
       1   25   50   75  100  125  150
               Posición en la lectura
```

En este caso, las últimas bases tienen menor confianza. Según el patrón observado, podemos considerar recortar los extremos por calidad o descartar las lecturas que no cumplan los filtros.

## Control de calidad y limpieza con fastp

En esta práctica utilizaremos **fastp**, que permite limpiar las lecturas y generar un informe con estadísticas **antes y después del procesamiento**.

Ejecutaremos el comando desde la carpeta principal `Curso_PopGenomica`. Las carpetas de salida deben estar creadas previamente.

## Comando para limpiar los datos sin procesar

```bash
fastp \
    -g \
    -x \
    -c \
    -n 5 \
    -l 30 \
    --detect_adapter_for_pe \
    -i 01_datos_crudos/CV1105_R1.fq.gz \
    -I 01_datos_crudos/CV1105_R2.fq.gz \
    -o 04_lecturas_limpias/CV1105_trimmed_R1.fq.gz \
    -O 04_lecturas_limpias/CV1105_trimmed_R2.fq.gz \
    -h 03_control_calidad/CV1105_fastp.html \
    -j 03_control_calidad/CV1105_fastp.json
```

| Parámetro | Qué hace |
|---|---|
| `-g` | Recorta colas de poli-G. |
| `-x` | Recorta colas de una misma base: A, T, C o G. |
| `-c` | Corrige determinadas bases discordantes en regiones donde R1 y R2 se solapan, según sus calidades. |
| `-n 5` | Descarta el par si alguna lectura tiene más de 5 bases N. |
| `-l 30` | Exige una longitud mínima de 30 bases después del procesamiento para conservar las lecturas en la salida pareada. |
| `--detect_adapter_for_pe` | Activa la detección automática adicional de adaptadores para lecturas pareadas. |
| `-i` y `-I` | Archivos originales R1 y R2. |
| `-o` y `-O` | Archivos limpios R1 y R2. |
| `-h` | Genera el informe HTML para abrirlo en el navegador. |
| `-j` | Genera el informe en formato JSON. |

**Importante:** este comando mantiene el filtrado de calidad predeterminado de fastp, pero no activa el recorte de extremos mediante ventanas de calidad. Los parámetros `-g` y `-x` recortan colas de bases repetidas, no extremos de baja calidad en general.

## Interpretación de los resultados

Abre `03_control_calidad/CV1105_fastp.html` en el navegador y compara las estadísticas antes y después de la limpieza:

1. ¿Cuántas lecturas se conservaron y qué porcentaje representan?
2. ¿Cuántas se descartaron por baja calidad, longitud insuficiente o exceso de bases N?
3. ¿Se detectaron y recortaron adaptadores?
4. ¿Cómo cambió la calidad por posición?
5. ¿Cómo cambió la longitud de las lecturas?

El objetivo es conservar suficientes datos de calidad para los análisis posteriores. Una mejora de la calidad media debe interpretarse junto con la cantidad de lecturas y bases que se perdieron.

## Documentación

- [FastQC: ejemplo de informe de calidad](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/good_sequence_short_fastqc.html)
- [Documentación de fastp](https://github.com/OpenGene/fastp)
