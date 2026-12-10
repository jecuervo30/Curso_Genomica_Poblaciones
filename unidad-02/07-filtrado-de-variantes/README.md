# 07. Filtrado de variantes para PCA y ADMIXTURE

## Objetivo

Aprender a evaluar y filtrar una matriz de variantes antes de estudiar la estructura poblacional mediante PCA y ADMIXTURE.

Trabajaremos con 107 individuos de *Ixodes ricinus* y variantes del cromosoma `Iricinus_Scaffold_14`.

El archivo de partida es:

```text
Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

Este archivo ya tiene procesamiento previo. Lo utilizaremos como matriz inicial de la práctica y conservaremos el original.

## ¿Qué vamos a filtrar?

Distinguiremos dos niveles:

| Nivel | Qué evaluamos | Qué hacemos si no cumple |
|---|---|---|
| **Genotipo** | La profundidad y calidad del genotipo de un individuo en una posición. | Convertimos ese genotipo en dato faltante, sin eliminar automáticamente la variante completa. |
| **Variante** | Su calidad, frecuencia alélica y proporción de individuos con genotipo disponible. | Eliminamos la variante si no cumple los criterios elegidos. |

Después evaluaremos los individuos con muchos datos faltantes y prepararemos una copia de la matriz con menor redundancia entre marcadores.

## Recorrido de la práctica

| Etapa | Qué aprenderemos |
|---|---|
| **1. Evaluación inicial** | Cuántas variantes y muestras contiene la matriz y qué procesamiento previo tiene registrado. |
| **2. Selección de SNP bialélicos** | Conservar posiciones con un alelo de referencia y un único alelo alternativo, ambos de una base. |
| **3. Calidad de los genotipos** | Enmascarar genotipos con profundidad o calidad insuficientes. |
| **4. Calidad de las variantes** | Evaluar la confianza general de cada variante. |
| **5. Datos faltantes** | Revisar la proporción de genotipos ausentes por variante y por individuo. |
| **6. Frecuencia alélica** | Actualizar los recuentos alélicos y aplicar el criterio de frecuencia elegido. |
| **7. Preparación para PLINK** | Convertir la matriz filtrada a los formatos necesarios. |
| **8. LD pruning** | Conservar un subconjunto de SNP menos correlacionados para PCA y ADMIXTURE. |
| **9. PCA y ADMIXTURE** | Explorar la estructura genética de las muestras. |

Los umbrales se elegirán después de examinar los datos. No aplicaremos automáticamente los mismos valores a cualquier conjunto de muestras.

El filtro de Hardy–Weinberg se discutirá por separado: no lo aplicaremos indiscriminadamente sobre los 107 individuos agrupados.

## 1. Evaluar la matriz inicial

Ejecutamos los comandos desde la carpeta que contiene el VCF.

### Crear las carpetas de resultados

```bash
mkdir -p informes
mkdir -p filtrados
```

### Revisar el procesamiento registrado en la cabecera

```bash
bcftools view -h Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    | grep -Ei 'command|source|version' \
    > informes/procesamiento_previo.txt
```

```bash
cat informes/procesamiento_previo.txt
```

La cabecera puede registrar programas y comandos anteriores, aunque no necesariamente contiene todo el historial del archivo.

### Guardar los nombres de las muestras

```bash
bcftools query -l Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > informes/muestras_iniciales.txt
```

```bash
wc -l informes/muestras_iniciales.txt
```

Esperamos encontrar **107 muestras**.

### Obtener estadísticas iniciales

```bash
bcftools stats -s - Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > informes/estadisticas_iniciales.txt
```

| Elemento | Qué hace |
|---|---|
| `bcftools stats` | Genera estadísticas del archivo de variantes. |
| `-s -` | Incluye estadísticas por muestra para todas las muestras. |
| `>` | Guarda el informe en un archivo de texto. |

Mostramos el resumen general:

```bash
grep '^SN' informes/estadisticas_iniciales.txt
```

Este resumen incluye el número de muestras, registros, SNP e indels.

**Guardaremos estas cifras como punto de comparación para evaluar el efecto de los filtros posteriores.**
