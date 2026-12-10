## 1. Evaluar la matriz inicial

Ejecutamos todos los comandos desde la carpeta principal del proyecto.

El archivo de partida debe estar en:

```text
06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz
```

### 1.1. Crear la carpeta de informes

```bash
mkdir -p 07_variantes_filtradas/informes
```

### 1.2. Revisar el procesamiento registrado en la cabecera

```bash
bcftools view -h \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    | grep -Ei 'command|source|version' \
    > 07_variantes_filtradas/informes/procesamiento_previo.txt
```

Mostramos el resultado:

```bash
cat 07_variantes_filtradas/informes/procesamiento_previo.txt
```

La cabecera puede registrar programas y comandos anteriores, aunque no necesariamente contiene todo el historial del archivo.

### 1.3. Guardar los nombres de las muestras

```bash
bcftools query -l \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > 07_variantes_filtradas/informes/muestras_iniciales.txt
```

Contamos las muestras:

```bash
wc -l 07_variantes_filtradas/informes/muestras_iniciales.txt
```

Esperamos encontrar **107 muestras**.

### 1.4. Obtener estadísticas iniciales

```bash
bcftools stats -s - \
    06_variantes/Iricinus_Scaffold_14_final.filtered_chr14_107.vcf.gz \
    > 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

| Elemento | Qué hace |
|---|---|
| `bcftools stats` | Genera estadísticas del archivo de variantes. |
| `-s -` | Incluye estadísticas por muestra para todas las muestras. |
| `>` | Guarda el informe en un archivo de texto. |

Mostramos el resumen general:

```bash
grep '^SN' 07_variantes_filtradas/informes/estadisticas_iniciales.txt
```

El resumen incluye el número de muestras, registros, SNPs e indels.

Guardaremos estas cifras para compararlas con los resultados obtenidos después del filtrado.
