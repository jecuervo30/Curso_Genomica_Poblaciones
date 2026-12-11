# 01. Calcular PCA y ADMIXTURE

## Objetivo

Calcular PCA y ADMIXTURE con las matrices preparadas en la Unidad 2, comparando los resultados con y sin filtro Hardy–Weinberg.

En ADMIXTURE evaluaremos K = 1 a K = 6, con tres semillas por K.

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

| Carpeta | Contenido |
|---|---|
| `09_PCA` | Resultados del PCA. |
| `10_ADMIXTURE` | Resultados de ADMIXTURE. |
| `scripts` | Scripts utilizados en la práctica. |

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
| `--bfile` | Lee los archivos `.bed`, `.bim` y `.fam`. Se escribe el prefijo sin extensión. |
| `--pca 10` | Calcula los primeros 10 componentes principales. |
| `--threads 4` | Permite utilizar hasta cuatro hilos. |
| `--out` | Define la carpeta y el prefijo de salida. |

## 4. Revisar los resultados del PCA

Se generan:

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

Esperamos **107 filas en cada archivo**.

Revisamos las primeras filas:

```bash
head 09_PCA/chr14_sinHWE.eigenvec
```

```bash
head 09_PCA/chr14_conHWE.eigenvec
```

En PLINK v1.9, el archivo no tiene cabecera y sus columnas son:

```text
FID IID PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
```

## 5. Preparar el análisis de ADMIXTURE

Evaluaremos:

- Dos matrices: sin HWE y con HWE.
- Seis valores de K: de 1 a 6.
- Tres semillas por K: 12345, 23456 y 34567.

Esto representa:

```text
2 matrices × 6 valores de K × 3 semillas = 36 ejecuciones
```

### ¿Qué representa K?

K es el número de componentes ancestrales utilizados por el modelo.

No equivale necesariamente al número de países, poblaciones o especies.

### ¿Por qué utilizar varias semillas?

ADMIXTURE utiliza una inicialización aleatoria. Diferentes semillas pueden producir soluciones distintas.

Las réplicas permiten evaluar la estabilidad de los resultados. Los componentes también pueden aparecer en diferente orden entre ejecuciones.

## 6. Crear el script de ADMIXTURE

Abre un editor de texto:

```bash
nano scripts/ejecutar_admixture.sh
```

Pega este script completo:

```bash
#!/bin/bash
set -euo pipefail

# Ejecutar desde la carpeta principal de Curso_PopGenomica.

# Comprobar que ADMIXTURE está disponible.
command -v admixture > /dev/null

# Comprobar que existen los tres archivos de cada matriz.
for MATRIZ in sinHWE conHWE
do
    for EXTENSION in bed bim fam
    do
        ARCHIVO="08_matrices/chr14_${MATRIZ}_LD.${EXTENSION}"

        if [ ! -f "$ARCHIVO" ]
        then
            echo "ERROR: no se encuentra $ARCHIVO" >&2
            echo "Ejecuta el script desde la carpeta principal del proyecto." >&2
            exit 1
        fi
    done
done

# Ejecutar las matrices de forma consecutiva.
for MATRIZ in sinHWE conHWE
do
    for K in 1 2 3 4 5 6
    do
        for SEMILLA in 12345 23456 34567
        do
            CARPETA="10_ADMIXTURE/${MATRIZ}/K${K}/semilla_${SEMILLA}"

            mkdir -p "$CARPETA"

            echo "Iniciando: matriz=${MATRIZ}, K=${K}, semilla=${SEMILLA}"

            (
                cd "$CARPETA"

                admixture \
                    --cv=5 \
                    -j4 \
                    -s "$SEMILLA" \
                    "../../../../08_matrices/chr14_${MATRIZ}_LD.bed" \
                    "$K" \
                    > ejecucion.log 2>&1
            )

            echo "Finalizado: matriz=${MATRIZ}, K=${K}, semilla=${SEMILLA}"
        done
    done
done

echo "Todas las ejecuciones han terminado."
```

En nano, guarda con **Ctrl + O**, pulsa **Enter** y sal con **Ctrl + X**.

### Explicación del script

| Elemento | Qué hace |
|---|---|
| `MATRIZ` | Selecciona el conjunto sin HWE o con HWE. |
| `K` | Recorre los valores de 1 a 6. |
| `SEMILLA` | Repite cada K con tres inicializaciones. |
| `mkdir -p` | Crea la carpeta de cada ejecución. |
| `--cv=5` | Realiza validación cruzada con cinco particiones. |
| `-j4` | Utiliza cuatro hilos. |
| `-s` | Define la semilla aleatoria. |
| `> ejecucion.log 2>&1` | Guarda los mensajes y errores en el registro. |
| `set -euo pipefail` | Detiene el script si un comando falla. |

Los paréntesis ejecutan el cambio de carpeta en un proceso separado. Al terminar cada ejecución, el script continúa desde la carpeta principal.

Cada combinación de matriz, K y semilla tiene su propia carpeta para evitar que las réplicas se sobrescriban entre sí.

ADMIXTURE escribe sus resultados en la carpeta desde la que se ejecuta.

## 7. Ejecutar ADMIXTURE

Desde la carpeta principal del proyecto:

```bash
bash scripts/ejecutar_admixture.sh
```

Las 36 ejecuciones se realizan una detrás de otra. No se lanzan todas al mismo tiempo.

Durante el cálculo veremos mensajes que identifican la matriz, K y semilla en ejecución.

**Esperamos hasta que aparezca:**

```text
Todas las ejecuciones han terminado.
```

Si el script se detiene antes, debemos revisar el registro de la combinación indicada en el último mensaje de inicio.

Por ejemplo:

```bash
tail -n 30 \
    10_ADMIXTURE/sinHWE/K2/semilla_12345/ejecucion.log
```

Volver a ejecutar el script completo repetirá los análisis y sobrescribirá los resultados de esas mismas carpetas.

## 8. Identificar los resultados de ADMIXTURE

Por ejemplo, para K = 3 y la primera semilla:

```text
10_ADMIXTURE/sinHWE/K3/semilla_12345/
├── chr14_sinHWE_LD.3.Q
├── chr14_sinHWE_LD.3.P
└── ejecucion.log
```

Para la matriz con HWE:

```text
10_ADMIXTURE/conHWE/K3/semilla_12345/
├── chr14_conHWE_LD.3.Q
├── chr14_conHWE_LD.3.P
└── ejecucion.log
```

| Archivo | Contenido |
|---|---|
| `.Q` | Proporciones de ancestría estimadas por individuo. |
| `.P` | Frecuencias alélicas estimadas por componente ancestral. |
| `ejecucion.log` | Registro del análisis, incluido el error de validación cruzada. |

### Revisar un archivo Q

```bash
head \
    10_ADMIXTURE/sinHWE/K3/semilla_12345/chr14_sinHWE_LD.3.Q
```

Para K = 3, cada fila contiene tres proporciones cuya suma es aproximadamente 1.

Comprobamos el número de individuos:

```bash
wc -l \
    10_ADMIXTURE/sinHWE/K3/semilla_12345/chr14_sinHWE_LD.3.Q
```

Esperamos 107 filas.

**Las filas del Q siguen el orden del archivo FAM correspondiente.** El Q no contiene los nombres de las muestras.

## 9. Consultar el error de validación cruzada

Sin HWE:

```bash
grep -H 'CV error' \
    10_ADMIXTURE/sinHWE/K*/semilla_*/ejecucion.log
```

Con HWE:

```bash
grep -H 'CV error' \
    10_ADMIXTURE/conHWE/K*/semilla_*/ejecucion.log
```

Cada línea identifica la ejecución y su error.

Si todas las ejecuciones terminaron correctamente, esperamos **18 líneas por matriz**: seis valores de K y tres semillas.

### ¿Cómo evaluamos K?

Dentro de cada matriz:

- Comparamos el error de validación cruzada entre valores de K.
- Revisamos la variación entre semillas.
- Evaluamos si las soluciones de ancestría son estables e interpretables.

Un error menor indica una mejor predicción de los genotipos ocultados durante la validación cruzada.

Si varios valores de K tienen errores similares, no debemos presentar uno de ellos como una respuesta inequívoca.

**No compararemos directamente los errores de las matrices con y sin HWE para decidir cuál es mejor**, porque contienen conjuntos de SNPs diferentes.

## 10. Preparar la metadata

Guardamos la tabla de correspondencias en:

```text
08_matrices/metadata_chr14_107.txt
```

Debe contener estas columnas, separadas por tabulaciones:

```text
Archivo	ID_muestra	Pais
```

| Columna | Uso |
|---|---|
| `Archivo` | Unir los resultados con el identificador de la muestra en PLINK. |
| `ID_muestra` | Mostrar el ID real en las etiquetas. |
| `Pais` | Agrupar o colorear las muestras. |

Para ADMIXTURE, primero asignaremos los identificadores del FAM a las filas del Q y después uniremos la metadata.

Para PCA, utilizaremos la columna IID del archivo eigenvec.

No uniremos las tablas suponiendo que sus filas tienen el mismo orden.

## 11. Archivos que utilizaremos para las gráficas

### ADMIXTURE

Seleccionaremos el archivo Q del K y la réplica que queramos representar, junto con su FAM.

Por ejemplo, para K = 3 sin HWE:

```text
Q:
10_ADMIXTURE/sinHWE/K3/semilla_12345/chr14_sinHWE_LD.3.Q

FAM:
08_matrices/chr14_sinHWE_LD.fam
```

Para K = 3 con HWE:

```text
Q:
10_ADMIXTURE/conHWE/K3/semilla_12345/chr14_conHWE_LD.3.Q

FAM:
08_matrices/chr14_conHWE_LD.fam
```

Los scripts del apartado 02 admiten distintos valores de K. Debemos indicar la ruta del Q elegido y actualizar el título y el nombre de salida.

Antes de comparar los colores de diferentes ejecuciones, debemos hacer corresponder los componentes ancestrales. Su numeración no garantiza que representen lo mismo.

### PCA

```text
09_PCA/chr14_sinHWE.eigenvec
09_PCA/chr14_conHWE.eigenvec
```

Estos serán los archivos de entrada de los scripts del apartado 03.

## 12. Interpretación de la comparación

El filtro HWE se aplicó conjuntamente a individuos de diferentes poblaciones como prueba de sensibilidad.

Puede eliminar variantes asociadas a la estructura poblacional. La matriz con HWE no es automáticamente mejor.

Los análisis corresponden únicamente al cromosoma 14.

## Continuación

- [02. Graficar ADMIXTURE](../02-graficar-ADMIXTURE/README.md)
- [03. Graficar PCA](../03-graficar-PCA/README.md)

## Documentación

- [PLINK: PCA](https://www.cog-genomics.org/plink/1.9/strat#pca)
- [Manual de ADMIXTURE](https://dalexander.github.io/admixture/admixture-manual.pdf)
