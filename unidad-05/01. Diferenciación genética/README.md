
# 01. Diferenciación genética: FST entre grupos nórdico y mediterráneo

## Objetivo

Estimar la diferenciación genética entre dos grupos geográficos de *Ixodes ricinus* y representar cómo varía a lo largo del cromosoma 14.

Calcularemos:

- Un FST ponderado para el conjunto de sitios analizados.
- FST por ventanas del cromosoma.
- Una gráfica de FST y del número de variantes por ventana.

## 1. Definir los grupos

Utilizaremos los países registrados en la metadata:

| Grupo | Países incluidos |
|---|---|
| Nórdico | Denmark, Finland, Sweden |
| Mediterráneo | Spain, France, Italy, Greece, Turkey |

Los individuos de otros países no participarán en esta comparación.

Esta agrupación utiliza países completos. No implica que todas las muestras del segundo grupo procedan de ambientes mediterráneos.

Además, cada grupo puede contener estructura interna. El resultado describirá la comparación entre estos conjuntos de muestras, no necesariamente entre dos poblaciones panmícticas.

## 2. Archivos de partida

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
08_matrices/metadata_chr14_107.txt
```

La metadata contiene:

```text
Archivo	ID_muestra	Pais
```

Utilizamos la matriz anterior al filtro HWE y al LD pruning.

No aplicaremos HWE a los grupos mezclados ni seleccionaremos los SNPs utilizados para PCA: queremos evaluar la diferenciación a lo largo del cromosoma.

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 3. Instalar los programas

```bash
conda activate popgenomica
```

```bash
conda install \
    -c conda-forge \
    -c bioconda \
    vcftools pysam pandas matplotlib
```

## 4. Crear las carpetas

```bash
mkdir -p 11_FST/grupos 11_FST/resultados 11_FST/graficas scripts
```

| Carpeta | Contenido |
|---|---|
| `11_FST/grupos` | Listas de individuos de cada grupo. |
| `11_FST/resultados` | Estimaciones de FST y registros. |
| `11_FST/graficas` | Figuras. |
| `scripts` | Scripts de preparación y visualización. |

## 5. Crear las listas de individuos

VCFtools necesita un archivo por grupo con un identificador de muestra por línea.

Los identificadores deben coincidir exactamente con los del VCF. Por eso utilizamos la columna `Archivo`, no `ID_muestra`.

Guardamos el siguiente código en:

```text
scripts/preparar_grupos_fst.py
```

```python
import csv
from collections import Counter
from pathlib import Path

import pysam

VCF = "07_variantes_filtradas/chr14_filtrado.vcf.gz"
METADATA = "08_matrices/metadata_chr14_107.txt"
CARPETA = Path("11_FST/grupos")

# Cambiar aquí la composición de los grupos si es necesario.
NORDICOS = {"Denmark", "Finland", "Sweden"}
MEDITERRANEOS = {"Spain", "France", "Italy", "Greece", "Turkey"}

if NORDICOS & MEDITERRANEOS:
    raise ValueError("Un país aparece en ambos grupos.")

CARPETA.mkdir(parents=True, exist_ok=True)

# Leer la metadata.
metadata = {}

with open(METADATA, encoding="utf-8-sig", newline="") as archivo:
    lector = csv.DictReader(archivo, delimiter="\t")

    if not {"Archivo", "ID_muestra", "Pais"}.issubset(
        lector.fieldnames or []
    ):
        raise ValueError("Faltan columnas en la metadata.")

    for fila in lector:
        muestra = fila["Archivo"].strip()
        pais = fila["Pais"].strip()
        identificador = fila["ID_muestra"].strip()

        if not muestra or not pais or not identificador:
            raise ValueError("Hay campos vacíos en la metadata.")

        if muestra in metadata:
            raise ValueError(f"Identificador duplicado: {muestra}")

        metadata[muestra] = {
            "Pais": pais,
            "ID_muestra": identificador
        }

# Leer los identificadores presentes en el VCF.
with pysam.VariantFile(VCF) as vcf:
    muestras = list(vcf.header.samples)

faltantes = [m for m in muestras if m not in metadata]
if faltantes:
    raise ValueError("Falta metadata para: " + ", ".join(faltantes))

grupos = {"nordicos": [], "mediterraneos": []}
excluidos = []
resumen = Counter()

for muestra in muestras:
    pais = metadata[muestra]["Pais"]

    if pais in NORDICOS:
        grupo = "nordicos"
    elif pais in MEDITERRANEOS:
        grupo = "mediterraneos"
    else:
        excluidos.append(muestra)
        continue

    grupos[grupo].append(muestra)
    resumen[(grupo, pais)] += 1

for grupo, miembros in grupos.items():
    if len(miembros) < 2:
        raise ValueError(f"El grupo {grupo} tiene menos de dos individuos.")

    with open(
        CARPETA / f"{grupo}.txt", "w", encoding="utf-8"
    ) as archivo:
        archivo.write("\n".join(miembros) + "\n")

# Guardar la composición exacta de los grupos.
with open(
    CARPETA / "composicion_grupos.tsv",
    "w", encoding="utf-8", newline=""
) as archivo:
    escritor = csv.writer(archivo, delimiter="\t")
    escritor.writerow(["Archivo", "ID_muestra", "Pais", "Grupo"])

    for grupo, miembros in grupos.items():
        for muestra in miembros:
            escritor.writerow([
                muestra,
                metadata[muestra]["ID_muestra"],
                metadata[muestra]["Pais"],
                grupo
            ])

with open(
    CARPETA / "resumen_grupos.tsv",
    "w", encoding="utf-8", newline=""
) as archivo:
    escritor = csv.writer(archivo, delimiter="\t")
    escritor.writerow(["Grupo", "Pais", "N_individuos"])

    for (grupo, pais), cantidad in sorted(resumen.items()):
        escritor.writerow([grupo, pais, cantidad])

for grupo, miembros in grupos.items():
    print(f"{grupo}: {len(miembros)} individuos")

print("Individuos de otros países, excluidos:", len(excluidos))
print("Consulta 11_FST/grupos/resumen_grupos.tsv")
```

Ejecutamos:

```bash
python scripts/preparar_grupos_fst.py
```

Consultamos el número de individuos por país:

```bash
cat 11_FST/grupos/resumen_grupos.tsv
```

Consultamos el tamaño total de cada grupo:

```bash
wc -l 11_FST/grupos/nordicos.txt
```

```bash
wc -l 11_FST/grupos/mediterraneos.txt
```

Antes de continuar, comprobamos que la composición coincide con la comparación que queremos realizar.

## 6. Calcular FST por ventanas

Utilizaremos el estimador de Weir y Cockerham implementado en VCFtools.

Para comenzar, elegimos ventanas de 500.000 pb sin solapamiento:

```bash
vcftools \
    --gzvcf 07_variantes_filtradas/chr14_filtrado.vcf.gz \
    --weir-fst-pop 11_FST/grupos/nordicos.txt \
    --weir-fst-pop 11_FST/grupos/mediterraneos.txt \
    --fst-window-size 500000 \
    --fst-window-step 500000 \
    --out 11_FST/resultados/nordicos_vs_mediterraneos \
    > 11_FST/resultados/nordicos_vs_mediterraneos.ejecucion.txt 2>&1
```

| Parámetro | Qué hace |
|---|---|
| `--gzvcf` | Lee el VCF comprimido. |
| `--weir-fst-pop` | Define los individuos de cada grupo. Se utiliza una vez por grupo. |
| `--fst-window-size 500000` | Establece ventanas de 500.000 pb. |
| `--fst-window-step 500000` | Desplaza la ventana 500.000 pb; las ventanas no se solapan. |
| `--out` | Define el prefijo de salida. |
| `>` y `2>&1` | Guardan mensajes y errores en un registro. |

Los individuos no incluidos en las dos listas quedan fuera de esta comparación.

**Esperamos a que termine y reaparezca el prompt.**

Revisamos el registro:

```bash
tail -n 30 \
    11_FST/resultados/nordicos_vs_mediterraneos.ejecucion.txt
```

Si hay errores, debemos resolverlos antes de continuar.

El tamaño de ventana es una elección inicial de la práctica. Puede modificarse para evaluar el equilibrio entre resolución espacial y cantidad de información por ventana.

## 7. Consultar el FST del conjunto analizado

VCFtools informa en el registro de dos resúmenes:

```bash
grep 'Fst estimate' \
    11_FST/resultados/nordicos_vs_mediterraneos.ejecucion.txt
```

| Resultado | Interpretación |
|---|---|
| `mean Fst estimate` | Promedio de las estimaciones por sitio. |
| `weighted Fst estimate` | Cociente entre las sumas de los componentes del estimador. |

Utilizaremos el **FST ponderado** como resumen del conjunto analizado.

No calcularemos el FST global promediando los FST de las ventanas, porque las ventanas no aportan necesariamente la misma cantidad de información.

Este resultado corresponde a los sitios incluidos en nuestro VCF filtrado, no a todos los sitios posibles del genoma.

## 8. Revisar el archivo por ventanas

```bash
head \
    11_FST/resultados/nordicos_vs_mediterraneos.windowed.weir.fst
```

El archivo contiene:

| Columna | Contenido |
|---|---|
| `CHROM` | Cromosoma. |
| `BIN_START` | Inicio de la ventana. |
| `BIN_END` | Final de la ventana. |
| `N_VARIANTS` | Número de variantes que contribuyeron a la estimación. |
| `WEIGHTED_FST` | FST ponderado de la ventana. |
| `MEAN_FST` | Promedio de FST por sitio de la ventana. |

Las ventanas pueden contener cantidades diferentes de SNPs, aunque tengan la misma longitud.

Utilizaremos `WEIGHTED_FST` para la gráfica.

## 9. Graficar FST a lo largo del cromosoma

Guardamos el siguiente código en:

```text
scripts/graficar_fst.py
```

El script produce dos paneles:

1. FST ponderado por ventana.
2. Número de variantes que contribuyen a cada ventana.

También guarda el FST ponderado global obtenido del registro.

```python
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Archivos de entrada y salida.
VENTANAS = (
    "11_FST/resultados/"
    "nordicos_vs_mediterraneos.windowed.weir.fst"
)

REGISTRO = (
    "11_FST/resultados/"
    "nordicos_vs_mediterraneos.ejecucion.txt"
)

SALIDA = "11_FST/graficas/nordicos_vs_mediterraneos_FST.png"
RESUMEN = "11_FST/resultados/FST_ponderado_global.txt"

TITULO = "FST: grupo nórdico frente a mediterráneo"

# Leer resultados por ventanas.
datos = pd.read_csv(VENTANAS, sep=r"\s+")

necesarias = {
    "CHROM", "BIN_START", "BIN_END",
    "N_VARIANTS", "WEIGHTED_FST"
}

if not necesarias.issubset(datos.columns):
    raise ValueError("Faltan columnas en el archivo de ventanas.")

if datos.empty:
    raise ValueError("El archivo no contiene ventanas.")

if datos["CHROM"].nunique() != 1:
    raise ValueError("Este script representa un único cromosoma.")

for columna in [
    "BIN_START", "BIN_END", "N_VARIANTS", "WEIGHTED_FST"
]:
    datos[columna] = pd.to_numeric(datos[columna], errors="raise")

datos = datos.sort_values("BIN_START").copy()

# Usar el punto medio de la ventana, expresado en megabases.
datos["POS_MB"] = (
    datos["BIN_START"] + datos["BIN_END"]
) / 2 / 1_000_000

fst = datos["WEIGHTED_FST"].to_numpy(dtype=float)
fst[~np.isfinite(fst)] = np.nan

if not np.isfinite(fst).any():
    raise ValueError("No hay estimaciones finitas de FST para graficar.")

# Extraer el FST ponderado global del registro.
texto = Path(REGISTRO).read_text(encoding="utf-8", errors="replace")

coincidencia = re.search(
    r"Weir and Cockerham weighted Fst estimate:\s*(\S+)",
    texto
)

if coincidencia is None:
    raise ValueError("No se encontró el FST ponderado en el registro.")

global_fst = float(coincidencia.group(1))

if not np.isfinite(global_fst):
    raise ValueError("El FST ponderado global no es finito.")

Path(RESUMEN).parent.mkdir(parents=True, exist_ok=True)
Path(RESUMEN).write_text(
    f"Comparacion\tFST_ponderado\n"
    f"nordicos_vs_mediterraneos\t{global_fst}\n",
    encoding="utf-8"
)

# Dibujar ambas variables con el mismo eje de posición.
fig, ejes = plt.subplots(
    2, 1, figsize=(13, 7), sharex=True,
    gridspec_kw={"height_ratios": [3, 1]}
)

ejes[0].plot(
    datos["POS_MB"], fst,
    color="#176B70", linewidth=1, marker=".", markersize=3
)

ejes[0].axhline(
    global_fst, color="#B4522D", linestyle="--",
    label=f"FST ponderado global = {global_fst:.4f}"
)

ejes[0].axhline(0, color="gray", linewidth=0.6)
ejes[0].set_ylabel("FST ponderado")
ejes[0].set_title(TITULO)
ejes[0].legend(frameon=False)

anchos_mb = (
    datos["BIN_END"] - datos["BIN_START"] + 1
) / 1_000_000

ejes[1].bar(
    datos["POS_MB"], datos["N_VARIANTS"],
    width=anchos_mb * 0.9,
    color="#82969A"
)

ejes[1].set_ylabel("N.º de SNPs")
ejes[1].set_xlabel("Posición en el cromosoma 14 (Mb)")

for eje in ejes:
    eje.spines["top"].set_visible(False)
    eje.spines["right"].set_visible(False)

Path(SALIDA).parent.mkdir(parents=True, exist_ok=True)
fig.tight_layout()
fig.savefig(SALIDA, dpi=300, bbox_inches="tight")
plt.close(fig)

print("FST ponderado global:", global_fst)
print("Gráfica guardada:", SALIDA)
print("Resumen guardado:", RESUMEN)
```

Ejecutamos:

```bash
python scripts/graficar_fst.py
```

## 10. Archivos finales

```text
11_FST/
├── grupos/
│   ├── nordicos.txt
│   ├── mediterraneos.txt
│   ├── composicion_grupos.tsv
│   └── resumen_grupos.tsv
├── resultados/
│   ├── nordicos_vs_mediterraneos.windowed.weir.fst
│   ├── nordicos_vs_mediterraneos.ejecucion.txt
│   ├── nordicos_vs_mediterraneos.log
│   └── FST_ponderado_global.txt
└── graficas/
    └── nordicos_vs_mediterraneos_FST.png
```

## 11. Interpretar la gráfica

### FST relativamente bajo

Indica poca diferenciación relativa entre los grupos en los sitios analizados.

### FST relativamente alto

Indica mayor diferenciación relativa. Puede reflejar diferencias de frecuencias alélicas asociadas con distintos procesos evolutivos.

**Un pico de FST no demuestra por sí solo selección positiva.** También puede relacionarse con deriva, historia demográfica, variación de diversidad dentro de los grupos o características del muestreo.

### Valores negativos

El estimador puede producir valores negativos por variación muestral.

No representan diferenciación biológica negativa. Los conservamos en la tabla y la gráfica para no ocultar el comportamiento del estimador.

### Número de variantes por ventana

Las ventanas con pocas variantes ofrecen menos información. Debemos revisar el panel inferior antes de interpretar picos aislados.

Las regiones sin una estimación disponible no equivalen a regiones con FST = 0.

## 12. Limitaciones

- Analizamos únicamente el cromosoma 14.
- Agrupamos países completos en dos conjuntos amplios.
- El número de individuos por país es desigual: los países más muestreados aportan más copias de alelos.
- Puede existir estructura genética dentro de cada grupo.
- Los filtros previos de profundidad, datos faltantes y MAF condicionan el conjunto de sitios analizado.
- No utilizaremos umbrales universales para declarar diferenciación “baja”, “moderada” o “alta”.
- La gráfica es descriptiva; los picos requieren análisis adicionales antes de atribuirlos a selección o barreras al flujo génico.

## Documentación

- [VCFtools: FST de Weir y Cockerham y análisis por ventanas](https://vcftools.github.io/man_latest.html)
- [Implementación del cálculo en VCFtools](https://github.com/vcftools/vcftools/blob/master/src/cpp/variant_file_output.cpp)
