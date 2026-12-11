# Flujo génico: análisis con TreeMix

## Objetivo

Explorar relaciones entre grupos de *Ixodes ricinus* definidos por países, comparar modelos de TreeMix y representar sus resultados.

El procedimiento incluye:

1. Preparar recuentos alélicos por país.
2. Ejecutar modelos con diferente número de aristas de migración.
3. Comparar sus log-verosimilitudes.
4. Graficar los modelos y sus residuos.
5. Evaluar qué modelos describen mejor los datos.

## 1. Archivos de partida y entorno

Utilizaremos:

```text
07_variantes_filtradas/chr14_filtrado.vcf.gz
08_matrices/metadata_chr14_107.txt
```

La metadata contiene:

```text
Archivo	ID_muestra	Pais
```

Partimos del VCF anterior al filtro HWE y al LD pruning.

Activamos el entorno del curso:

```bash
conda activate popgenomica
```

No instalaremos nuevos programas. Utilizaremos TreeMix y las bibliotecas de Python empleadas anteriormente.

Todos los comandos se ejecutan desde la carpeta principal del proyecto.

## 2. Agrupar las muestras por país

Cada país será un grupo:

| País de la metadata | Etiqueta de TreeMix |
|---|---|
| Belgium | Belgium |
| Czech Republic | Czech_Republic |
| Denmark | Denmark |
| Estonia | Estonia |
| Finland | Finland |
| France | France |
| Germany | Germany |
| Greece | Greece |
| Italy | Italy |
| Latvia | Latvia |
| Lithuania | Lithuania |
| Netherlands | Netherlands |
| Poland | Poland |
| Russia | Russia |
| Slovakia | Slovakia |
| Spain | Spain |
| Sweden | Sweden |
| Turkey | Turkey |
| UK | UK |

Los espacios se sustituyen por guiones bajos porque TreeMix utiliza espacios para separar las columnas.

**Los grupos representan países de muestreo, no poblaciones biológicas demostradas.**

Conservaremos todos los países presentes en el VCF y señalaremos aquellos representados por un único individuo.

## 3. Crear las carpetas

```bash
mkdir -p scripts 13_flujo_genico/treemix
```

| Carpeta | Contenido |
|---|---|
| `scripts` | Scripts de preparación y visualización. |
| `13_flujo_genico/treemix` | Entrada, informes y resultados de TreeMix. |

## 4. Preparar los recuentos alélicos por país

**Si ya existe `chr14_por_paises.treemix.gz` y comprobasteis su composición, no es necesario repetir este paso.**

Guardamos este script completo en:

```text
scripts/vcf_a_treemix.py
```

```python
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

import pysam

VCF = "07_variantes_filtradas/chr14_filtrado.vcf.gz"
METADATA = "08_matrices/metadata_chr14_107.txt"
CARPETA = Path("13_flujo_genico/treemix")

CARPETA.mkdir(parents=True, exist_ok=True)

SALIDA = CARPETA / "chr14_por_paises.treemix.gz"
SITIOS = CARPETA / "chr14_sitios_utilizados.tsv"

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

with pysam.VariantFile(VCF) as vcf:
    muestras = list(vcf.header.samples)

    faltantes = [m for m in muestras if m not in metadata]
    if faltantes:
        raise ValueError(
            "Falta metadata para: " + ", ".join(faltantes)
        )

    por_pais = defaultdict(list)

    for muestra in muestras:
        por_pais[metadata[muestra]["Pais"]].append(muestra)

    paises = sorted(por_pais)

    if len(paises) < 3:
        raise ValueError("Se necesitan al menos tres grupos.")

    etiquetas = {
        pais: re.sub(r"[^A-Za-z0-9_]", "_", pais)
        for pais in paises
    }

    if len(set(etiquetas.values())) != len(etiquetas):
        raise ValueError("Dos países producen la misma etiqueta.")

    with open(
        CARPETA / "resumen_paises.tsv",
        "w", encoding="utf-8", newline=""
    ) as archivo:
        escritor = csv.writer(archivo, delimiter="\t")
        escritor.writerow(["Pais", "Grupo_TreeMix", "N_individuos"])

        for pais in paises:
            n = len(por_pais[pais])
            escritor.writerow([pais, etiquetas[pais], n])
            print(f"{pais}: {n} individuos")
            if n == 1:
                print("AVISO: grupo representado por un único individuo.")

    with open(
        CARPETA / "muestras_por_pais.tsv",
        "w", encoding="utf-8", newline=""
    ) as archivo:
        escritor = csv.writer(archivo, delimiter="\t")
        escritor.writerow(
            ["Archivo", "ID_muestra", "Pais", "Grupo_TreeMix"]
        )

        for pais in paises:
            for muestra in por_pais[pais]:
                escritor.writerow([
                    muestra,
                    metadata[muestra]["ID_muestra"],
                    pais,
                    etiquetas[pais]
                ])

    leidos = 0
    conservados = 0
    ultima_posicion = 0

    with gzip.open(SALIDA, "wt", encoding="utf-8") as salida, \
         open(SITIOS, "w", encoding="utf-8") as sitios:

        salida.write(" ".join(etiquetas[p] for p in paises) + "\n")
        sitios.write("CHROM\tPOS\tREF\tALT\n")

        for variante in vcf:
            leidos += 1

            if variante.contig != "Iricinus_Scaffold_14":
                raise ValueError("Se encontró otro cromosoma.")

            if variante.pos < ultima_posicion:
                raise ValueError("El VCF no está ordenado.")

            ultima_posicion = variante.pos

            if len(variante.alleles) != 2:
                continue

            if any(
                alelo not in {"A", "C", "G", "T"}
                for alelo in variante.alleles
            ):
                continue

            recuentos = []

            for pais in paises:
                ref = 0
                alt = 0

                for muestra in por_pais[pais]:
                    gt = variante.samples[muestra].get("GT")

                    if gt is None or any(a is None for a in gt):
                        continue

                    if len(gt) != 2 or any(a not in (0, 1) for a in gt):
                        raise ValueError(
                            f"Genotipo inesperado: {muestra}, "
                            f"posición {variante.pos}"
                        )

                    ref += gt.count(0)
                    alt += gt.count(1)

                recuentos.append((ref, alt))

            if any(ref + alt == 0 for ref, alt in recuentos):
                continue

            if sum(ref for ref, alt in recuentos) == 0:
                continue

            if sum(alt for ref, alt in recuentos) == 0:
                continue

            salida.write(
                " ".join(f"{ref},{alt}" for ref, alt in recuentos)
                + "\n"
            )

            sitios.write(
                f"{variante.contig}\t{variante.pos}\t"
                f"{variante.ref}\t{variante.alts[0]}\n"
            )

            conservados += 1

if conservados == 0:
    raise ValueError("No quedaron SNPs para TreeMix.")

print("Individuos incluidos:", len(muestras))
print("Países incluidos:", len(paises))
print("Registros leídos:", leidos)
print("SNPs conservados:", conservados)
print("Entrada de TreeMix:", SALIDA)
```

Ejecutamos:

```bash
python scripts/vcf_a_treemix.py \
    > 13_flujo_genico/treemix/conversion.log 2>&1
```

Esperamos a que termine y consultamos:

```bash
cat 13_flujo_genico/treemix/conversion.log
```

El script cuenta copias de REF y ALT a partir de los genotipos, no de las lecturas.

Un genotipo faltante no se convierte en referencia. Excluimos el sitio si algún país no tiene ningún genotipo disponible.

## 5. Comprobar la entrada

Número de individuos por país:

```bash
cat 13_flujo_genico/treemix/resumen_paises.tsv
```

Correspondencia entre individuos y países:

```bash
head 13_flujo_genico/treemix/muestras_por_pais.tsv
```

Entrada de TreeMix:

```bash
gzip -cd 13_flujo_genico/treemix/chr14_por_paises.treemix.gz \
    | head -n 3
```

El formato es:

```text
Pais_A Pais_B Pais_C
8,2 4,6 0,10
6,4 2,8 1,9
```

Cada columna corresponde a un país y cada fila después de la cabecera a un SNP.

Los pares representan:

```text
copias_REF,copias_ALT
```

## 6. Modelos de TreeMix

En TreeMix, m es el número de aristas de migración permitidas.

| Modelo | Descripción |
|---|---|
| m = 0 | Árbol sin aristas de migración. |
| m = 1 | Grafo con una arista de migración. |
| m = 2–10 | Grafos con un número creciente de aristas. |

### Comando básico sin migración

```bash
treemix \
    -i 13_flujo_genico/treemix/chr14_por_paises.treemix.gz \
    -k 500 \
    -m 0 \
    -o 13_flujo_genico/treemix/chr14_paises_m0 \
    > 13_flujo_genico/treemix/chr14_paises_m0.log 2>&1
```

### Comando básico con una arista

```bash
treemix \
    -i 13_flujo_genico/treemix/chr14_por_paises.treemix.gz \
    -k 500 \
    -m 1 \
    -o 13_flujo_genico/treemix/chr14_paises_m1 \
    > 13_flujo_genico/treemix/chr14_paises_m1.log 2>&1
```

| Parámetro | Qué hace |
|---|---|
| `-i` | Lee los recuentos alélicos por país. |
| `-k 500` | Utiliza bloques de 500 SNPs para considerar su dependencia. |
| `-m` | Define el número de aristas de migración. |
| `-o` | Define el prefijo de salida. |

El bloque de 500 SNPs es una elección inicial de la práctica.

**En nuestro caso ya calculamos los modelos m = 0–10. No debemos repetirlos para hacer las gráficas.**

Si utilizamos varias ejecuciones por modelo, deben tener prefijos diferentes para conservar todas las soluciones.

## 7. Preparar la comparación de los resultados existentes

Para cada ejecución necesitamos archivos con el mismo prefijo:

```text
.llik
.vertices.gz
.edges.gz
.cov.gz
.modelcov.gz
```

Utilizaremos Python con `numpy` y `matplotlib`, ya empleados en las prácticas anteriores.

El script buscará los resultados dentro de:

```text
13_flujo_genico/treemix/comparacion
```

Incluidas sus subcarpetas.

Si tus modelos están directamente en `13_flujo_genico/treemix`, cambia `CARPETA` al principio del script.

No cambiaremos ni moveremos los archivos originales.

## 8. Crear el script de comparación y gráficas

Guarda el siguiente script completo en:

```text
scripts/resumir_graficar_treemix.py
```

```from pathlib import Path
from collections import defaultdict
import csv
import gzip
import math

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Carpeta donde están los resultados existentes de TreeMix.
CARPETA = Path("13_flujo_genico/treemix")

# Carpeta para tablas y gráficas.
SALIDA = CARPETA / "resumen_graficas"
SALIDA.mkdir(parents=True, exist_ok=True)


def guardar_tabla(nombre, columnas, filas):
    with open(
        SALIDA / nombre, "w", encoding="utf-8", newline=""
    ) as archivo:
        escritor = csv.writer(archivo, delimiter="\t")
        escritor.writerow(columnas)
        escritor.writerows(filas)


def leer_llik(archivo):
    valores = []

    for linea in archivo.read_text().splitlines():
        campos = linea.split()

        if len(campos) < 7:
            continue

        try:
            m = int(campos[3])
            ln = float(campos[6])
        except ValueError:
            continue

        if math.isfinite(ln):
            valores.append((m, ln))

    if not valores:
        raise ValueError(f"No se pudo leer ln(L): {archivo}")

    # Tomar el ajuste final, no el árbol inicial de la ejecución.
    m, ln = valores[-1]

    return {
        "m": m,
        "lnL": ln,
        "prefijo": str(archivo)[:-5],
    }


def leer_covarianza(archivo):
    with gzip.open(archivo, "rt") as entrada:
        lineas = [
            linea.split()
            for linea in entrada
            if linea.strip()
        ]

    if not lineas:
        raise ValueError(f"Archivo vacío: {archivo}")

    nombres = lineas[0]
    filas = lineas[1:]

    if len(filas) != len(nombres):
        raise ValueError(f"Dimensiones inesperadas: {archivo}")

    matriz = {}

    for fila in filas:
        if len(fila) != len(nombres) + 1:
            raise ValueError(f"Fila inesperada: {archivo}")

        if fila[0] in matriz:
            raise ValueError(f"País duplicado en: {archivo}")

        matriz[fila[0]] = dict(
            zip(nombres, map(float, fila[1:]))
        )

    orden = sorted(nombres)

    if set(matriz) != set(orden):
        raise ValueError(f"Nombres incompatibles: {archivo}")

    datos = np.array([
        [matriz[a][b] for b in orden]
        for a in orden
    ])

    if not np.isfinite(datos).all():
        raise ValueError(f"Covarianzas no finitas: {archivo}")

    return orden, datos


def graficar_grafo(prefijo, m):
    with gzip.open(prefijo + ".vertices.gz", "rt") as entrada:
        vertices = {}

        for linea in entrada:
            campos = linea.split()

            if campos:
                vertices[campos[0]] = campos

    with gzip.open(prefijo + ".edges.gz", "rt") as entrada:
        aristas = [
            linea.split()
            for linea in entrada
            if linea.strip()
        ]

    if not vertices or not aristas:
        raise ValueError("Archivo de nodos o aristas vacío.")

    if any(len(campos) < 5 for campos in vertices.values()):
        raise ValueError("Formato de nodos inesperado.")

    if any(len(arista) < 5 for arista in aristas):
        raise ValueError("Formato de aristas inesperado.")

    hijos = defaultdict(list)
    padres = {}

    # Construir el árbol base sin las aristas de migración.
    for arista in aristas:
        if arista[4] != "MIG":
            padre, hijo = arista[:2]
            hijos[padre].append(hijo)

            if hijo in padres:
                raise ValueError(
                    "Más de un padre en el árbol base."
                )

            padres[hijo] = padre

    raices = [
        nodo for nodo in vertices
        if nodo not in padres
    ]

    if len(raices) != 1:
        raise ValueError("No se identifica una raíz única.")

    posiciones = {}
    hojas = []
    visitando = set()

    def colocar(nodo, profundidad):
        if nodo in visitando:
            raise ValueError("Se detectó un ciclo.")

        visitando.add(nodo)
        descendientes = hijos.get(nodo, [])

        if descendientes:
            for hijo in descendientes:
                colocar(hijo, profundidad + 1)

            y = np.mean([
                posiciones[hijo][1]
                for hijo in descendientes
            ])
        else:
            y = len(hojas)
            hojas.append(nodo)

        posiciones[nodo] = (profundidad, y)
        visitando.remove(nodo)

    colocar(raices[0], 0)

    if len(posiciones) != len(vertices):
        raise ValueError("Hay nodos desconectados.")

    fig, ax = plt.subplots(
        figsize=(13, max(7, len(hojas) * 0.35))
    )

    for arista in aristas:
        origen, destino = arista[:2]
        x1, y1 = posiciones[origen]
        x2, y2 = posiciones[destino]

        if arista[4] == "MIG":
            peso = float(arista[3])

            ax.annotate(
                "",
                xy=(x2, y2),
                xytext=(x1, y1),
                arrowprops={
                    "arrowstyle": "->",
                    "color": "#C45425",
                    "linewidth": 1.4,
                    "connectionstyle": "arc3,rad=0.15",
                },
            )

            ax.text(
                (x1 + x2) / 2,
                (y1 + y2) / 2,
                f"{peso:.2f}",
                color="#C45425",
                fontsize=8,
            )
        else:
            ax.plot(
                [x1, x2],
                [y1, y2],
                color="#244B52",
                linewidth=1,
            )

    for nodo, campos in vertices.items():
        if campos[4] == "TIP":
            x, y = posiciones[nodo]

            ax.text(
                x + 0.12,
                y,
                campos[1],
                va="center",
                fontsize=9,
            )

    ax.set_title(
        f"TreeMix: m = {m}\n"
        "Esquema topológico; etiquetas naranjas = pesos de mezcla"
    )

    ax.set_xlim(
        -0.5,
        max(x for x, y in posiciones.values()) + 4,
    )
    ax.set_ylim(-1, len(hojas))
    ax.axis("off")

    fig.tight_layout()
    fig.savefig(
        SALIDA / f"grafo_m{m}.png",
        dpi=250,
    )
    plt.close(fig)


# ------------------------------------------------------------
# 1. Encontrar y leer las ejecuciones existentes.
# ------------------------------------------------------------

archivos = sorted(CARPETA.rglob("*.llik"))

if not archivos:
    raise ValueError(
        f"No se encontraron archivos .llik en: {CARPETA}\n"
        "Ejecuta el script desde la carpeta principal del proyecto."
    )

print("Archivos .llik encontrados:", len(archivos))

resultados = [leer_llik(archivo) for archivo in archivos]
resultados = [
    resultado for resultado in resultados
    if 0 <= resultado["m"] <= 10
]

por_m = defaultdict(list)

for resultado in resultados:
    por_m[resultado["m"]].append(resultado)

faltan = sorted(set(range(11)) - set(por_m))

if faltan:
    raise ValueError(
        f"Faltan resultados para estos valores de m: {faltan}"
    )

for m in range(11):
    print(f"m = {m}: {len(por_m[m])} ejecuciones")

guardar_tabla(
    "ejecuciones_LnL.tsv",
    ["m", "lnL", "Prefijo"],
    [
        [r["m"], r["lnL"], r["prefijo"]]
        for r in sorted(
            resultados,
            key=lambda r: (r["m"], r["prefijo"]),
        )
    ],
)


# ------------------------------------------------------------
# 2. Resumir cada modelo y seleccionar su mejor ejecución.
# ------------------------------------------------------------

resumen = []
mejores = {}

for m in range(11):
    valores = np.array([
        resultado["lnL"]
        for resultado in por_m[m]
    ])

    sd = (
        valores.std(ddof=1)
        if len(valores) > 1
        else np.nan
    )

    resumen.append({
        "m": m,
        "n": len(valores),
        "media": valores.mean(),
        "sd": sd,
        "maximo": valores.max(),
    })

    mejores[m] = max(
        por_m[m],
        key=lambda resultado: resultado["lnL"],
    )

medias = np.array([fila["media"] for fila in resumen])
desviaciones = np.array([fila["sd"] for fila in resumen])
incrementos = np.r_[np.nan, np.diff(medias)]

# Indicador descriptivo: no ejecuta OptM ni produce valores p.
delta = np.full(11, np.nan)

for m in range(1, 10):
    if np.isfinite(desviaciones[m]) and desviaciones[m] > 0:
        delta[m] = abs(
            medias[m + 1]
            - 2 * medias[m]
            + medias[m - 1]
        ) / desviaciones[m]

guardar_tabla(
    "resumen_modelos.tsv",
    [
        "m",
        "N_ejecuciones",
        "Media_lnL",
        "SD_lnL",
        "Max_lnL",
        "Incremento_media",
        "Curvatura_normalizada",
    ],
    [
        [
            fila["m"],
            fila["n"],
            fila["media"],
            fila["sd"],
            fila["maximo"],
            incrementos[fila["m"]],
            delta[fila["m"]],
        ]
        for fila in resumen
    ],
)

guardar_tabla(
    "mejor_ejecucion_por_m.tsv",
    ["m", "lnL", "Prefijo"],
    [
        [m, mejores[m]["lnL"], mejores[m]["prefijo"]]
        for m in range(11)
    ],
)


# ------------------------------------------------------------
# 3. Graficar ln(L), sus incrementos y la curvatura.
# ------------------------------------------------------------

fig, ejes = plt.subplots(3, 1, figsize=(10, 11))

ejes[0].plot(
    range(11),
    medias,
    "o-",
    color="#176B70",
)

validas = np.isfinite(desviaciones)

ejes[0].errorbar(
    np.arange(11)[validas],
    medias[validas],
    yerr=desviaciones[validas],
    fmt="none",
    capsize=3,
    color="#176B70",
)

for resultado in resultados:
    ejes[0].scatter(
        resultado["m"],
        resultado["lnL"],
        s=12,
        color="gray",
        alpha=0.5,
    )

ejes[0].set_ylabel("ln(L)")
ejes[0].set_title(
    "Media y desviación estándar entre ejecuciones"
)

ejes[1].plot(
    range(1, 11),
    incrementos[1:],
    "o-",
    color="#B4522D",
)

ejes[1].axhline(
    0,
    color="gray",
    linewidth=0.7,
)

ejes[1].set_ylabel(
    "Incremento de la media de ln(L)"
)

if np.isfinite(delta).any():
    ejes[2].plot(
        range(11),
        delta,
        "o-",
        color="#544A87",
    )
else:
    ejes[2].text(
        0.5,
        0.5,
        "No calculable: faltan réplicas "
        "o la desviación es cero",
        ha="center",
        transform=ejes[2].transAxes,
    )

ejes[2].set_ylabel("Curvatura normalizada")
ejes[2].set_title(
    "Indicador descriptivo; no es un test de significación"
)

for eje in ejes:
    eje.set_xticks(range(11))
    eje.set_xlabel("Número de aristas de migración (m)")
    eje.spines["top"].set_visible(False)
    eje.spines["right"].set_visible(False)

fig.tight_layout()
fig.savefig(
    SALIDA / "comparacion_LnL.png",
    dpi=300,
)
plt.close(fig)


# ------------------------------------------------------------
# 4. Calcular y graficar residuos.
# ------------------------------------------------------------

residuos = {}
rmse = []
orden_comun = None

for m in range(11):
    prefijo = mejores[m]["prefijo"]

    nombres, observada = leer_covarianza(
        prefijo + ".cov.gz"
    )

    nombres_modelo, predicha = leer_covarianza(
        prefijo + ".modelcov.gz"
    )

    if nombres != nombres_modelo:
        raise ValueError(
            f"Países incompatibles entre matrices: {prefijo}"
        )

    if orden_comun is None:
        orden_comun = nombres
    elif orden_comun != nombres:
        raise ValueError(
            "Los modelos no contienen los mismos países."
        )

    residuo = observada - predicha
    residuos[m] = residuo

    pares = residuo[
        np.triu_indices(len(nombres), k=1)
    ]

    rmse.append([
        m,
        np.sqrt(np.mean(pares ** 2)),
    ])

# Utilizar la misma escala de colores para todos los modelos.
limite = max(
    np.max(np.abs(residuo))
    for residuo in residuos.values()
)
limite = max(limite, 1e-12)

for m, residuo in residuos.items():
    fig, ax = plt.subplots(figsize=(11, 10))

    imagen = ax.imshow(
        residuo,
        cmap="RdBu_r",
        vmin=-limite,
        vmax=limite,
    )

    ax.set_xticks(range(len(orden_comun)))
    ax.set_yticks(range(len(orden_comun)))

    ax.set_xticklabels(
        orden_comun,
        rotation=90,
        fontsize=8,
    )

    ax.set_yticklabels(
        orden_comun,
        fontsize=8,
    )

    ax.set_title(
        f"Covarianza observada − predicha; m = {m}"
    )

    fig.colorbar(
        imagen,
        ax=ax,
        label="Residuo de covarianza",
    )

    fig.tight_layout()
    fig.savefig(
        SALIDA / f"residuos_m{m}.png",
        dpi=250,
    )
    plt.close(fig)

guardar_tabla(
    "residuos_RMSE.tsv",
    ["m", "RMSE_fuera_diagonal"],
    rmse,
)


# ------------------------------------------------------------
# 5. Dibujar los grafos.
# ------------------------------------------------------------

errores = []

for m in range(11):
    try:
        graficar_grafo(
            mejores[m]["prefijo"],
            m,
        )
    except Exception as error:
        errores.append(f"m={m}: {error}")

if errores:
    archivo_errores = SALIDA / "errores_grafos.txt"

    archivo_errores.write_text(
        "\n".join(errores),
        encoding="utf-8",
    )

    print(
        "Algunos grafos no pudieron dibujarse. "
        "Consulta:",
        archivo_errores,
    )

print("Resultados guardados en:", SALIDA)
print("No se han ejecutado nuevos modelos de TreeMix.")
print(
    "Los grafos son esquemas topológicos: "
    "sus distancias no representan deriva ni tiempo."
)
```

## 9. Ejecutar la comparación y visualización

```bash
python scripts/resumir_graficar_treemix.py
```

El script:

- No vuelve a ejecutar TreeMix.
- No modifica sus resultados originales.
- No instala programas.
- Busca todos los archivos `.llik` dentro de `CARPETA`.
- Considera las ejecuciones encontradas como réplicas del mismo conjunto de datos.

**No debemos mezclar en esa carpeta análisis con diferentes países, filtros, raíces o tamaños de bloque.**

## 10. Consultar los archivos generados

Se guardan en:

```text
13_flujo_genico/treemix/comparacion/resumen_graficas/
```

| Archivo | Contenido |
|---|---|
| `ejecuciones_LnL.tsv` | ln(L) de cada ejecución encontrada. |
| `resumen_modelos.tsv` | Media, desviación e incremento de ln(L). |
| `mejor_ejecucion_por_m.tsv` | Ejecución con mayor ln(L) dentro de cada m. |
| `comparacion_LnL.png` | Curvas de ajuste. |
| `grafo_m0.png` … `grafo_m10.png` | Grafos de los mejores ajustes encontrados. |
| `residuos_m0.png` … `residuos_m10.png` | Residuos con la misma escala de colores. |
| `residuos_RMSE.tsv` | Magnitud resumida de los residuos entre países. |

Los grafos son esquemas topológicos: sus distancias horizontales no representan tiempo ni cantidades de deriva.

Las etiquetas naranjas muestran los pesos de mezcla estimados por TreeMix.

## 11. Comparar y seleccionar los modelos

### Log-verosimilitud: ln(L)

Una ln(L) mayor indica un mejor ajuste bajo la aproximación del programa.

Añadir aristas aumenta la flexibilidad del modelo, por lo que **no elegiremos automáticamente m = 10 por tener mayor ln(L)**.

Observaremos dónde comienza a reducirse la mejora al añadir una arista.

Si ln(L) disminuye al aumentar m, las búsquedas pueden haber encontrado soluciones diferentes o ajustes subóptimos.

### Variación entre ejecuciones

El resumen indica cuántas ejecuciones hay por m y su desviación estándar.

Una variación elevada puede señalar inestabilidad de la búsqueda.

Si solo hay una ejecución por modelo, podemos graficar ln(L), grafos y residuos, pero no evaluar la estabilidad entre réplicas.

### Curvatura normalizada

Cuando existen réplicas con desviación estándar mayor que cero, el script calcula:

```text
|L̄(m+1) − 2L̄(m) + L̄(m−1)| / SD[L(m)]
```

Este indicador resume un cambio de pendiente relativo a la variación entre ejecuciones.

**Es descriptivo: no estamos ejecutando OptM ni obteniendo valores p.**

No se calcula para m = 0 ni m = 10 porque falta uno de los modelos vecinos.

Tampoco se calcula si no hay réplicas o si su desviación es cero. No añadiremos variación artificial para forzar el resultado.

### Residuos

El residuo es:

```text
Covarianza observada − covarianza predicha
```

| Residuo | Interpretación |
|---|---|
| Positivo | El modelo predice menos covarianza de la observada. |
| Negativo | El modelo predice más covarianza de la observada. |
| Cercano a cero | El modelo reproduce aproximadamente esa covarianza. |

Un residuo positivo puede señalar afinidad genética no explicada por el modelo. No demuestra por sí solo migración directa.

El RMSE resume la magnitud de los residuos fuera de la diagonal. Un valor menor indica residuos menores, pero no penaliza la complejidad.

### Elección de un modelo de trabajo

Consideraremos conjuntamente:

1. La curva de ln(L) y sus ganancias.
2. La estabilidad entre ejecuciones.
3. Los residuos que permanecen.
4. La estabilidad e interpretación de las aristas.
5. La conveniencia de explicar los datos con un modelo relativamente sencillo.

El script selecciona una ejecución para dibujar cada m. **No selecciona automáticamente el mejor número de aristas.**

Si varios modelos reciben apoyo parecido, presentaremos esa incertidumbre.

### ¿Es una prueba clásica de razón de verosimilitud?

No aplicaremos automáticamente un test chi-cuadrado a:

```text
2 × [ln(L del modelo complejo) − ln(L del modelo simple)]
```

TreeMix utiliza una aproximación compuesta de verosimilitud y los modelos de mezcla no cumplen automáticamente las condiciones de una prueba clásica.

Estas comparaciones permiten explorar modelos. No prueban que hayan ocurrido exactamente m eventos históricos.

## 12. Interpretación y limitaciones

- Cada grupo representa un país de muestreo.
- Los países con pocos individuos tienen frecuencias alélicas menos precisas.
- Un país puede contener varias poblaciones biológicas.
- Solo analizamos el cromosoma 14.
- Los filtros previos condicionan los sitios incluidos.
- El bloque de 500 SNPs es una elección inicial.
- No hemos especificado una raíz biológicamente justificada con `-root`.
- No interpretaremos la dirección de las flechas como una dirección histórica demostrada.
- Una arista no demuestra por sí sola un evento concreto de flujo génico.

Las conclusiones requieren evaluar la sensibilidad al muestreo, enraizamiento y tamaño de bloque, además de contrastar los resultados con otras evidencias.

## Documentación

- [Manual de TreeMix](https://gensoft.pasteur.fr/docs/treemix/1.13/treemix_manual.pdf)
- [Tutorial del autor](https://github.com/joepickrell/pophistory-tutorial)
- [Funciones de referencia para visualizar TreeMix](https://github.com/joepickrell/pophistory-tutorial/blob/master/example2/plotting_funcs.R)
- [Selección del número de aristas con OptM: contexto metodológico](https://academic.oup.com/biomethods/article/6/1/bpab017/6371180)
