## Comparar y graficar los modelos ya calculados

Utilizaremos los resultados existentes para:

- Comparar la log-verosimilitud, ln(L).
- Evaluar la variación entre ejecuciones.
- Representar la mejora al añadir aristas.
- Dibujar los grafos y sus residuos.

No volveremos a ejecutar TreeMix.

### 1. Archivos necesarios

El script buscará resultados dentro de:

```text
13_flujo_genico/treemix/comparacion
```

Incluidas sus subcarpetas `base` y `modelos`.

Para cada ejecución necesita archivos con el mismo prefijo:

```text
.llik
.vertices.gz
.edges.gz
.cov.gz
.modelcov.gz
```

Si los resultados están en otra carpeta, cambia únicamente `CARPETA` al principio del script.

### 2. Crear el script de comparación y visualización

Guarda el siguiente código completo en:

```text
scripts/resumir_graficar_treemix.py
```

```python
from pathlib import Path
from collections import defaultdict
import csv
import gzip
import math

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Cambiar esta ruta si los resultados están en otra carpeta.
CARPETA = Path("13_flujo_genico/treemix/comparacion")
SALIDA = CARPETA / "resumen_graficas"
SALIDA.mkdir(parents=True, exist_ok=True)


def guardar_tabla(nombre, columnas, filas):
    with open(SALIDA / nombre, "w", encoding="utf-8", newline="") as f:
        escritor = csv.writer(f, delimiter="\t")
        escritor.writerow(columnas)
        escritor.writerows(filas)


def leer_llik(archivo):
    # TreeMix escribe m en la columna 4 y ln(L) en la 7.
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

    # Conservar el ajuste final, no el árbol inicial de esa ejecución.
    m, ln = valores[-1]
    return {
        "m": m,
        "lnL": ln,
        "prefijo": str(archivo)[:-5]
    }


def leer_covarianza(archivo):
    with gzip.open(archivo, "rt") as f:
        lineas = [linea.split() for linea in f if linea.strip()]

    nombres = lineas[0]
    filas = lineas[1:]

    # Formato habitual: cabecera con países y filas con nombre + valores.
    if len(filas) != len(nombres):
        raise ValueError(f"Dimensiones inesperadas: {archivo}")

    matriz = {}
    for fila in filas:
        if len(fila) != len(nombres) + 1:
            raise ValueError(f"Fila de covarianza inesperada: {archivo}")
        matriz[fila[0]] = dict(zip(nombres, map(float, fila[1:])))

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
    # Representación topológica: las distancias horizontales NO son deriva.
    with gzip.open(prefijo + ".vertices.gz", "rt") as f:
        vertices = {
            campos[0]: campos
            for linea in f
            if (campos := linea.split())
        }

    with gzip.open(prefijo + ".edges.gz", "rt") as f:
        aristas = [
            linea.split() for linea in f if linea.strip()
        ]

    hijos = defaultdict(list)
    padres = {}

    for arista in aristas:
        if arista[4] != "MIG":
            padre, hijo = arista[:2]
            hijos[padre].append(hijo)
            if hijo in padres:
                raise ValueError("Más de un padre en el árbol base.")
            padres[hijo] = padre

    raices = [v for v in vertices if v not in padres]
    if len(raices) != 1:
        raise ValueError(f"No se identifica una raíz única: {prefijo}")

    posiciones = {}
    hojas = []
    visitando = set()

    def colocar(nodo, profundidad):
        if nodo in visitando:
            raise ValueError("Se detectó un ciclo en el árbol base.")
        visitando.add(nodo)

        descendientes = hijos.get(nodo, [])
        if descendientes:
            for hijo in descendientes:
                colocar(hijo, profundidad + 1)
            y = np.mean([posiciones[h][1] for h in descendientes])
        else:
            y = len(hojas)
            hojas.append(nodo)

        posiciones[nodo] = (profundidad, y)
        visitando.remove(nodo)

    colocar(raices[0], 0)

    if len(posiciones) != len(vertices):
        raise ValueError(f"Hay nodos desconectados: {prefijo}")

    fig, ax = plt.subplots(figsize=(13, max(7, len(hojas) * 0.35)))

    for arista in aristas:
        origen, destino = arista[:2]
        x1, y1 = posiciones[origen]
        x2, y2 = posiciones[destino]

        if arista[4] == "MIG":
            peso = float(arista[3])
            ax.annotate(
                "",
                xy=(x2, y2), xytext=(x1, y1),
                arrowprops={
                    "arrowstyle": "->",
                    "color": "#C45425",
                    "linewidth": 1.4,
                    "connectionstyle": "arc3,rad=0.15"
                }
            )
            ax.text(
                (x1 + x2) / 2,
                (y1 + y2) / 2,
                f"{peso:.2f}",
                color="#C45425", fontsize=8
            )
        else:
            ax.plot([x1, x2], [y1, y2], color="#244B52", linewidth=1)

    for nodo, campos in vertices.items():
        if campos[4] == "TIP":
            x, y = posiciones[nodo]
            ax.text(x + 0.12, y, campos[1], va="center", fontsize=9)

    ax.set_title(
        f"TreeMix: m = {m}\n"
        "Esquema topológico; números naranjas = pesos de mezcla"
    )
    ax.set_xlim(
        -0.5, max(x for x, y in posiciones.values()) + 4
    )
    ax.set_ylim(-1, len(hojas))
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(SALIDA / f"grafo_m{m}.png", dpi=250)
    plt.close(fig)


# 1. Leer todas las ejecuciones disponibles.
archivos = sorted(CARPETA.rglob("*.llik"))
if not archivos:
    raise ValueError("No se encontraron archivos .llik. Revisa CARPETA.")

resultados = [leer_llik(f) for f in archivos]
resultados = [r for r in resultados if 0 <= r["m"] <= 10]

por_m = defaultdict(list)
for resultado in resultados:
    por_m[resultado["m"]].append(resultado)

faltan = sorted(set(range(11)) - set(por_m))
if faltan:
    raise ValueError(f"Faltan resultados para estos valores de m: {faltan}")

guardar_tabla(
    "ejecuciones_LnL.tsv",
    ["m", "lnL", "Prefijo"],
    [
        [r["m"], r["lnL"], r["prefijo"]]
        for r in sorted(resultados, key=lambda r: (r["m"], r["prefijo"]))
    ]
)

# 2. Resumen de las ejecuciones de cada modelo.
resumen = []
mejores = {}

for m in range(11):
    valores = np.array([r["lnL"] for r in por_m[m]])
    media = valores.mean()
    sd = valores.std(ddof=1) if len(valores) > 1 else np.nan

    resumen.append({
        "m": m,
        "n": len(valores),
        "media": media,
        "sd": sd,
        "maximo": valores.max()
    })

    mejores[m] = max(por_m[m], key=lambda r: r["lnL"])

medias = np.array([r["media"] for r in resumen])
desviaciones = np.array([r["sd"] for r in resumen])
incrementos = np.r_[np.nan, np.diff(medias)]

# Indicador descriptivo de curvatura normalizada.
# No es una ejecución del paquete OptM ni produce valores p.
delta = np.full(11, np.nan)

for m in range(1, 10):
    if np.isfinite(desviaciones[m]) and desviaciones[m] > 0:
        delta[m] = abs(
            medias[m + 1] - 2 * medias[m] + medias[m - 1]
        ) / desviaciones[m]

guardar_tabla(
    "resumen_modelos.tsv",
    ["m", "N_ejecuciones", "Media_lnL", "SD_lnL",
     "Max_lnL", "Incremento_media", "Curvatura_normalizada"],
    [
        [r["m"], r["n"], r["media"], r["sd"], r["maximo"],
         incrementos[r["m"]], delta[r["m"]]]
        for r in resumen
    ]
)

guardar_tabla(
    "mejor_ejecucion_por_m.tsv",
    ["m", "lnL", "Prefijo"],
    [[m, mejores[m]["lnL"], mejores[m]["prefijo"]] for m in range(11)]
)

# 3. Curvas de ajuste.
fig, ejes = plt.subplots(3, 1, figsize=(10, 11))

ejes[0].plot(range(11), medias, "o-", color="#176B70")
validas = np.isfinite(desviaciones)
ejes[0].errorbar(
    np.arange(11)[validas], medias[validas],
    yerr=desviaciones[validas],
    fmt="none", capsize=3, color="#176B70"
)

for r in resultados:
    ejes[0].scatter(r["m"], r["lnL"], s=12, color="gray", alpha=0.5)

ejes[0].set_ylabel("ln(L)")
ejes[0].set_title("Media y desviación estándar entre ejecuciones")

ejes[1].plot(range(1, 11), incrementos[1:], "o-", color="#B4522D")
ejes[1].axhline(0, color="gray", linewidth=0.7)
ejes[1].set_ylabel("Incremento de la media de ln(L)")

if np.isfinite(delta).any():
    ejes[2].plot(range(11), delta, "o-", color="#544A87")
else:
    ejes[2].text(
        0.5, 0.5,
        "No calculable: faltan réplicas o la desviación es cero",
        ha="center", transform=ejes[2].transAxes
    )

ejes[2].set_ylabel("Curvatura normalizada")
ejes[2].set_title("Indicador descriptivo; no es un test de significación")

for eje in ejes:
    eje.set_xticks(range(11))
    eje.set_xlabel("Número de aristas de migración (m)")
    eje.spines["top"].set_visible(False)
    eje.spines["right"].set_visible(False)

fig.tight_layout()
fig.savefig(SALIDA / "comparacion_LnL.png", dpi=300)
plt.close(fig)

# 4. Residuos del mejor ajuste encontrado para cada m.
residuos = {}
rmse = []
orden_comun = None

for m in range(11):
    prefijo = mejores[m]["prefijo"]

    nombres, observada = leer_covarianza(prefijo + ".cov.gz")
    nombres_modelo, predicha = leer_covarianza(
        prefijo + ".modelcov.gz"
    )

    if nombres != nombres_modelo:
        raise ValueError("Los países no coinciden entre las covarianzas.")

    if orden_comun is None:
        orden_comun = nombres
    elif orden_comun != nombres:
        raise ValueError("Los modelos no contienen los mismos países.")

    residuo = observada - predicha
    residuos[m] = residuo

    # Resumir solo pares de países, excluyendo la diagonal.
    pares = residuo[np.triu_indices(len(nombres), k=1)]
    rmse.append([m, np.sqrt(np.mean(pares ** 2))])

# Una escala común permite comparar colores entre modelos.
limite = max(np.max(np.abs(r)) for r in residuos.values())
limite = max(limite, 1e-12)

for m, residuo in residuos.items():
    fig, ax = plt.subplots(figsize=(11, 10))
    imagen = ax.imshow(
        residuo, cmap="RdBu_r", vmin=-limite, vmax=limite
    )

    ax.set_xticks(range(len(orden_comun)))
    ax.set_yticks(range(len(orden_comun)))
    ax.set_xticklabels(orden_comun, rotation=90, fontsize=8)
    ax.set_yticklabels(orden_comun, fontsize=8)
    ax.set_title(f"Residuos: covarianza observada − predicha; m = {m}")
    fig.colorbar(imagen, ax=ax, label="Residuo de covarianza")
    fig.tight_layout()
    fig.savefig(SALIDA / f"residuos_m{m}.png", dpi=250)
    plt.close(fig)

guardar_tabla(
    "residuos_RMSE.tsv",
    ["m", "RMSE_fuera_diagonal"], rmse
)

# 5. Grafos: cada archivo se procesa por separado.
errores_grafo = []

for m in range(11):
    try:
        graficar_grafo(mejores[m]["prefijo"], m)
    except Exception as error:
        errores_grafo.append(f"m={m}: {error}")

if errores_grafo:
    (SALIDA / "errores_grafos.txt").write_text(
        "\n".join(errores_grafo), encoding="utf-8"
    )
    print("Algunos grafos no pudieron dibujarse; revisa errores_grafos.txt.")

print("Resultados guardados en:", SALIDA)
print("No se han ejecutado nuevos modelos de TreeMix.")
```

### 3. Ejecutar

Desde la carpeta principal del proyecto:

```bash
python scripts/resumir_graficar_treemix.py
```

El script no modifica los resultados originales y no vuelve a ejecutar TreeMix.

### 4. Resultados generados

Se guardan en:

```text
13_flujo_genico/treemix/comparacion/resumen_graficas/
```

| Archivo | Contenido |
|---|---|
| `ejecuciones_LnL.tsv` | ln(L) de todas las ejecuciones encontradas. |
| `resumen_modelos.tsv` | Media, desviación e incremento de ln(L) por m. |
| `mejor_ejecucion_por_m.tsv` | Ejecución con mayor ln(L) dentro de cada m. |
| `comparacion_LnL.png` | Curvas de ajuste e indicador de curvatura. |
| `grafo_m0.png` … `grafo_m10.png` | Esquemas de los grafos. |
| `residuos_m0.png` … `residuos_m10.png` | Mapas de residuos con la misma escala de colores. |
| `residuos_RMSE.tsv` | Magnitud resumida de los residuos entre países. |

Los grafos se representan como **esquemas topológicos**. Las distancias horizontales no representan tiempo ni cantidades de deriva.

Las flechas representan las aristas registradas por TreeMix. Sus etiquetas son los pesos de mezcla estimados.

### 5. Comparar ln(L)

Una ln(L) mayor indica un mejor ajuste a los datos bajo la aproximación del programa.

Sin embargo, añadir aristas generalmente aumenta la flexibilidad del modelo. Por eso no elegimos automáticamente m = 10.

Buscamos:

- Dónde comienza a reducirse la ganancia de ajuste.
- Si las ejecuciones de un mismo m producen resultados semejantes.
- Si las nuevas aristas explican residuos importantes.
- Si las conexiones son estables y biológicamente plausibles.

Si la ln(L) disminuye al añadir aristas, puede indicar que las búsquedas encontraron soluciones diferentes o ajustes subóptimos. No debemos ocultar esas diferencias.

### 6. Indicador de curvatura

Cuando hay varias ejecuciones y su desviación estándar es mayor que cero, el script calcula:

```text
|L̄(m+1) − 2L̄(m) + L̄(m−1)| / SD[L(m)]
```

Es un indicador descriptivo del cambio de pendiente, normalizado por la variación entre ejecuciones.

**No estamos ejecutando OptM y no obtenemos valores p.**

No se calcula para los extremos m = 0 y m = 10 porque falta uno de los modelos vecinos.

Si solo hay una ejecución por m, o todas las ejecuciones de un m tienen idéntica ln(L), el indicador no puede calcularse. Las curvas de ln(L), grafos y residuos sí pueden generarse.

No añadiremos variación artificial para forzar este cálculo.

### 7. Interpretar los residuos

El residuo es:

```text
Covarianza observada − covarianza predicha por el modelo
```

| Residuo | Interpretación |
|---|---|
| Positivo | El modelo predice menos covarianza de la observada entre esos países. |
| Negativo | El modelo predice más covarianza de la observada. |
| Cercano a cero | El modelo reproduce aproximadamente esa covarianza. |

Un residuo positivo puede señalar afinidad genética que el modelo no explica bien. No demuestra por sí solo migración directa.

El RMSE resume la magnitud de los residuos entre países. Un valor menor indica residuos menores, pero no penaliza la complejidad del modelo.

### 8. ¿Cómo elegir el modelo?

No existe aquí un único “test de ln(L)” que demuestre el número verdadero de migraciones.

Seleccionaremos un modelo de trabajo considerando conjuntamente:

1. La curva de ln(L) y sus ganancias.
2. La estabilidad entre ejecuciones.
3. Los residuos que permanecen.
4. La estabilidad de las aristas y su interpretación biológica.
5. La conveniencia de explicar los datos con un modelo relativamente sencillo.

La ejecución con mayor ln(L) dentro de cada m se utiliza para dibujar ese modelo. **Eso no significa que el script haya seleccionado el mejor m.**

Si varios modelos reciben apoyo parecido, presentaremos esa incertidumbre.

### 9. Lo que no debemos hacer

No aplicaremos automáticamente un test chi-cuadrado a:

```text
2 × [ln(L del modelo complejo) − ln(L del modelo simple)]
```

TreeMix utiliza una aproximación compuesta de verosimilitud y los modelos de mezcla no cumplen automáticamente las condiciones de una prueba clásica.

Tampoco interpretaremos las direcciones de las flechas como direcciones históricas demostradas sin justificar el enraizamiento.

Estos resultados corresponden al cromosoma 14 y a grupos definidos por países, algunos con tamaños muestrales muy pequeños.

### Documentación

- [Manual de TreeMix](https://gensoft.pasteur.fr/docs/treemix/1.13/treemix_manual.pdf)
- [Funciones de referencia para visualizar TreeMix](https://github.com/joepickrell/pophistory-tutorial/blob/master/example2/plotting_funcs.R)
- [Descripción de OptM y selección del número de aristas](https://academic.oup.com/biomethods/article/6/1/bpab017/6371180)
