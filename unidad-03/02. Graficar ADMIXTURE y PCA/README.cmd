
# 02. Graficar ADMIXTURE

## Objetivo

Representar las proporciones de ancestría de cada individuo y agrupar las barras por país.

Cada barra representa un individuo. Para K = 2, cada barra tiene dos segmentos cuya suma es aproximadamente 1.

Utilizaremos:

- El archivo `.Q` de ADMIXTURE.
- El archivo `.fam` de la matriz correspondiente.
- La metadata de las muestras.

**El archivo Q no contiene identificadores. Sus filas siguen el orden del archivo FAM.**

Podemos utilizar Python o R. Son alternativas: no es necesario ejecutar ambas.

Todos los scripts se ejecutan desde la carpeta principal del proyecto.

## Alternativa A. Python

Requiere `pandas`, `numpy` y `matplotlib`.

Guarda el siguiente código en:

```text
scripts/graficar_admixture.py
```

Para representar otra matriz, cambia las rutas del principio y el título. El mismo código funciona con distintos valores de K.

```python
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Archivos y título: cambiar cuando sea necesario.
Q = "10_ADMIXTURE/sinHWE/chr14_sinHWE_LD.2.Q"
FAM = "08_matrices/chr14_sinHWE_LD.fam"
METADATA = "08_matrices/metadata_chr14_107.txt"
SALIDA = "10_ADMIXTURE/sinHWE/ADMIXTURE_K2_python.png"
TITULO = "ADMIXTURE — K = 2 — sin HWE"

# Leer proporciones e identificadores.
q = pd.read_csv(Q, sep=r"\s+", header=None).to_numpy()
fam = pd.read_csv(FAM, sep=r"\s+", header=None, dtype=str)
meta = pd.read_csv(METADATA, sep="\t", dtype=str)

if len(q) != len(fam):
    raise ValueError("El Q y el FAM tienen distinto número de individuos.")

if fam[1].duplicated().any() or meta["Archivo"].duplicated().any():
    raise ValueError("Hay identificadores duplicados.")

if not np.isfinite(q).all() or (q < 0).any() or (q > 1).any():
    raise ValueError("El archivo Q contiene proporciones inválidas.")

if not np.allclose(q.sum(axis=1), 1, atol=0.001):
    raise ValueError("Las proporciones del Q no suman aproximadamente 1.")

# Ordenar la metadata exactamente como el FAM.
datos = meta.set_index("Archivo").reindex(fam[1].tolist())

if datos[["ID_muestra", "Pais"]].isna().any().any():
    raise ValueError("Falta metadata para alguna muestra del FAM.")

datos = datos.reset_index()

# Ordenar barras por país y después por ID.
orden = datos.sort_values(["Pais", "ID_muestra"]).index.to_numpy()
datos = datos.iloc[orden].reset_index(drop=True)
q = q[orden, :]

# Dibujar barras apiladas.
fig, ax = plt.subplots(figsize=(20, 6))
x = np.arange(len(datos))
base = np.zeros(len(datos))
colores = plt.get_cmap("tab10")

for componente in range(q.shape[1]):
    ax.bar(
        x, q[:, componente], bottom=base,
        width=1, color=colores(componente % 10),
        label=f"Componente {componente + 1}"
    )
    base += q[:, componente]

# Separar países e indicar sus nombres.
for pais, grupo in datos.groupby("Pais", sort=False):
    inicio = grupo.index.min()
    fin = grupo.index.max()
    ax.text(
        (inicio + fin) / 2, 1.03, pais,
        rotation=90, ha="center", va="bottom", fontsize=8
    )
    if inicio > 0:
        ax.axvline(inicio - 0.5, color="white", linewidth=1.5)

ax.set_xticks(x)
ax.set_xticklabels(datos["ID_muestra"], rotation=90, fontsize=5)
ax.set_xlim(-0.5, len(datos) - 0.5)
ax.set_ylim(0, 1)
ax.set_ylabel("Proporción de ancestría")
ax.set_xlabel("Individuos agrupados por país")
ax.set_title(TITULO, pad=95)
ax.legend(
    loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False
)

Path(SALIDA).parent.mkdir(parents=True, exist_ok=True)
fig.savefig(SALIDA, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Gráfica guardada:", SALIDA)
```

Ejecutamos:

```bash
python scripts/graficar_admixture.py
```

### Graficar el resultado con HWE

En las variables del principio utiliza:

```python
Q = "10_ADMIXTURE/conHWE/chr14_conHWE_LD.2.Q"
FAM = "08_matrices/chr14_conHWE_LD.fam"
METADATA = "08_matrices/metadata_chr14_107.txt"
SALIDA = "10_ADMIXTURE/conHWE/ADMIXTURE_K2_python.png"
TITULO = "ADMIXTURE — K = 2 — con HWE"
```

Guarda y vuelve a ejecutar el script.

## Alternativa B. R

Este script utiliza funciones incluidas en R, sin paquetes adicionales.

Guarda el código en:

```text
scripts/graficar_admixture.R
```

```r
# Archivos y título: cambiar cuando sea necesario.
Q <- "10_ADMIXTURE/sinHWE/chr14_sinHWE_LD.2.Q"
FAM <- "08_matrices/chr14_sinHWE_LD.fam"
METADATA <- "08_matrices/metadata_chr14_107.txt"
SALIDA <- "10_ADMIXTURE/sinHWE/ADMIXTURE_K2_R.png"
TITULO <- "ADMIXTURE — K = 2 — sin HWE"

q <- as.matrix(read.table(Q))
fam <- read.table(
  FAM, colClasses = "character",
  quote = "", comment.char = ""
)
meta <- read.delim(
  METADATA, colClasses = "character",
  quote = "", comment.char = ""
)

if (nrow(q) != nrow(fam)) {
  stop("El Q y el FAM tienen distinto número de individuos.")
}

if (anyDuplicated(fam$V2) > 0 ||
    anyDuplicated(meta$Archivo) > 0) {
  stop("Hay identificadores duplicados.")
}

if (any(!is.finite(q)) || any(q < 0 | q > 1) ||
    any(abs(rowSums(q) - 1) > 0.001)) {
  stop("El archivo Q contiene proporciones inválidas.")
}

# Unir la metadata siguiendo el orden del FAM.
posiciones <- match(fam$V2, meta$Archivo)

if (anyNA(posiciones)) {
  stop("Falta metadata para alguna muestra del FAM.")
}

datos <- meta[posiciones, ]

if (anyNA(datos$Pais) || anyNA(datos$ID_muestra)) {
  stop("Hay muestras sin país o ID real.")
}

# Aplicar el mismo orden a metadata y proporciones.
orden <- order(datos$Pais, datos$ID_muestra)
datos <- datos[orden, ]
q <- q[orden, , drop = FALSE]

dir.create(
  dirname(SALIDA), recursive = TRUE, showWarnings = FALSE
)

png(SALIDA, width = 6000, height = 1800, res = 300)
par(mar = c(8, 5, 9, 2))

centros <- barplot(
  t(q),
  col = hcl.colors(ncol(q), "Dark 3"),
  border = NA,
  space = 0,
  names.arg = datos$ID_muestra,
  las = 2,
  cex.names = 0.4,
  ylim = c(0, 1),
  ylab = "Proporción de ancestría"
)

grupos <- rle(as.character(datos$Pais))
finales <- cumsum(grupos$lengths)
inicios <- c(1, head(finales, -1) + 1)

for (i in seq_along(grupos$values)) {
  centro <- mean(centros[c(inicios[i], finales[i])])
  text(
    centro, 1.03, grupos$values[i],
    srt = 90, adj = c(0, 0.5), xpd = NA, cex = 0.7
  )
  if (inicios[i] > 1) {
    abline(v = inicios[i] - 1, col = "white", lwd = 1.5)
  }
}

title(main = TITULO, line = 7)
legend(
  "bottomleft",
  legend = paste("Componente", seq_len(ncol(q))),
  fill = hcl.colors(ncol(q), "Dark 3"),
  bty = "n",
  cex = 0.8
)

dev.off()
message("Gráfica guardada: ", SALIDA)
```

Ejecutamos:

```bash
Rscript scripts/graficar_admixture.R
```

### Graficar el resultado con HWE

Utiliza estas rutas y título al principio del script:

```r
Q <- "10_ADMIXTURE/conHWE/chr14_conHWE_LD.2.Q"
FAM <- "08_matrices/chr14_conHWE_LD.fam"
METADATA <- "08_matrices/metadata_chr14_107.txt"
SALIDA <- "10_ADMIXTURE/conHWE/ADMIXTURE_K2_R.png"
TITULO <- "ADMIXTURE — K = 2 — con HWE"
```

Guarda y vuelve a ejecutar.

## Interpretación

Los colores representan componentes del modelo, no países ni especies.

Las columnas del Q pueden intercambiarse entre ejecuciones. Antes de comparar colores entre los análisis con y sin HWE, debemos comprobar la correspondencia entre componentes.

Estos scripts muestran las columnas tal como las entrega ADMIXTURE; no realizan esa correspondencia automáticamente.

Una proporción intermedia no demuestra por sí sola un evento reciente de hibridación.
