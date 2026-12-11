## Objetivo

Representar PC1 y PC2, identificar las muestras por país y comparar los resultados con y sin filtro Hardy–Weinberg.

Utilizaremos:

```text
09_PCA/chr14_sinHWE.eigenvec
09_PCA/chr14_conHWE.eigenvec
08_matrices/metadata_chr14_107.txt
```

En PLINK v1.9, el archivo eigenvec no tiene cabecera:

```text
FID IID PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
```

Uniremos IID con la columna `Archivo` de la metadata.

Podemos utilizar Python o R. Todos los scripts se ejecutan desde la carpeta principal del proyecto.

## Alternativa A. Python

Requiere `pandas` y `matplotlib`.

Guarda este código en:

```text
scripts/graficar_pca.py
```

```python
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# Archivos y título: cambiar cuando sea necesario.
PCA = "09_PCA/chr14_sinHWE.eigenvec"
METADATA = "08_matrices/metadata_chr14_107.txt"
SALIDA = "09_PCA/chr14_sinHWE_python.png"
TITULO = "PCA — cromosoma 14 — sin HWE"

pca = pd.read_csv(PCA, sep=r"\s+", header=None, dtype=str)
pca = pca.iloc[:, [1, 2, 3]]
pca.columns = ["Archivo", "PC1", "PC2"]
pca["PC1"] = pd.to_numeric(pca["PC1"])
pca["PC2"] = pd.to_numeric(pca["PC2"])

meta = pd.read_csv(METADATA, sep="\t", dtype=str)

datos = pca.merge(
    meta[["Archivo", "ID_muestra", "Pais"]],
    on="Archivo", how="left", validate="one_to_one"
)

if datos[["ID_muestra", "Pais"]].isna().any().any():
    raise ValueError("Falta metadata para alguna muestra del PCA.")

# Usar todos los países de la metadata mantiene la asignación
# de colores al comparar las dos matrices.
paises = sorted(meta["Pais"].dropna().unique())
paleta = plt.get_cmap("tab20", len(paises))
colores = {pais: paleta(i) for i, pais in enumerate(paises)}

fig, ax = plt.subplots(figsize=(11, 8))

for pais in paises:
    grupo = datos[datos["Pais"] == pais]
    if not grupo.empty:
        ax.scatter(
            grupo["PC1"], grupo["PC2"],
            label=pais, color=colores[pais],
            s=60, edgecolors="white", linewidths=0.5
        )

ax.set_xlabel("PC1")
ax.set_ylabel("PC2")
ax.set_title(TITULO)
ax.legend(
    title="País", bbox_to_anchor=(1.02, 1),
    loc="upper left", frameon=False
)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

Path(SALIDA).parent.mkdir(parents=True, exist_ok=True)
fig.tight_layout()
fig.savefig(SALIDA, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Gráfica guardada:", SALIDA)
```

Ejecutamos:

```bash
python scripts/graficar_pca.py
```

### Graficar el PCA con HWE

Utiliza estas rutas y título al principio:

```python
PCA = "09_PCA/chr14_conHWE.eigenvec"
METADATA = "08_matrices/metadata_chr14_107.txt"
SALIDA = "09_PCA/chr14_conHWE_python.png"
TITULO = "PCA — cromosoma 14 — con HWE"
```

Guarda y vuelve a ejecutar.

## Alternativa B. R

Utiliza funciones incluidas en R, sin paquetes adicionales.

Guarda este código en:

```text
scripts/graficar_pca.R
```

```r
# Archivos y título: cambiar cuando sea necesario.
PCA <- "09_PCA/chr14_sinHWE.eigenvec"
METADATA <- "08_matrices/metadata_chr14_107.txt"
SALIDA <- "09_PCA/chr14_sinHWE_R.png"
TITULO <- "PCA — cromosoma 14 — sin HWE"

pca <- read.table(
  PCA, header = FALSE, colClasses = "character",
  quote = "", comment.char = ""
)

pca <- pca[, c(2, 3, 4)]
names(pca) <- c("Archivo", "PC1", "PC2")
pca$PC1 <- as.numeric(pca$PC1)
pca$PC2 <- as.numeric(pca$PC2)

meta <- read.delim(
  METADATA, colClasses = "character",
  quote = "", comment.char = ""
)

if (anyDuplicated(pca$Archivo) > 0 ||
    anyDuplicated(meta$Archivo) > 0) {
  stop("Hay identificadores duplicados.")
}

posiciones <- match(pca$Archivo, meta$Archivo)

if (anyNA(posiciones)) {
  stop("Falta metadata para alguna muestra del PCA.")
}

pca$ID_muestra <- meta$ID_muestra[posiciones]
pca$Pais <- meta$Pais[posiciones]

if (anyNA(pca$Pais) || anyNA(pca$ID_muestra)) {
  stop("Hay muestras sin país o ID real.")
}

# Mantener los mismos colores entre las dos matrices.
paises <- sort(unique(na.omit(meta$Pais)))
colores <- setNames(
  hcl.colors(length(paises), "Dark 3"), paises
)

dir.create(
  dirname(SALIDA), recursive = TRUE, showWarnings = FALSE
)

png(SALIDA, width = 3600, height = 2400, res = 300)

# Dos paneles: dispersión y leyenda.
layout(matrix(c(1, 2), nrow = 1), widths = c(3, 1))

par(mar = c(5, 5, 4, 1))
plot(
  pca$PC1, pca$PC2,
  col = colores[pca$Pais],
  pch = 19,
  cex = 1.2,
  xlab = "PC1",
  ylab = "PC2",
  main = TITULO,
  bty = "l"
)

par(mar = c(1, 0, 4, 1))
plot.new()
legend(
  "center",
  legend = paises,
  col = colores[paises],
  pch = 19,
  title = "País",
  bty = "n",
  cex = 0.85
)

dev.off()
message("Gráfica guardada: ", SALIDA)
```

Ejecutamos:

```bash
Rscript scripts/graficar_pca.R
```

### Graficar el PCA con HWE

Utiliza estas rutas y título al principio:

```r
PCA <- "09_PCA/chr14_conHWE.eigenvec"
METADATA <- "08_matrices/metadata_chr14_107.txt"
SALIDA <- "09_PCA/chr14_conHWE_R.png"
TITULO <- "PCA — cromosoma 14 — con HWE"
```

Guarda y vuelve a ejecutar.

## Interpretación

Cada punto representa un individuo. Los colores indican el país registrado en la metadata.

Comparamos:

- Si se mantienen las agrupaciones.
- Si cambia la separación entre individuos.
- Si aparecen muestras alejadas de las demás.
- Cómo afecta el filtro HWE al patrón observado.

El signo de los componentes puede invertirse entre análisis. Una gráfica reflejada no implica por sí sola una diferencia biológica.

Los ejes muestran PC1 y PC2 sin porcentajes. No calcularemos porcentajes de varianza total dividiendo por la suma de únicamente los 10 valores propios obtenidos.

Estos resultados representan la variación del cromosoma 14, no necesariamente la de todo el genoma.
