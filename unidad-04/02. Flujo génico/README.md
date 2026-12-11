
## Agrupar las muestras por país

Utilizaremos la columna `Pais` de:

```text
08_matrices/metadata_chr14_107.txt
```

Cada país será un grupo:

| País en la metadata | Grupo de TreeMix |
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

**Los grupos son países de muestreo, no poblaciones biológicas demostradas.**

## Instalar los programas

```bash
conda activate popgenomica
```

```bash
conda install \
    -c conda-forge \
    -c bioconda \
    treemix pysam
```

## Crear las carpetas

Desde la carpeta principal del proyecto:

```bash
mkdir -p scripts 13_flujo_genico/treemix
```

## Preparar los recuentos por país

Guarda este script completo en:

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

# Archivos de entrada.
VCF = "07_variantes_filtradas/chr14_filtrado.vcf.gz"
METADATA = "08_matrices/metadata_chr14_107.txt"

# Cada país será un grupo.
COLUMNA_GRUPO = "Pais"

# Archivos de salida.
CARPETA = Path("13_flujo_genico/treemix")
SALIDA = CARPETA / "chr14_por_paises.treemix.gz"
SITIOS = CARPETA / "chr14_sitios_utilizados.tsv"
MUESTRAS = CARPETA / "muestras_por_pais.tsv"
RESUMEN = CARPETA / "resumen_paises.tsv"

CARPETA.mkdir(parents=True, exist_ok=True)

# Leer la correspondencia entre identificador y país.
metadata = {}

with open(METADATA, encoding="utf-8-sig", newline="") as archivo:
    lector = csv.DictReader(archivo, delimiter="\t")

    necesarias = {"Archivo", "ID_muestra", COLUMNA_GRUPO}
    if not necesarias.issubset(lector.fieldnames or []):
        raise ValueError(
            "La metadata debe contener Archivo, ID_muestra y Pais."
        )

    for fila in lector:
        muestra = fila["Archivo"].strip()
        identificador = fila["ID_muestra"].strip()
        pais = fila[COLUMNA_GRUPO].strip()

        if not muestra or not identificador or not pais:
            raise ValueError("Hay campos vacíos en la metadata.")

        if muestra in metadata:
            raise ValueError(f"Identificador duplicado: {muestra}")

        metadata[muestra] = {
            "ID_muestra": identificador,
            "Pais": pais
        }

with pysam.VariantFile(VCF) as vcf:
    muestras_vcf = list(vcf.header.samples)

    faltantes = [
        muestra for muestra in muestras_vcf
        if muestra not in metadata
    ]

    if faltantes:
        raise ValueError(
            "Falta metadata para: " + ", ".join(faltantes)
        )

    # Utilizar únicamente individuos presentes en el VCF.
    por_pais = defaultdict(list)

    for muestra in muestras_vcf:
        pais = metadata[muestra]["Pais"]
        por_pais[pais].append(muestra)

    paises = sorted(por_pais)

    if len(paises) < 3:
        raise ValueError("Se necesitan al menos tres países en este ejercicio.")

    etiquetas = {
        pais: re.sub(r"[^A-Za-z0-9_]", "_", pais)
        for pais in paises
    }

    if len(set(etiquetas.values())) != len(etiquetas):
        raise ValueError("Dos países producen la misma etiqueta.")

    # Guardar los tamaños de los grupos.
    with open(RESUMEN, "w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo, delimiter="\t")
        escritor.writerow(["Pais", "Grupo_TreeMix", "N_individuos"])

        for pais in paises:
            n = len(por_pais[pais])
            escritor.writerow([pais, etiquetas[pais], n])
            print(f"{pais}: {n} individuos")

            if n == 1:
                print(
                    f"AVISO: {pais} tiene un único individuo; "
                    "su frecuencia alélica está muy poco representada."
                )

    # Guardar la composición de cada país.
    with open(MUESTRAS, "w", encoding="utf-8", newline="") as archivo:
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
                raise ValueError("El VCF contiene otro cromosoma.")

            if variante.pos < ultima_posicion:
                raise ValueError("El VCF no está ordenado por posición.")

            ultima_posicion = variante.pos

            # Seleccionar SNPs bialélicos.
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

                    # Omitir genotipos faltantes o parcialmente faltantes.
                    if gt is None or any(alelo is None for alelo in gt):
                        continue

                    if len(gt) != 2 or any(
                        alelo not in (0, 1) for alelo in gt
                    ):
                        raise ValueError(
                            f"Genotipo no diploide bialélico: "
                            f"{muestra}, posición {variante.pos}"
                        )

                    ref += gt.count(0)
                    alt += gt.count(1)

                recuentos.append((ref, alt))

            # Exigir al menos un genotipo disponible en cada país.
            if any(ref + alt == 0 for ref, alt in recuentos):
                continue

            # Excluir posiciones sin variación en el conjunto.
            if sum(ref for ref, alt in recuentos) == 0:
                continue

            if sum(alt for ref, alt in recuentos) == 0:
                continue

            salida.write(
                " ".join(
                    f"{ref},{alt}" for ref, alt in recuentos
                ) + "\n"
            )

            sitios.write(
                f"{variante.contig}\t{variante.pos}\t"
                f"{variante.ref}\t{variante.alts[0]}\n"
            )

            conservados += 1

if conservados == 0:
    raise ValueError("No quedaron SNPs para TreeMix.")

print("Individuos incluidos:", len(muestras_vcf))
print("Países incluidos:", len(paises))
print("Registros leídos:", leidos)
print("SNPs conservados:", conservados)
print("Entrada de TreeMix:", SALIDA)
```

## Ejecutar la conversión

```bash
python scripts/vcf_a_treemix.py \
    > 13_flujo_genico/treemix/conversion.log 2>&1
```

Esperamos a que termine y revisamos:

```bash
cat 13_flujo_genico/treemix/conversion.log
```

No continuamos si aparece un error.

## Comprobar las agrupaciones

Número de individuos por país:

```bash
cat 13_flujo_genico/treemix/resumen_paises.tsv
```

Correspondencia entre muestras y países:

```bash
head 13_flujo_genico/treemix/muestras_por_pais.tsv
```

Entrada de TreeMix:

```bash
gzip -cd 13_flujo_genico/treemix/chr14_por_paises.treemix.gz \
    | head -n 3
```

Cada columna corresponde a un país. Cada fila después de la cabecera corresponde a un SNP, con recuentos `REF,ALT`.

Los recuentos proceden de los genotipos, no del número de lecturas.

Un dato faltante no se convierte en referencia. Para este ejercicio excluimos el sitio completo si un país no tiene ningún genotipo disponible en esa posición.

## Ejecutar TreeMix sin migración

```bash
treemix \
    -i 13_flujo_genico/treemix/chr14_por_paises.treemix.gz \
    -k 500 \
    -m 0 \
    -o 13_flujo_genico/treemix/chr14_paises_m0 \
    > 13_flujo_genico/treemix/chr14_paises_m0.log 2>&1
```

## Ejecutar TreeMix con una arista de migración

Después de comprobar que el análisis anterior terminó correctamente:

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
| `-m 0` | Ajusta un árbol sin aristas de migración. |
| `-m 1` | Permite una arista de migración. |
| `-o` | Define el prefijo de salida. |

El tamaño de bloque es un valor inicial del ejercicio, no una elección validada para este conjunto.

## Interpretación y limitaciones

- Cada grupo representa un país de muestreo.
- Los países con pocos individuos tienen frecuencias alélicas menos precisas.
- Un país puede contener varias poblaciones biológicas.
- Solo analizamos el cromosoma 14.
- La selección de SNPs y los datos faltantes pueden influir en el resultado.
- No hemos especificado una raíz justificada con `-root`; no interpretaremos la dirección de las aristas como una dirección histórica demostrada.
- Una arista de migración no demuestra por sí sola un evento concreto de flujo génico.

Estos análisis son exploratorios. Antes de extraer conclusiones debemos revisar residuos, enraizamiento, réplicas y sensibilidad a los grupos pequeños.

## Documentación

- [Manual de TreeMix](https://gensoft.pasteur.fr/docs/treemix/1.13/treemix_manual.pdf)
- [Tutorial del autor](https://github.com/joepickrell/pophistory-tutorial)
