
# Repositorios de información genómica

## Repositorios públicos de datos genómicos

- [NCBI — National Center for Biotechnology Information](https://www.ncbi.nlm.nih.gov/)
  - [SRA — Sequence Read Archive: lecturas de secuenciación](https://www.ncbi.nlm.nih.gov/sra/)
  - [NCBI Datasets: genomas de referencia y anotaciones](https://www.ncbi.nlm.nih.gov/datasets/)

- [ENA — European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/)


## Datos para pruebas en clase y estructura de almacenamiento

Aquí analizaremos un par de genomas a baja cobertura de un caracol cono de Cabo Verde que no son públicos aún

- Antes de descargarlos, crearemos la estructura de las carpetas del pipeline. Primero abriremos una ventada de comandos he iremos a la carpeta /home (cd ~)

```bash
cd ~

mkdir Curso_PopGenomica

cd Curso_PopGenomica

mkdir 01_datos_crudos 02_referencia 03_control_calidad 04_lecturas_limpias 05_alineamientos 06_variantes 07_variantes_filtradas 08_matrices 09_PCA 10_ADMIXTURE 11_FST scripts software
```

- Desde la carpeta 01_datos_crudos descargaremos los siguientes archivos:

- [CV1105 *Conus crotchii* de Boavista archivo fastq R1](https://www.dropbox.com/scl/fi/izopj7ly8jsfcww0bhb58/CV1105_1.fastq.gz?rlkey=15y636pw7gf0x32xtuotvftw0&st=pig8com7&dl=0)
- [CV1105 *Conus crotchii* de Boavista archivo fasta R2](https://www.dropbox.com/scl/fi/exv2t6753vqs3b2ewdxv9/CV1105_2.fastq.gz?rlkey=4mg1rchybzatlb71mlp4skow3&st=erbj4x90&dl=0)
```bash
cd 01_datos_crudos

wget -O CV1105_1.fastq.gz “link1"

wget -O CV1105_2.fastq.gz "link1"
```


Archivos extras para malear a la referencia:

– [CV1122 *Conus teodorae* de Boavista archivo fasta R1](https://www.dropbox.com/scl/fi/xv5pq91q3qbp0fpqs4rtg/CV1122_1.fastq.gz?rlkey=q284obakhzda8sf2zc39wrp7o&st=j52lsmtt&dl=0)

– [CV1122 *Conus teodorae* de Boavista archivo fasta R2](https://www.dropbox.com/scl/fi/lse4o39x3h1qkd4caxp69/CV1122_2.fastq.gz?rlkey=qe2dp3zlp3yuzmm9m6uga4goj&st=30kqpwa7&dl=0)

## Descargar archivos FASTQ desde NCBI SRA

NCBI proporciona **SRA Toolkit**, un conjunto de herramientas para acceder a los datos del repositorio **Sequence Read Archive (SRA)** y convertirlos a formato FASTQ.

### 1. Instalar SRA Toolkit

Los siguientes comandos instalan SRA Toolkit 3.4.1 en **Ubuntu Linux de 64 bits**, sin permisos de administrador.

```bash
cd software

wget https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.4.1/sratoolkit.3.4.1-ubuntu64.tar.gz

tar -xzf sratoolkit.3.4.1-ubuntu64.tar.gz

export PATH="$HOME/software/sratoolkit.3.4.1-ubuntu64/bin:$PATH"
```

Comprobar la instalación:

```bash
fastq-dump --version
```

Para que el programa esté disponible en nuevas terminales Bash, ejecutar una sola vez:

```bash
echo 'export PATH="$HOME/software/sratoolkit.3.4.1-ubuntu64/bin:$PATH"' >> "$HOME/.bashrc"
```

Para otras distribuciones o sistemas operativos, consultar la [documentación oficial de instalación](https://github.com/ncbi/sra-tools/wiki/02.-Installing-SRA-Toolkit).

### 2. Comprobar el acceso a SRA

Este ejemplo descarga y muestra únicamente dos registros de una accesión pública. NOTA: --stdout: muestra el resultado en la terminal, sin crear un archivo FASTQ.
-X 2: limita la extracción a los dos primeros registros de SRA, llamados:

```bash
fastq-dump --stdout -X 2 SRR390728
```

### 3. Realizar una descarga de prueba

Sustituir `SRRXXXXXXX` por la accesión de un experimento disponible en SRA. Este comando exporta como máximo los primeros 1.000 registros (1.000 lecturas R1 y 1.000 lecturas R2). NOTA: Para exportar el registro completo, ejecutar el comando sin --maxSpotId

```bash
mkdir -p fastq_prueba

fastq-dump \
    --gzip \
    --defline-seq '@$sn[_$rn]/$ri' \
    --read-filter pass \
    --split-3 \
    --maxSpotId 1000 \
    --outdir fastq_prueba \
    SRRXXXXXXX \
    > fastq_prueba/descarga.log 2>&1
```

Consultar el registro y comprobar los archivos generados:

```bash
cat fastq_prueba/descarga.log
ls -lh fastq_prueba/
gzip -t fastq_prueba/*.fastq.gz
```

Si `gzip -t` termina sin errores, los archivos superan la comprobación de integridad gzip. Esto no verifica la calidad biológica de las lecturas.

### Opciones utilizadas

| Opción | Función |
| --- | --- |
| `--gzip` | Comprime los archivos FASTQ en formato gzip. |
| `--defline-seq '@$sn[_$rn]/$ri'` | Define el formato de las cabeceras de las secuencias. Conservar las comillas simples para evitar que Bash interprete los símbolos `$`. |
| `--read-filter pass` | Exporta las lecturas marcadas como `pass` en SRA. No realiza un nuevo filtrado de calidad. |
| `--split-3` | Separa las lecturas emparejadas en archivos R1 y R2 y las lecturas no emparejadas, si existen, en un archivo adicional. |
| `--maxSpotId 1000` | Limita la prueba a los primeros 1.000 registros o *spots*. Un *spot* puede contener más de una lectura. |
| `--outdir` | Indica la carpeta de salida. |

> Estos comandos están pensados para un ordenador local. En un clúster, ejecutar las descargas mediante el gestor de trabajos correspondiente, no directamente en el nodo de acceso.

---

[Volver a la Unidad 2](../README.md)
