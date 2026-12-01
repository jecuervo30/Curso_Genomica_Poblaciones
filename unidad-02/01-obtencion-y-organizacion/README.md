
# Repositorios de información genómica

## Repositorios públicos de datos genómicos

- [NCBI — National Center for Biotechnology Information](https://www.ncbi.nlm.nih.gov/)
  - [SRA — Sequence Read Archive: lecturas de secuenciación](https://www.ncbi.nlm.nih.gov/sra/)
  - [NCBI Datasets: genomas de referencia y anotaciones](https://www.ncbi.nlm.nih.gov/datasets/)

- [ENA — European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/)

Aquí analizaremos un par de genomas a baja cobertura de un caracol cono de Cabo Verde que no son públicos aún

- Antes de descargarlos, crearemos la estructura de las carpetas del pipeline. Primero abriremos una ventada de comandos he iremos a la carpeta /home (cd ~)

mkdir Curso_PopGenomica

cd Curso_PopGenomica

mkdir 01_datos_crudos 02_referencia 03_control_calidad 04_lecturas_limpias 05_alineamientos 06_variantes 07_variantes_filtradas 08_matrices 09_PCA 10_ADMIXTURE 11_FST scripts

- Desde la carpeta 01_datos_crudos descargaremos los siguientes archivos:

- [CV1105 *Conus crotchii* de Boavista archivo fastq R1](https://www.dropbox.com/scl/fi/izopj7ly8jsfcww0bhb58/CV1105_1.fastq.gz?rlkey=15y636pw7gf0x32xtuotvftw0&st=pl5ncmrf&dl=0)
- [CV1105 *Conus crotchii* de Boavista archivo fasta R2](https://www.dropbox.com/scl/fi/485o9u8i20hbx1mvpd0lw/CV1104_2.fastq.gz?rlkey=euu1vfzgyg2pa9k0f9i6i1v0b&st=h300mv9y&dl=0)

cd 01_datos_crudos

wget link1

wget link2

## Comando para limpiar los datos sin procesar

```bash
fastp \
    -g \
    -x \
    -c \
    -n 5 \
    -l 30 \
    --detect_adapter_for_pe \
    -i 01_datos_crudos/CV1105_R1.fq.gz \
    -I 01_datos_crudos/CV1105_R2.fq.gz \
    -o 04_lecturas_limpias/CV1105_trimmed_R1.fq.gz \
    -O 04_lecturas_limpias/CV1105_trimmed_R2.fq.gz \
    -h 03_control_calidad/CV1105_fastp.html \
    -j 03_control_calidad/CV1105_fastp.json
```

| Parámetro | Qué hace |
|---|---|
| `-g` | Recorta colas de poli-G. |
| `-x` | Recorta colas de una misma base: A, T, C o G. |
| `-c` | Corrige bases discordantes en regiones donde R1 y R2 se solapan, según sus calidades. |
| `-n 5` | Descarta el par si alguna lectura tiene más de 5 bases N. |
| `-l 30` | Exige una longitud mínima de 30 bases después de la limpieza. |
| `--detect_adapter_for_pe` | Activa la detección automática adicional de adaptadores para lecturas pareadas. |
| `-i` y `-I` | Archivos originales R1 y R2. |
| `-o` y `-O` | Archivos limpios R1 y R2. |
| `-h` | Genera el informe HTML para abrirlo en el navegador. |
| `-j` | Genera el informe en formato JSON. |
    

## Genomas de referencia, estructuras y preparación para análisis

[Entramos a la base de datos de genomas de referencia de NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/)

- Ahí tendremos un buscador por nombres taxonómicos, género, familia and so on..

- Buscaremos el genoma de referencia de la especie *Conus crotchii*. Nos vamos a detalles (view details). Luego vamos a FTP y copiamos el link del archivo que tiene las secuencias a nivel cromosoma (*fna.gz)

cd 02_referencia

wget link_genoma_regerencia.fna.gz

- Tendremos un genoma comprimido, descomprimirlo

gunzip link_genoma_regerencia.fna.gz

- podríamos ver las estadísticas del genoma, con eso podríamos decidir que usar como referencia.

seqkit fx2tab -n -i -l genoma.fna > tamanos_secuencias.tsv

– podemos ver los cromosomas, cuantos son y su tamaño en numero de pares de base (pb)
– Para mas comodidad, podríamos renombre los cromosomas en números consecutivos, por ejemplo.

awk '/^>/ {$0=">chromosome" ++n} {print}' genoma.fna > genoma_renombrado.fna

seqkit fx2tab -n -i -l genoma_renombrado.fna > tamanos_secuencias_renombradas.tsv

– Nosotros para hacer 


## Datos y scripts

Pendiente.

## Bibliografía

Pendiente.

---

[Volver a la Unidad 2](../README.md)
