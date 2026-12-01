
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
