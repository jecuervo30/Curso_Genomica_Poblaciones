# Formatos y características de los datos genómicos

## 2. Genomas de referencia, estructuras y preparación para análisis

![Estructura](esquema_cromosomas.svg)

NOTA: *Esquema didáctico con tamaños y posiciones simulados.
No corresponde a una especie real.*

- **FASTA:** contiene las secuencias de ADN.
- **GFF3/GTF:** describe las coordenadas y anotaciones de genes y exones.
- **VCF:** contiene las variantes genéticas y los genotipos.

# Preparación genoma de referencia para análisis de genómica de poblaciones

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
