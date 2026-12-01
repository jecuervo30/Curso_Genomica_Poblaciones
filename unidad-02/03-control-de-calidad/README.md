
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
