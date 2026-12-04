# Análisis complementarios del reanálisis integrado

Análisis hechos durante la revisión de la tesis para comprobar la robustez de los resultados.
Usan la configuración (`config/config.R`) y las funciones (`R/helpers.R`) del pipeline, y los resultados
de `run_all.R`. Los scripts de R se corren desde la carpeta `componente1_reanalisis_integrado`:

```r
source("analisis_complementarios/02_nucleo_sensibilidad.R")
```

Los de Python se corren en WSL (`python3 analisis_complementarios/01_lactobacillus_por_base.py`); la carpeta
del proyecto se puede cambiar con la variable de entorno `BEE_PROJECT`.

| Script | Qué evalúa |
|---|---|
| `01_lactobacillus_por_base.py` | Qué parte de *Lactobacillus* asignó BEExact y qué parte SILVA 138.1 |
| `02_nucleo_sensibilidad.R` | Núcleo con otros umbrales de detección y prevalencia, especies con 3 o más muestras y *Lactobacillus* solo de BEExact (Tabla Suplementaria 4) |
| `03_revisar_pinos.py` | Si los datos de Pinos et al. (PRJNA1294982) indican qué abeja es cada muestra (no lo indican; se excluyeron) |
| `04_hospedero_vs_estudio.R` | Efecto del género hospedero frente al del estudio de origen: PERMANOVA por separado y secuencial, géneros en 2 o más estudios, disimilitud entre pares y Aitchison (Tabla Suplementaria 5) |
| `05_filosimbiosis_y_alfa.R` | Mantel con distancia media entre muestras y por género y continente; señal filogenética con Benjamini-Hochberg y CLR; diversidad alfa rarefaccionada (Tablas Suplementarias 6 y 7) |
| `06_reconstruccion_y_desacople.R` | Ganancias y pérdidas con empates como ausencia o presencia, raíz por máxima verosimilitud y Mantel entre disimilitud taxonómica y funcional (Tabla Suplementaria 8) |
| `07_dada2_y_rarefaccion.R` | Lecturas por paso de DADA2 y curvas de rarefacción por conjunto (Tabla Suplementaria 9, Figura S5) |
| `08_figura3_reconstruccion.R` | Figura 3 (reconstrucción de estados ancestrales) |
| `09_tax4fun2_sin_referencia.py` | Fracción de ASV y lecturas sin referencia en Tax4Fun2 (Tabla Suplementaria 10) |
| `10_muestras_individuales.R` | Núcleo y diversidad alfa con y sin el único conjunto de intestinos individuales (S7) |
