# Geoestadística Aplicada: Dependencia Espacial, Variogramas y Kriging en `s100`

![R](https://img.shields.io/badge/R-276DC3?style=flat&logo=r&logoColor=white)
![geoR](https://img.shields.io/badge/Paquete-geoR-00838F?style=flat)
![Geoestadística](https://img.shields.io/badge/M%C3%A9todos-Variograma%20%26%20Kriging-2E7D32?style=flat)

Análisis geoestadístico completo y 100% reproducible sobre las 100 observaciones espaciales del conjunto de datos `s100` (paquete `geoR`), abarcando **exploración espacial, modelamiento variográfico por mínimos cuadrados ponderados y comparación sistemática entre Kriging Simple (KS) y Kriging Ordinario (KO)**.

---

## Metodología

1. **Exploración espacial y supuestos:** Diagnóstico descriptivo de la variable $Z$ en el dominio $[0,1]^2$ (media `0.9307`, mediana `1.1046`, DE `0.8557`, varianza `0.7323`, sin datos faltantes ni atípicos bajo $1.5 \times \text{RIC}$).
2. **Semivariograma experimental y ajuste teórico:**
   - Estimación omnidireccional hasta distancia $h = 1$ (**4.811 de 4.950 pares**, 97.2% del total, en 20 intervalos de ancho `0.05` con 45–363 pares por bin).
   - Ajuste y comparación de los modelos teóricos **Esférico, Exponencial y Gaussiano** mediante mínimos cuadrados ponderados por número de pares, probando **18 valores iniciales** por familia (54 ajustes convergidos).
3. **Interpolación espacial y cuantificación de incertidumbre:**
   - Predicción y varianza de kriging sobre una malla regular de **$81 \times 81$ puntos** en $[0,1]^2$ (resolución `0.0125` u.a.).
   - Comparación directa entre **Kriging Simple** ($\mu = 0.9307$ fija) y **Kriging Ordinario** (media constante desconocida con restricción de insesgamiento), distinguiendo zona interior y exterior de la envolvente convexa.

---

## Resultados principales

- **Consistencia entre interpoladores:** La diferencia absoluta media entre los mapas de predicción de Kriging Simple y Kriging Ordinario es de apenas **`0.0080` u.a.**, con una correlación espacial entre predicciones de **`0.9998`**.
- **Rango de predicción:** KS predice en `[-0.6868, 2.0418]` y KO en `[-0.6932, 2.0429]`, reflejando el efecto de suavizamiento inherente del kriging respecto al rango observado (`[-1.1677, 2.8679]`).
- **Incertidumbre espacial:** Los mapas de varianza permiten identificar el incremento de incertidumbre en los 887 puntos de la malla ubicados fuera de la envolvente convexa muestral.

---

## Estructura del repositorio

```text
geoestadistica-kriging-s100/
├── informe_kriging.R     # Script R autocontenido y comentado por secciones
└── informe_kriging.pdf   # Informe técnico final (4 páginas)
```

---

## Cómo ejecutar

No requiere archivos externos de datos: el conjunto `s100` viene incluido en el paquete `geoR`.

```r
install.packages("geoR")

# Ejecutar el análisis completo (cambiar exportar <- TRUE dentro del script para guardar figuras/tablas)
source("informe_kriging.R")
```

---

## Autoría

- **Osvaldo González**, **Martín Reyes** y **Jorge Pedrero**
- **Asignatura:** Geoestadística · Ingeniería en Estadística, Universidad Católica del Maule (UCM).
