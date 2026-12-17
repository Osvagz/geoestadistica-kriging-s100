# ==================================================================
# EVALUACION PRACTICA DE GEOESTADISTICA: s100
# Integrantes: Martin Reyes, Osvaldo González y Jorge Pedrero
# Codigo de apoyo al informe. Ejecutar por secciones o con Source en RStudio.
# ==================================================================
# Base: s100 (geoR). Se comparan kriging simple y ordinario.
# El codigo sigue el orden del informe: datos, variogramas, kriging y mapas.
# En RStudio, los graficos aparecen en la ventana Plots.
# Para guardar figuras, tablas y resultados, cambiar exportar a TRUE.
# No se necesita un archivo externo de datos ni fijar un directorio de trabajo.

# ==================================================================
# 00. PAQUETE Y OPCIONES ----
# ==================================================================

# Cargar la libreria ya instalada.
library(geoR)

options(digits = 10)
exportar <- FALSE
carpeta_salida <- "resultados_s100_final"

# ==================================================================
# 01. CARGA DE DATOS Y ESTADISTICAS DESCRIPTIVAS ----
# ==================================================================

data("s100", package = "geoR")
datos <- data.frame(x = s100$coords[, 1], y = s100$coords[, 2], z = s100$data)
stopifnot(nrow(datos) == 100, all(is.finite(as.matrix(datos))),
          !anyDuplicated(datos[c("x", "y")]))
geo <- as.geodata(datos, coords.col = 1:2, data.col = 3)
z <- datos$z
mu <- mean(z)
q <- quantile(z, c(.25, .5, .75), names = FALSE)
atipicos <- z < q[1] - 1.5 * IQR(z) | z > q[3] + 1.5 * IQR(z)

# El plano lineal solo describe el cambio global segun las coordenadas.
# Su R2 no demuestra por si solo una tendencia ni una media constante.
# No se hacen pruebas OLS porque no consideran la dependencia espacial.
plano <- lm(z ~ x + y, data = datos)
estadisticas <- data.frame(
  medida = c("n", "media", "mediana", "desviacion", "varianza", "minimo",
             "Q1", "Q3", "maximo", "RIC", "atipicos", "R2_plano"),
  valor = c(length(z), mu, median(z), sd(z), var(z), min(z), q[1], q[3],
            max(z), IQR(z), sum(atipicos), summary(plano)$r.squared)
)
str(datos)
print(estadisticas, row.names = FALSE)

# ==================================================================
# 02. FUNCIONES PARA LOS GRAFICOS ----
# ==================================================================
# Se definen una vez para mostrar y exportar exactamente la misma figura.
# Las operaciones estadisticas se mantienen separadas de su presentacion.

paleta <- colorRampPalette(c("#FFF7BC", "#FEC44F", "#F03B20", "#7F0000"))(100)
pal_var <- colorRampPalette(c("#FFF7EC", "#FDD49E", "#FC8D59", "#8C2D04"))(100)
colores <- function(valores, limites, pal) {
  indice <- floor((valores - limites[1]) / diff(limites) * (length(pal) - 1)) + 1
  pal[pmax(1, pmin(length(pal), indice))]
}
barra <- function(limites, pal, etiqueta) {
  par(mar = c(3.5, .2, 2.3, 3.5), mgp = c(1.8, .5, 0), tcl = -.25)
  yy <- seq(limites[1], limites[2], length.out = length(pal))
  image(c(0, 1), yy, matrix(rep(yy, each = 2), nrow = 2), col = pal,
        xlab = "", ylab = "", axes = FALSE)
  axis(4, las = 1, cex.axis = .85)
  box()
  mtext(etiqueta, side = 4, line = 2.6, cex = .85)
}
mostrar <- function(dibujar, ancho = 2100, alto = 940) {
  # En Rscript no hay pantalla: las figuras se verifican al exportarlas.
  if (!interactive() && dev.cur() == 1L) return(invisible(NULL))
  if (dev.cur() == 1L) dev.new(width = ancho / 250, height = alto / 250)
  parametros <- par(no.readonly = TRUE)
  on.exit({layout(1); par(parametros)}, add = TRUE)
  escala <- min(1, dev.size("in") / c(ancho / 250, alto / 250))
  par(ask = FALSE, family = "sans")
  dibujar(escala = escala)
  invisible(NULL)
}
ajustar_texto <- function(escala) {
  # layout() reinicia cex/mex: ajustar siempre DESPUES de layout().
  par(cex = par("cex") * escala, mex = escala)
}
mapa_muestras <- function() {
  par(mar = c(3.5, 3.6, 2.3, .3), mgp = c(2, .6, 0), tcl = -.25)
  plot(datos$x, datos$y, pch = 21, bg = colores(z, range(z), paleta),
       col = "#333333", cex = 1.05, asp = 1, xlim = c(0, 1), ylim = c(0, 1),
       xlab = "x (u.a.)", ylab = "y (u.a.)", main = "Distribuci\u00f3n espacial")
}
graficar_exploracion <- function(escala = 1) {
  layout(matrix(1:3, 1), widths = c(1.1, .28, 1))
  ajustar_texto(escala)
  mapa_muestras()
  barra(range(z), paleta, "Z (u.a.)")
  par(mar = c(3.5, 4, 2.3, .7), mgp = c(2.4, .6, 0), tcl = -.25)
  hist(z, breaks = seq(-1.5, 3, .5), col = "#E5A24B", border = "white",
       main = "Distribuci\u00f3n de valores", xlab = "Z (u.a.)", ylab = "Frecuencia")
  abline(v = mu, col = "black", lwd = 2, lty = 2)
  legend("topleft", "Media", lty = 2, lwd = 2, bty = "n", cex = .85)
}
mostrar(graficar_exploracion)

# ==================================================================
# 03. CAMBIO ESPACIAL: MEDIAS POR FRANJAS Y SUPUESTOS ----
# ==================================================================
# Unidad 2: Estimacion Kriging.pdf p. 6 presenta medias por franjas
# (swath plots). Aqui se adaptan a una exploracion puntual: 5 franjas
# de ancho 0,20 en cada eje. Se informa n, sin convertirlas en un test.
# Muestras y nodos son puntuales, pero su distribucion espacial y
# ponderacion difieren (muestreo irregular frente a malla regular).

limites_franjas <- seq(0, 1, by = .2)
resumir_franjas <- function(coordenadas, valores, eje_nombre, soporte) {
  grupo <- cut(coordenadas, breaks = limites_franjas, include.lowest = TRUE)
  do.call(rbind, lapply(seq_len(5), function(i) {
    sel <- as.integer(grupo) == i
    data.frame(eje = eje_nombre, soporte = soporte, franja = i,
               inferior = limites_franjas[i], superior = limites_franjas[i + 1],
               centro = mean(limites_franjas[c(i, i + 1)]),
               n = sum(sel), media = mean(valores[sel]))
  }))
}
franjas_muestras <- rbind(
  resumir_franjas(datos$x, z, "x", "observaciones"),
  resumir_franjas(datos$y, z, "y", "observaciones")
)
print(franjas_muestras, row.names = FALSE)

dibujar_franja <- function(eje_nombre) {
  f <- franjas_muestras[franjas_muestras$eje == eje_nombre, ]
  par(mar = c(3.7, 3.8, 2.2, .7), mgp = c(2.2, .55, 0), tcl = -.25)
  plot(f$centro, f$media, type = "b", pch = 21, bg = "#E5A24B", lwd = 2,
       ylim = c(0, 1.9), xlim = c(0, 1), xlab = paste(eje_nombre, "(u.a.)"),
       ylab = "Media Z (u.a.)", main = paste("Medias por franjas de", eje_nombre))
  abline(h = mu, lty = 2, col = "#666666")
  text(f$centro, f$media, paste0("n=", f$n),
       pos = ifelse(f$media >= mu, 3, 1), cex = .8)
}
graficar_franjas <- function(escala = 1) {
  layout(matrix(1:2, 1))
  ajustar_texto(escala)
  dibujar_franja("x")
  dibujar_franja("y")
}
graficar_diagnostico <- function(escala = 1) {
  layout(matrix(c(1, 2, 3, 1, 2, 4), 2, byrow = TRUE), widths = c(1.1, .26, 1.2))
  ajustar_texto(escala)
  mapa_muestras()
  barra(range(z), paleta, "Z (u.a.)")
  dibujar_franja("x")
  dibujar_franja("y")
}
mostrar(graficar_franjas)
mostrar(graficar_diagnostico, 2100, 1100)

# Lectura: el gradiente observado, sobre todo en x, limita la hipotesis
# de una media global. Un R2 de 0,4079 no lo demuestra por si solo.
# Se conserva media constante como condicion del ejercicio comparativo
# KS/KO exigido por la pauta, NO como propiedad validada de s100.
# Kriging.pdf, pp. 10 y 15: isotropia es un supuesto que debe examinarse.
# Mapa y variograma omnidireccional no pueden demostrarla ni separar
# anisotropia de un gradiente. U2 no desarrolla un diagnostico direccional
# operativo: aqui se adopta isotropia y se declara esa limitacion.

# ==================================================================
# 04. CALCULO DEL VARIOGRAMA EXPERIMENTAL ----
# ==================================================================
# Se trabaja con Z sin transformar y con el variograma clasico.
# El analisis principal usa distancia maxima 1 e intervalos de 0,05;
# cada intervalo contiene entre 45 y 363 pares de observaciones.
# No existe una regla docente que imponga estos numeros para s100.
# La recomendacion del script Ordinario (mitad de dmax para ca20)
# se examina como sensibilidad; ni corte ni ancho se toman como alcance.

dist_max <- max(dist(datos[c("x", "y")]))
mitad_dist_max <- dist_max / 2
v <- variog(geo, breaks = seq(0, 1, by = .05), max.dist = 1,
            estimator.type = "classical", messages = FALSE)
tabla_variograma <- data.frame(inferior = seq(0, .95, .05),
  superior = seq(.05, 1, .05), h = v$u, semivarianza = v$v,
  pares = v$n, peso_normalizado = v$n / sum(v$n))
print(tabla_variograma, row.names = FALSE)

graficar_variograma_experimental <- function(escala = 1) {
  layout(1)
  ajustar_texto(escala)
  par(mar = c(3.6, 4.4, 2.3, 1), mgp = c(2.6, .6, 0), tcl = -.25)
  plot(v$u, v$v, pch = 21, bg = "#EEEEEE", xlim = c(0, 1), ylim = c(0, 1.3),
       main = "Variograma experimental de s100", xlab = "Distancia h (u.a.)",
       ylab = expression(paste("Semivarianza (u.a.", {}^2, ")")))
}
mostrar(graficar_variograma_experimental, 2100, 900)

# ==================================================================
# 05. AJUSTE DE LOS TRES MODELOS TEORICOS ----
# ==================================================================
# Minimos cuadrados ponderados por cantidad de pares:
# Q = sum(n_h * (gamma_emp - gamma_mod)^2).
# Se usan los mismos 18 inicios en los tres modelos y en cada escenario.
# Antes de minimizar Q se exige convergencia optim=0 y parametros validos.
# Las advertencias NO se ocultan: aparecen en consola y quedan registradas.
# Los errores/fallos quedan en la tabla; nunca compiten como ajustes validos.

modelos <- c("spherical", "exponential", "gaussian")
etiquetas <- setNames(c("Esf\u00e9rico", "Exponencial", "Gaussiano"), modelos)
inicios <- expand.grid(meseta = c(.5, 1, 2) * var(z),
                       phi = c(.15, .5, 1), pepita = c(0, .15))
ajustar <- function(vg, modelo, escenario) {
  candidatos <- vector("list", nrow(inicios))
  filas <- vector("list", nrow(inicios))
  for (i in seq_len(nrow(inicios))) {
    avisos <- character(0)
    error <- ""
    a <- tryCatch(withCallingHandlers(
      variofit(vg, ini.cov.pars = unlist(inicios[i, c("meseta", "phi")]),
        cov.model = modelo, nugget = inicios$pepita[i], fix.nugget = FALSE,
        weights = "npairs", minimisation.function = "optim", messages = FALSE,
        control = list(maxit = 3000)),
      warning = function(w) {avisos <<- c(avisos, conditionMessage(w))}),
      error = function(e) {error <<- conditionMessage(e); NULL})
    mensaje <- if (is.null(a)) "sin ajuste" else a$message
    convergio <- !is.null(a) && identical(mensaje, "optim convergence code: 0")
    valido <- convergio && all(is.finite(c(a$value, a$nugget, a$cov.pars))) &&
      a$nugget >= 0 && a$cov.pars[1] > 0 && a$cov.pars[2] > 0
    candidatos[i] <- list(a)
    filas[[i]] <- data.frame(escenario = escenario, modelo = modelo, inicio = i,
      meseta_inicial = inicios$meseta[i], phi_inicial = inicios$phi[i],
      pepita_inicial = inicios$pepita[i], convergio = convergio, valido = valido,
      perdida = if (is.null(a)) NA_real_ else a$value,
      mensaje = mensaje, n_advertencias = length(avisos),
      advertencia = paste(unique(avisos), collapse = " | "),
      error = error, stringsAsFactors = FALSE)
  }
  registro <- do.call(rbind, filas)
  elegibles <- which(registro$valido)
  if (!length(elegibles)) stop("No hay ajuste convergente valido: ", escenario, " / ", modelo)
  elegido <- elegibles[which.min(registro$perdida[elegibles])]
  registro$seleccionado <- seq_len(nrow(registro)) == elegido
  list(ajuste = candidatos[[elegido]], registro = registro)
}
ajustar_tres <- function(vg, escenario) {
  salidas <- setNames(lapply(modelos, function(m) ajustar(vg, m, escenario)), modelos)
  list(ajustes = lapply(salidas, function(s) s$ajuste),
       registro = do.call(rbind, lapply(salidas, function(s) s$registro)))
}

# Convencion: gamma(0)=0 para la misma variable en el mismo sitio.
# Para h>0 se suma pepita. El limite derecho en cero puede ser positivo.
gamma_modelo <- function(h, a) {
  g <- a$nugget + a$cov.pars[1] -
    cov.spatial(h, cov.model = a$cov.model, cov.pars = a$cov.pars)
  g[h == 0] <- 0
  g
}
resumir_modelos <- function(ajustes, vg) {
  do.call(rbind, lapply(modelos, function(m) {
    a <- ajustes[[m]]
    phi <- a$cov.pars[2]
    # h95: correlacion de la componente estructurada igual a 0,05.
    # En el esferico, el alcance FINITO es phi (no h95).
    h95 <- if (m == "spherical") {
      phi * uniroot(function(t) 1 - 1.5 * t + .5 * t^3 - .05, c(0, 1))$root
    } else if (m == "exponential") -log(.05) * phi else sqrt(-log(.05)) * phi
    data.frame(modelo = m, pepita = a$nugget, meseta_parcial = a$cov.pars[1],
      phi = phi, h95 = h95, perdida = a$value,
      RECM_ponderada = sqrt(a$value / sum(vg$n)),
      meseta_total = a$nugget + a$cov.pars[1],
      proporcion_pepita = a$nugget / (a$nugget + a$cov.pars[1]),
      convergencia = a$message)
  }))
}

principal <- ajustar_tres(v, "corte1_ancho005")
ajustes <- principal$ajustes
comparacion <- resumir_modelos(ajustes, v)
print(comparacion, row.names = FALSE)

# Verificar la funcion objetivo con una cuenta independiente.
perdida_directa <- vapply(ajustes, function(a) sum(v$n * (v$v - gamma_modelo(v$u, a))^2), numeric(1))
stopifnot(max(abs(perdida_directa - comparacion$perdida)) < 1e-7)

# ==================================================================
# 06. REVISION DEL EFECTO DEL CORTE Y DEL ANCHO DE CLASE ----
# ==================================================================
# Se cambia una decision por vez. La referencia mitad de dmax conserva
# ancho 0,05 con ultima clase recortada; se informa ese ancho final.
# Q y RECM NO son errores predictivos; entre escenarios cambian pares/clases.

v80 <- variog(geo, breaks = seq(0, .8, .05), max.dist = .8,
              estimator.type = "classical", messages = FALSE)
v10 <- variog(geo, breaks = seq(0, 1, .10), max.dist = 1,
              estimator.type = "classical", messages = FALSE)
bordes_mitad <- c(seq(0, mitad_dist_max, .05), mitad_dist_max)
v_mitad <- variog(geo, breaks = bordes_mitad, max.dist = mitad_dist_max,
                  estimator.type = "classical", messages = FALSE)
esc80 <- ajustar_tres(v80, "corte080_ancho005")
esc10 <- ajustar_tres(v10, "corte1_ancho010")
esc_mitad <- ajustar_tres(v_mitad, "mitad_dmax_ancho005")

resumir_escenario <- function(vg, salida, nombre, corte, ancho) {
  t <- resumir_modelos(salida$ajustes, vg)
  t$escenario <- nombre
  t$corte <- corte
  t$ancho_nominal <- ancho
  t$clases <- length(vg$u)
  t$pares <- sum(vg$n)
  t$min_pares <- min(vg$n)
  t$max_pares <- max(vg$n)
  t
}
sensibilidad <- rbind(
  resumir_escenario(v, principal, "principal", 1, .05),
  resumir_escenario(v80, esc80, "corte 0,80", .8, .05),
  resumir_escenario(v10, esc10, "ancho 0,10", 1, .10),
  resumir_escenario(v_mitad, esc_mitad, "mitad dmax", mitad_dist_max, .05)
)
registro_ajustes <- rbind(principal$registro, esc80$registro,
                         esc10$registro, esc_mitad$registro)
soporte_variogramas <- unique(sensibilidad[c("escenario", "corte", "ancho_nominal", "clases", "pares", "min_pares", "max_pares")])
soporte_variogramas$proporcion_pares <- soporte_variogramas$pares / choose(nrow(datos), 2)
print(sensibilidad, row.names = FALSE)
print(soporte_variogramas, row.names = FALSE)
cat("\nDistancia maxima:", dist_max, "; mitad:", mitad_dist_max,
    "; ancho ultima clase en mitad:", tail(diff(bordes_mitad), 1), "\n")
print(with(registro_ajustes, table(escenario, valido)))
incidencias <- registro_ajustes[!registro_ajustes$valido |
  nzchar(registro_ajustes$advertencia) | nzchar(registro_ajustes$error), ]
resumen_convergencia <- do.call(rbind, lapply(split(registro_ajustes,
  list(registro_ajustes$escenario, registro_ajustes$modelo), drop = TRUE), function(t) {
    data.frame(escenario = t$escenario[1], modelo = t$modelo[1],
      intentos = nrow(t), convergentes_validos = sum(t$valido),
      fallos = sum(!t$valido), advertencias = sum(t$n_advertencias),
      errores = sum(nzchar(t$error)))
  }))
print(resumen_convergencia, row.names = FALSE)
print(incidencias, row.names = FALSE)

# ==================================================================
# 07. ELECCION DEL MODELO Y GRAFICO COMPARATIVO ----
# ==================================================================
# Se conserva el esferico para la construccion principal: menor Q entre
# ajustes convergentes, curvatura representada por 20 clases con >=45 pares.
# Es una decision de trabajo, no un ganador predictivo. La diferencia con
# exponencial es pequena, cambia el orden al cortar en 0,80 y la meseta
# no se estabiliza claramente. El alcance esferico supera el corte.
# Por tanto, alcance/meseta y extrapolacion deben leerse con cautela.
# Sensibilidades muestran cuan dependiente es el ranking de estas elecciones.
# Con mitad de dmax, las mesetas/phi esferico y exponencial se disparan:
# curvas casi lineales en el tramo observado y parametros mal identificados.
# Convergencia numerica no equivale a identificacion estadistica del alcance.
# La eleccion principal usa el tramo mas amplio para representar curvatura;
# aun asi, la ausencia de meseta clara mantiene la incertidumbre del modelo.

seleccion <- "spherical"
elegido <- ajustes[[seleccion]]
stopifnot(seleccion == comparacion$modelo[which.min(comparacion$perdida)])
cat("\nModelo adoptado para ambos krigings:", seleccion, "\n")

graficar_modelos <- function(escala = 1) {
  layout(1)
  ajustar_texto(escala)
  par(mar = c(3.6, 4.4, 2.3, 1), mgp = c(2.6, .6, 0), tcl = -.25)
  plot(v$u, v$v, pch = 21, bg = "#EEEEEE", xlim = c(0, 1), ylim = c(0, 1.3),
       main = "Variograma experimental y modelos ajustados", xlab = "Distancia h (u.a.)",
       ylab = expression(paste("Semivarianza (u.a.", {}^2, ")")))
  hs <- seq(1e-6, 1, length.out = 501)
  cols <- c("#111111", "#B23A15", "#7A6D00")
  for (i in seq_along(modelos)) lines(hs, gamma_modelo(hs, ajustes[[i]]), col = cols[i], lwd = 2, lty = i)
  legend("topleft", c("Experimental (20 clases; 4.811 pares)", etiquetas),
         pch = c(21, NA, NA, NA), pt.bg = "#EEEEEE", lty = c(NA, 1:3),
         lwd = c(NA, 2, 2, 2), col = c("black", cols), bty = "n", cex = .85)
}
mostrar(graficar_modelos, 2100, 900)

# ==================================================================
# 08. MALLA COMUN Y ZONAS FUERA DEL AREA OBSERVADA ----
# ==================================================================

eje <- seq(0, 1, length.out = 81)
malla <- expand.grid(x = eje, y = eje)
# La envolvente convexa delimita el soporte espacial de las observaciones.
# Fuera de ella hay extrapolacion geometrica, aun dentro del cuadrado.
indices_borde <- chull(datos$x, datos$y)
borde <- datos[c(indices_borde, indices_borde[1]), c("x", "y")]
dentro <- rep(TRUE, nrow(malla))
area_doble <- sum(borde$x[-nrow(borde)] * borde$y[-1] - borde$x[-1] * borde$y[-nrow(borde)])
for (i in seq_len(nrow(borde) - 1)) {
  cruz <- (borde$x[i + 1] - borde$x[i]) * (malla$y - borde$y[i]) -
          (borde$y[i + 1] - borde$y[i]) * (malla$x - borde$x[i])
  dentro <- dentro & (sign(area_doble) * cruz >= -1e-12)
}
extrapolacion <- !dentro
cat("\nMalla:", nrow(malla), "nodos; fuera de envolvente:", sum(extrapolacion), "\n")
graficar_malla <- function(escala = 1) {
  layout(1)
  ajustar_texto(escala)
  par(mar = c(3.5, 3.5, 2.3, 1), mgp = c(2, .6, 0))
  plot(malla$x, malla$y, pch = ".", col = ifelse(extrapolacion, "#C98080", "#C0C0C0"),
       asp = 1, xlab = "x (u.a.)", ylab = "y (u.a.)", main = "Malla y envolvente de las muestras")
  lines(borde, lty = 2)
  points(datos$x, datos$y, pch = 21, bg = "white", cex = .65)
}
mostrar(graficar_malla, 1500, 1500)

# ==================================================================
# 09. KRIGING SIMPLE: MEDIA FIJADA ----
# ==================================================================
# mean(z) es una aproximacion didactica a media conocida (script simple).
# Su incertidumbre de estimacion NO entra en la varianza KS calculada.
# signal=FALSE predice la variable, incluida su pepita en lugares nuevos;
# no la senal suavizada (signal=TRUE). Se usan las 100 observaciones.

ks <- krige.conv(geo, locations = malla,
  krige = krige.control(type.krige = "sk", beta = mu, obj.model = elegido),
  output = output.control(signal = FALSE, messages = FALSE))
cat("\nMedia fijada KS:", mu, "\n")
print(summary(ks$predict))
print(summary(ks$krige.var))

# ==================================================================
# 10. KRIGING ORDINARIO: MEDIA CONSTANTE DESCONOCIDA ----
# ==================================================================
# Mismos datos, modelo, malla y tratamiento de la pepita que KS.
# KO impone insesgamiento respecto de una media constante desconocida.
# No exige fijarla en la media aritmetica ni ajusta aqui una tendencia.

ko <- krige.conv(geo, locations = malla,
  krige = krige.control(type.krige = "ok", obj.model = elegido),
  output = output.control(signal = FALSE, messages = FALSE))
print(summary(ko$predict))
print(summary(ko$krige.var))

# Comparacion descriptiva por franjas. Un promedio de nodos de la malla
# no es una media del muestreo irregular ni una validacion predictiva.
franjas_predicciones <- rbind(
  resumir_franjas(malla$x, ks$predict, "x", "nodos_KS"),
  resumir_franjas(malla$y, ks$predict, "y", "nodos_KS"),
  resumir_franjas(malla$x, ko$predict, "x", "nodos_KO"),
  resumir_franjas(malla$y, ko$predict, "y", "nodos_KO")
)
print(franjas_predicciones, row.names = FALSE)

# ==================================================================
# 11. MAPAS CON ESCALAS COMUNES ----
# ==================================================================

lim_pred <- range(c(ks$predict, ko$predict))
lim_var <- range(c(ks$krige.var, ko$krige.var))
mapa <- function(valores, titulo, limites, pal) {
  par(mar = c(3.3, 3.5, 2.3, .3), mgp = c(2, .55, 0), tcl = -.25)
  image(eje, eje, matrix(valores, nrow = length(eje)), col = pal, zlim = limites,
        xlim = c(0, 1), ylim = c(0, 1), asp = 1, main = titulo,
        xlab = "x (u.a.)", ylab = "y (u.a.)", useRaster = TRUE)
  lines(borde, lty = 2, col = "#333333", lwd = 1.2)
  points(datos$x, datos$y, pch = 21, cex = .4, bg = "white", col = "#111111")
  box()
}
graficar_prediccion_simple <- function(escala = 1) {
  layout(matrix(1:2, 1), widths = c(1, .22))
  ajustar_texto(escala)
  mapa(ks$predict, "Predicci\u00f3n kriging simple", lim_pred, paleta)
  barra(lim_pred, paleta, "Predicci\u00f3n (u.a.)")
}
graficar_varianza_simple <- function(escala = 1) {
  layout(matrix(1:2, 1), widths = c(1, .22))
  ajustar_texto(escala)
  mapa(ks$krige.var, "Varianza kriging simple", lim_var, pal_var)
  barra(lim_var, pal_var, expression(paste("Varianza (u.a.", {}^2, ")")))
}
graficar_prediccion_ordinaria <- function(escala = 1) {
  layout(matrix(1:2, 1), widths = c(1, .22))
  ajustar_texto(escala)
  mapa(ko$predict, "Predicci\u00f3n kriging ordinario", lim_pred, paleta)
  barra(lim_pred, paleta, "Predicci\u00f3n (u.a.)")
}
graficar_varianza_ordinaria <- function(escala = 1) {
  layout(matrix(1:2, 1), widths = c(1, .22))
  ajustar_texto(escala)
  mapa(ko$krige.var, "Varianza kriging ordinario", lim_var, pal_var)
  barra(lim_var, pal_var, expression(paste("Varianza (u.a.", {}^2, ")")))
}
graficar_cuatro_mapas <- function(escala = 1) {
  layout(matrix(1:6, 2, byrow = TRUE), widths = c(1, 1, .30))
  ajustar_texto(escala)
  mapa(ks$predict, "Predicci\u00f3n kriging simple", lim_pred, paleta)
  mapa(ko$predict, "Predicci\u00f3n kriging ordinario", lim_pred, paleta)
  barra(lim_pred, paleta, "Predicci\u00f3n (u.a.)")
  mapa(ks$krige.var, "Varianza kriging simple", lim_var, pal_var)
  mapa(ko$krige.var, "Varianza kriging ordinario", lim_var, pal_var)
  barra(lim_var, pal_var, expression(paste("Varianza (u.a.", {}^2, ")")))
}
mostrar(graficar_prediccion_simple, 1700, 1500)
mostrar(graficar_varianza_simple, 1700, 1500)
mostrar(graficar_prediccion_ordinaria, 1700, 1500)
mostrar(graficar_varianza_ordinaria, 1700, 1500)
mostrar(graficar_cuatro_mapas, 2000, 1900)

# ==================================================================
# 12. VERIFICACION DE CALCULOS Y RESUMEN DE RESULTADOS ----
# ==================================================================
# Esta seccion revisa las formulas del kriging, pero NO evalua
# el error predictivo con datos nuevos ni realiza validacion cruzada.
# C contiene la covarianza estructural y la pepita en su diagonal.
# mu_GLS=(1'C^-1 z)/(1'C^-1 1) pondera segun covarianza espacial;
# mean(z) da igual peso a cada observacion. Son estimadores distintos.
# mu_GLS sirve para explicar KO; no reemplaza el beta fijado de KS.

D <- as.matrix(dist(datos[c("x", "y")]))
C <- cov.spatial(D, cov.model = elegido$cov.model, cov.pars = elegido$cov.pars)
diag(C) <- diag(C) + elegido$nugget
Cinv <- chol2inv(chol(C))
uno <- rep(1, nrow(datos))
den <- as.numeric(crossprod(uno, Cinv %*% uno))
mu_gls <- as.numeric(crossprod(uno, Cinv %*% z) / den)
distancias <- sqrt(outer(datos$x, malla$x, "-")^2 + outer(datos$y, malla$y, "-")^2)
c0 <- cov.spatial(distancias, cov.model = elegido$cov.model, cov.pars = elegido$cov.pars)
w <- Cinv %*% c0
suma_w <- colSums(w)
pred_sk <- mu + as.vector(crossprod(w, z - mu))
pred_ok <- mu_gls + as.vector(crossprod(w, z - mu_gls))
var_sk <- elegido$nugget + elegido$cov.pars[1] - colSums(c0 * w)
var_ok <- var_sk + (1 - suma_w)^2 / den
errores_verificacion <- c(pred_KS = max(abs(pred_sk - ks$predict)),
  pred_KO = max(abs(pred_ok - ko$predict)), var_KS = max(abs(var_sk - ks$krige.var)),
  var_KO = max(abs(var_ok - ko$krige.var)))
stopifnot(max(errores_verificacion) < 1e-7,
          all(ko$krige.var >= ks$krige.var - 1e-9), all(ks$krige.var >= 0))

diferencia <- ko$predict - ks$predict
stopifnot(max(abs(diferencia - (mu_gls - mu) * (1 - suma_w))) < 1e-7)
dist_min <- apply(distancias, 2, min)
resultados <- cbind(malla, KS = ks$predict, KO = ko$predict,
  var_KS = ks$krige.var, var_KO = ko$krige.var,
  diferencia = diferencia, distancia_vecino = dist_min, extrapolacion = extrapolacion)
imax <- which.max(abs(diferencia))
metricas <- c(mu_KS = mu, mu_GLS = mu_gls, puntos_malla = nrow(malla),
  nodos_extrapolacion = sum(extrapolacion), proporcion_extrapolacion = mean(extrapolacion),
  dmax = dist_max, mitad_dmax = mitad_dist_max, pares = sum(v$n),
  min_pares = min(v$n), max_pares = max(v$n),
  diferencia_absoluta_media = mean(abs(diferencia)), max_diferencia = max(abs(diferencia)),
  diferencia_x = malla$x[imax], diferencia_y = malla$y[imax],
  diferencia_KS = ks$predict[imax], diferencia_KO = ko$predict[imax],
  correlacion_superficies = cor(ks$predict, ko$predict),
  var_KS_media = mean(ks$krige.var), var_KO_media = mean(ko$krige.var),
  var_KS_min = min(ks$krige.var), var_KS_max = max(ks$krige.var),
  var_KO_min = min(ko$krige.var), var_KO_max = max(ko$krige.var),
  aumento_var_pct = 100 * (mean(ko$krige.var) / mean(ks$krige.var) - 1),
  var_KS_media_interior = mean(ks$krige.var[dentro]),
  var_KS_media_exterior = mean(ks$krige.var[extrapolacion]),
  var_KO_media_interior = mean(ko$krige.var[dentro]),
  var_KO_media_exterior = mean(ko$krige.var[extrapolacion]),
  KS_min = min(ks$predict), KS_max = max(ks$predict),
  KO_min = min(ko$predict), KO_max = max(ko$predict),
  max_var_x = malla$x[which.max(ko$krige.var)], max_var_y = malla$y[which.max(ko$krige.var)])
extremo <- function(valores, etiqueta, tipo, coordenadas = malla) {
  i <- if (tipo == "minimo") which.min(valores) else which.max(valores)
  data.frame(superficie = etiqueta, extremo = tipo, valor = valores[i],
             x = coordenadas$x[i], y = coordenadas$y[i])
}
extremos <- rbind(extremo(z, "observado", "minimo", datos), extremo(z, "observado", "maximo", datos),
  extremo(ks$predict, "pred_KS", "minimo"), extremo(ks$predict, "pred_KS", "maximo"),
  extremo(ko$predict, "pred_KO", "minimo"), extremo(ko$predict, "pred_KO", "maximo"),
  extremo(ks$krige.var, "var_KS", "minimo"), extremo(ks$krige.var, "var_KS", "maximo"),
  extremo(ko$krige.var, "var_KO", "minimo"), extremo(ko$krige.var, "var_KO", "maximo"))
print(metricas)
print(extremos, row.names = FALSE)
print(errores_verificacion)

# La menor varianza KS es condicional a la media fijada; no prueba mayor
# precision. KO incorpora la restriccion de media desconocida, pero ambos
# comparten limites por gradiente, isotropia adoptada y parametros estimados.
# Sin errores observados de prediccion, no se declara superioridad predictiva.
# Para media global desconocida se prefiere KO como supuesto mas adecuado
# al ejercicio; no elimina la limitacion de modelar un gradiente con media constante.

# ==================================================================
# 13. VERSIONES DE LOS PAQUETES Y EXPORTACION ----
# ==================================================================
# No instala paquetes ni crea archivos cuando exportar=FALSE.
# Exportar facilita las figuras/tablas del informe; no es necesario para
# reproducir los resultados ni para ver los graficos en RStudio.

versiones <- c(R = R.version.string, geoR = as.character(packageVersion("geoR")))
print(versiones)
print(sessionInfo())

exportar_resultados <- function() {
  dir.create(carpeta_salida, showWarnings = FALSE, recursive = TRUE)
  tablas <- list(estadisticas = estadisticas, franjas_muestras = franjas_muestras,
    franjas_predicciones = franjas_predicciones, variograma = tabla_variograma,
    comparacion_modelos = comparacion, sensibilidad = sensibilidad,
    soporte_variogramas = soporte_variogramas, registro_ajustes = registro_ajustes,
    resumen_convergencia = resumen_convergencia,
    incidencias_ajustes = incidencias, extremos = extremos,
    metricas = data.frame(medida = names(metricas), valor = unname(metricas)),
    predicciones_malla = resultados)
  for (nombre in names(tablas)) write.csv(tablas[[nombre]],
    file.path(carpeta_salida, paste0(nombre, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  guardar_figura <- function(nombre, dibujar, ancho, alto) {
    png(file.path(carpeta_salida, nombre), width = ancho, height = alto, res = 250, type = "cairo")
    on.exit(dev.off(), add = TRUE)
    par(family = "sans")
    dibujar()
  }
  guardar_figura("01_exploracion.png", graficar_diagnostico, 2100, 1100)
  guardar_figura("02_variogramas.png", graficar_modelos, 2100, 900)
  guardar_figura("03_mapas_kriging.png", graficar_cuatro_mapas, 2000, 1900)
  guardar_figura("04_mapa_histograma.png", graficar_exploracion, 2100, 940)
  guardar_figura("05_franjas.png", graficar_franjas, 2100, 940)
  guardar_figura("06_variograma_experimental.png", graficar_variograma_experimental, 2100, 900)
  guardar_figura("07_malla.png", graficar_malla, 1500, 1500)
  guardar_figura("08_prediccion_KS.png", graficar_prediccion_simple, 1700, 1500)
  guardar_figura("09_varianza_KS.png", graficar_varianza_simple, 1700, 1500)
  guardar_figura("10_prediccion_KO.png", graficar_prediccion_ordinaria, 1700, 1500)
  guardar_figura("11_varianza_KO.png", graficar_varianza_ordinaria, 1700, 1500)
  capture.output(sessionInfo(), file = file.path(carpeta_salida, "versiones_R_paquetes.txt"))
  capture.output(list(modelo_adoptado = seleccion, estadisticas = estadisticas,
    modelos_principales = comparacion, sensibilidad = sensibilidad,
    convergencia = resumen_convergencia, metricas = metricas,
    extremos = extremos, comprobacion_algebraica = errores_verificacion),
    file = file.path(carpeta_salida, "resumen_tecnico.txt"))
  cat("\nFiguras y tablas guardadas en:", carpeta_salida, "\n")
}
if (exportar) exportar_resultados()

# ==================================================================
# FIN. REFERENCIAS LOCALES DEL ENFOQUE ----
# ==================================================================
# Unidad 2/materia/Estimacion Kriging.pdf: p. 2 (media local, busqueda),
# p. 6 (franjas con conteos). Unidad 2/materia/Kriging.pdf: pp. 10 y 15
# (anisotropia y exploracion), p. 12 (parametros del variograma).
# Unidad 2/Kriging Ordinario.R: variograma, WLS y krige.conv.
# Unidad 2/Kriging simple.R: media muestral como aproximacion, limites.
# Las expresiones de phi, h95 y signal son convenciones del paquete geoR;
# no se atribuyen como contenido desarrollado formalmente en Unidad 2.
