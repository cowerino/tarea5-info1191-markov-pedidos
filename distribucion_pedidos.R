# ==============================================================================
# Tarea 5 - INFO1191 Simulacion - Semestre I-2026
# Simulacion de un sistema de distribucion de pedidos (last-mile)
# mediante una Cadena de Markov de primer orden absorbente.
#
# Roberto Nieves Tocornal - Benjamin Borgeaud
# Profesor: Marcos Levano
#
# Estados (ciclo de vida del pedido):
#   R = Recibido        (en centro de distribucion)
#   P = En preparacion  (picking / embalaje)
#   D = En ruta         (en reparto, intento de entrega)
#   I = Reintento       (entrega fallida, reprogramada)
#   E = Entregado       (absorbente)
#   V = Devuelto        (absorbente)
# ==============================================================================

set.seed(2026)                       # reproducibilidad
RNGkind("Mersenne-Twister")          # MT19937 explicito

estados <- c("R", "P", "D", "I", "E", "V")
n_est   <- length(estados)

# ---- Matriz de transicion de un paso P (filas = origen, col = destino) -------
P <- matrix(c(
  # R     P     D     I     E     V
  0.10, 0.90, 0.00, 0.00, 0.00, 0.00,   # R: espera en CD o pasa a preparacion
  0.00, 0.10, 0.90, 0.00, 0.00, 0.00,   # P: termina preparacion -> en ruta
  0.00, 0.00, 0.05, 0.20, 0.70, 0.05,   # D: entrega(0.70)/falla(0.20)/devuelve(0.05)
  0.00, 0.00, 0.75, 0.10, 0.00, 0.15,   # I: reprograma a ruta(0.75)/desiste(0.15)
  0.00, 0.00, 0.00, 0.00, 1.00, 0.00,   # E: absorbente
  0.00, 0.00, 0.00, 0.00, 0.00, 1.00    # V: absorbente
), nrow = n_est, byrow = TRUE, dimnames = list(estados, estados))

stopifnot(all(abs(rowSums(P) - 1) < 1e-12))   # cada fila es distribucion valida

cat("== Matriz de transicion P ==\n"); print(P)

# ==============================================================================
# 1) RESOLUCION ANALITICA (cadena absorbente, forma canonica)
#    P = [ Q  R_abs ]   con Q transitorios->transitorios, R_abs->absorbentes
#        [ 0   I    ]
#    N = (I - Q)^-1  matriz fundamental (visitas esperadas)
#    t = N * 1       pasos esperados hasta absorcion
#    B = N * R_abs   probabilidades de absorcion por estado absorbente
# ==============================================================================
trans <- c("R", "P", "D", "I")       # estados transitorios
abso  <- c("E", "V")                 # estados absorbentes

Q     <- P[trans, trans]
R_abs <- P[trans, abso]
I4    <- diag(length(trans))

N <- solve(I4 - Q)                    # matriz fundamental
t_abs <- N %*% rep(1, length(trans))  # pasos esperados a absorcion
B <- N %*% R_abs                      # prob. de absorcion

cat("\n== Matriz fundamental N = (I - Q)^-1 (visitas esperadas) ==\n"); print(round(N, 4))
cat("\n== Pasos esperados hasta absorcion (t = N 1) ==\n"); print(round(t_abs, 4))
cat("\n== Probabilidades de absorcion (B = N R) ==\n"); print(round(B, 4))

# Intentos de entrega esperados = visitas esperadas al estado D (col D de N),
# partiendo de R (un pedido entra siempre por R).
intentos_esp_R <- N["R", "D"]
cat(sprintf("\nIntentos de entrega esperados por pedido (visitas a D desde R): %.4f\n",
            intentos_esp_R))

# ==============================================================================
# 2) SIMULACION MONTE CARLO
#    Cada pedido inicia en R y avanza por muestreo inverso de la fila P[s, ]
#    hasta alcanzar un estado absorbente. Se registra la trayectoria,
#    el numero de pasos y el estado final.
# ==============================================================================
simular_pedido <- function(P, estados, s0 = "R", max_pasos = 1000) {
  s <- s0
  traza <- s
  pasos <- 0
  repeat {
    if (s == "E" || s == "V") break
    if (pasos >= max_pasos) break
    u <- runif(1)                              # transformada inversa categorica
    s <- estados[which(cumsum(P[s, ]) >= u)[1]]
    traza <- c(traza, s)
    pasos <- pasos + 1
  }
  list(traza = traza, pasos = pasos, final = s)
}

n_sim <- 10000
finales <- character(n_sim)
pasos   <- integer(n_sim)
visitas_D <- integer(n_sim)          # numero de intentos de entrega por pedido

set.seed(2026)                       # re-fija semilla antes del lote de simulacion
for (k in seq_len(n_sim)) {
  r <- simular_pedido(P, estados)
  finales[k]   <- r$final
  pasos[k]     <- r$pasos
  visitas_D[k] <- sum(r$traza == "D")
}

p_entregado <- mean(finales == "E")
p_devuelto  <- mean(finales == "V")
pasos_medio <- mean(pasos)
pasos_med   <- median(pasos)
intentos_medio <- mean(visitas_D)

cat("\n== Resultados Monte Carlo (n =", n_sim, "pedidos) ==\n")
cat(sprintf("P(Entregado) empirico : %.4f   (analitico %.4f)\n", p_entregado, B["R","E"]))
cat(sprintf("P(Devuelto)  empirico : %.4f   (analitico %.4f)\n", p_devuelto,  B["R","V"]))
cat(sprintf("Pasos a absorcion medio: %.4f  (analitico %.4f)\n", pasos_medio, t_abs["R",1]))
cat(sprintf("Pasos a absorcion mediana: %d\n", pasos_med))
cat(sprintf("Intentos de entrega medio: %.4f (analitico %.4f)\n", intentos_medio, intentos_esp_R))

# Intervalo de confianza 95% para P(Entregado) (proporcion, aprox. normal)
se_E <- sqrt(p_entregado * (1 - p_entregado) / n_sim)
ic_E <- p_entregado + c(-1, 1) * 1.96 * se_E
cat(sprintf("IC95%% P(Entregado): [%.4f, %.4f]\n", ic_E[1], ic_E[2]))

# ---- Guardar resumen a CSV ---------------------------------------------------
resumen <- data.frame(
  metrica = c("P_entregado", "P_devuelto", "pasos_medio", "intentos_medio"),
  empirico = c(p_entregado, p_devuelto, pasos_medio, intentos_medio),
  analitico = c(B["R","E"], B["R","V"], t_abs["R",1], intentos_esp_R)
)
write.csv(resumen, "resultados_resumen.csv", row.names = FALSE)

# distribucion de pasos a absorcion
write.csv(data.frame(pasos = pasos, final = finales, intentos = visitas_D),
          "resultados_trayectorias.csv", row.names = FALSE)

# ==============================================================================
# 3) VISUALIZACION DE EVENTOS
# ==============================================================================

# --- (a) Traza de eventos de un pedido de ejemplo (con reintento) -------------
# Se busca una trayectoria que incluya al menos un reintento, para ilustrar el
# evento de falla de entrega.
set.seed(7)
repeat {
  ej <- simular_pedido(P, estados)
  if (sum(ej$traza == "I") >= 1 && ej$final == "E") break
}
idx_estado <- match(ej$traza, estados)        # codigo numerico por estado

png("trayectoria.png", width = 1500, height = 850, res = 200)
op <- par(mar = c(4.2, 5.5, 2.2, 1))
plot(0:(length(ej$traza) - 1), idx_estado, type = "s", lwd = 2, col = "#1f4e79",
     xlab = "Paso (ciclo operativo)", ylab = "", yaxt = "n",
     main = "Traza de eventos de un pedido (con reintento)", ylim = c(1, 6))
points(0:(length(ej$traza) - 1), idx_estado, pch = 19, col = "#1f4e79", cex = 0.9)
axis(2, at = 1:6, labels = c("Recibido","Preparacion","En ruta","Reintento",
                             "Entregado","Devuelto"), las = 1)
abline(h = c(5, 6), lty = 3, col = "gray60")
par(op); dev.off()

# --- (b) Distribucion del numero de pasos hasta la entrega/devolucion ---------
png("hist_pasos.png", width = 1500, height = 850, res = 200)
op <- par(mar = c(4.2, 4.5, 2.2, 1))
hist(pasos, breaks = seq(min(pasos) - 0.5, max(pasos) + 0.5, by = 1),
     col = "#9dc3e6", border = "white",
     xlab = "Pasos hasta absorcion (entrega o devolucion)",
     ylab = "Frecuencia de pedidos",
     main = sprintf("Distribucion de pasos a absorcion (n = %d)", n_sim))
abline(v = pasos_medio, col = "red", lwd = 2, lty = 2)
legend("topright", legend = sprintf("media = %.2f pasos", pasos_medio),
       col = "red", lwd = 2, lty = 2, bty = "n")
par(op); dev.off()

# --- (c) Evolucion de la distribucion de estados en el tiempo -----------------
# pi_n = pi_0 P^n, partiendo de todos los pedidos en R.
n_pasos_evol <- 15
pi0 <- c(R = 1, P = 0, D = 0, I = 0, E = 0, V = 0)
distrib <- matrix(0, nrow = n_pasos_evol + 1, ncol = n_est,
                  dimnames = list(0:n_pasos_evol, estados))
distrib[1, ] <- pi0
Pn <- diag(n_est)
for (n in 1:n_pasos_evol) {
  Pn <- Pn %*% P
  distrib[n + 1, ] <- pi0 %*% Pn
}
write.csv(round(distrib, 5), "evolucion_estados.csv")

png("evolucion_estados.png", width = 1500, height = 900, res = 200)
op <- par(mar = c(4.2, 4.5, 2.2, 7), xpd = TRUE)
cols <- c("#1f4e79", "#2e75b6", "#9dc3e6", "#f4b183", "#70ad47", "#c00000")
matplot(0:n_pasos_evol, distrib, type = "l", lwd = 2, lty = 1, col = cols,
        xlab = "Paso n", ylab = expression(pi[n](estado)),
        main = "Evolucion de la distribucion de estados (pi_n = pi_0 P^n)")
legend("topright", inset = c(-0.22, 0), legend = c("Recibido","Preparacion",
       "En ruta","Reintento","Entregado","Devuelto"),
       col = cols, lwd = 2, bty = "n", cex = 0.85)
par(op); dev.off()

cat("\nFiguras generadas: trayectoria.png, hist_pasos.png, evolucion_estados.png\n")
cat("CSV generados: resultados_resumen.csv, resultados_trayectorias.csv, evolucion_estados.csv\n")

# trayectoria del pedido de ejemplo (para citar en el informe)
cat("\nTrayectoria del pedido de ejemplo (Anexo):\n")
cat(paste(ej$traza, collapse = " -> "), "\n")
cat("Distribucion de estados en pasos 0..5:\n")
print(round(distrib[1:6, ], 4))
