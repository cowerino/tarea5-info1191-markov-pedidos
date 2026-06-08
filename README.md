# Tarea 5 — INFO1191 Simulación (UC Temuco, I-2026)

Simulación de un **sistema de distribución de pedidos (last-mile)** mediante una
**Cadena de Markov de primer orden absorbente**.

**Autores:** Roberto Nieves Tocornal, Benjamín Borgeaud
**Profesor:** Marcos Lévano

## Contenido
- `distribucion_pedidos.R` — simulador (resolución analítica + Monte Carlo + figuras)
- `trayectoria.png` — traza de eventos de un pedido de ejemplo
- `hist_pasos.png` — distribución de pasos hasta absorción
- `evolucion_estados.png` — evolución de la distribución de estados πₙ = π₀Pⁿ
- `resultados_resumen.csv`, `evolucion_estados.csv` — datos generados

## Modelo
Estados: Recibido → Preparación → En ruta → {Reintento} → Entregado / Devuelto.
Dos estados absorbentes (Entregado, Devuelto). Validación: las probabilidades de
absorción y los pasos esperados de la simulación Monte Carlo (n=10 000) coinciden
con la solución analítica vía la matriz fundamental N = (I−Q)⁻¹.

## Ejecución
```bash
Rscript distribucion_pedidos.R
```
Requiere R (≥ 4.0), sin paquetes externos.
