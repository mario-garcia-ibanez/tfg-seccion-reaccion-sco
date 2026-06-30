"""
Ajuste de la ecuación logística de crecimiento (biomasa)
=========================================================
TFG — Diseño de la sección de reacción para la producción biotecnológica de
lípidos (SCO) a partir de glicerol con Yarrowia lipolytica · Condición C/N = 75.

Ajusta el modelo logístico de crecimiento a los datos experimentales de biomasa
por mínimos cuadrados no lineales (scipy.optimize.curve_fit), estima los errores
estándar de los parámetros a partir de la matriz de covarianza y evalúa la bondad
del ajuste (R²). Genera la figura 'ajuste_logistica.png'.

Parámetros del modelo:
    X0   : biomasa inicial            [g/L]
    mu_m : velocidad específica máx.  [h^-1]
    Cxm  : biomasa máxima (meseta)    [g/L]

Autor: Mario García Ibáñez
"""

import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt


def logistic_function(t, x0, mu_m, Cxm):
    return Cxm / (1 + ((Cxm - x0) / x0) * np.exp(-mu_m * t))


# Datos experimentales
t_exp  = np.array([0, 24, 48, 72])        # horas
Cx_exp = np.array([0, 9, 31, 35])

# datos excluidos (descenso -> lisis celular)
t_excluido  = 96    # h
Cx_excluido = 32    # g/L

# Valores iniciales para el ajuste (initial guesses)
p0 = [2, 0.5, 32]  # [x0, mu_m, Cxm]

# Se acota el problema para evitar que el optimizador encuentre soluciones no físicas
limites_inf = [1e-6, 1e-4, 1.0]      # límites inferiores
limites_sup = [10.0, 1.0,  100.0]    # límites superiores

# Ajuste por mínimos cuadrados no lineales (curve_fit): S = Σ (Cx_exp(ti) - Cx_modelo(ti))²
print("=" * 65)
print("AJUSTE DE LA ECUACIÓN LOGÍSTICA A LOS DATOS EXPERIMENTALES")
print("=" * 65)

popt, pcov = curve_fit(
    f      = logistic_function,   # función a ajustar
    xdata  = t_exp,               # datos experimentales de tiempo
    ydata  = Cx_exp,              # datos experimentales de concentración
    p0     = p0,                  # valores iniciales para el ajuste
    bounds = (limites_inf, limites_sup),  # límites para los parámetros
    maxfev = 10000                # número máximo de iteraciones
)

# Parámetros ajustados
X0, mu_m, Cxm = popt

# pcov es la matriz de covarianza; sus elementos diagonales son las varianzas
# de cada parámetro, y su raíz cuadrada es la desviación estándar (error).
perr = np.sqrt(np.diag(pcov))
print("\n  Parámetros ajustados:")
print(f"  X0    = {X0:.4f} ± {perr[0]:.4f} g/L")
print(f"  mu_m  = {mu_m:.4f} ± {perr[1]:.4f} h^-1")
print(f"  Cxm   = {Cxm:.3f} ± {perr[2]:.3f} g/L")

# Bondad del ajuste: R² = 1 - SS_res / SS_tot
#   SS_res = Σ (yi - f(ti))²   (suma de cuadrados de los residuos)
#   SS_tot = Σ (yi - media)²   (suma de cuadrados total)
Cx_pred = logistic_function(t_exp, *popt)
SS_res = np.sum((Cx_exp - Cx_pred) ** 2)
SS_tot = np.sum((Cx_exp - np.mean(Cx_exp)) ** 2)
R2 = 1 - SS_res / SS_tot
print("\n  Bondad del ajuste:")
print(f"  SS_res = {SS_res:.4f}")
print(f"  SS_tot = {SS_tot:.4f}")
print(f"  R²     = {R2:.6f}")

# Comparación del modelo con los datos experimentales
for ti, Cxi in zip(t_exp, Cx_exp):
    Cx_mod = logistic_function(ti, *popt)
    err = abs(Cxi - Cx_mod) / max(Cxi, 0.001) * 100 if Cxi > 0 else 0
    print(f"  {ti:<8.0f} {Cxi:<15.2f} {Cx_mod:<18.3f} {err:.1f}%")

# Predicción en t = 96 h (punto excluido) para comparar con la meseta
Cx_96_pred = logistic_function(t_excluido, *popt)
print(f"  {t_excluido:<8} {Cx_excluido} (excluido) {Cx_96_pred:<18.3f} (modelo predice meseta)")

# ---------------------------------------------------------------------------
# Gráfica del ajuste
# ---------------------------------------------------------------------------
t_fino = np.linspace(0, 100, 500)  # puntos finos para una curva suave

fig, ax = plt.subplots(1, 1, figsize=(8, 5))
ax.plot(t_exp, Cx_exp, 'ro', markersize=9, label='Datos experimentales', zorder=5)
ax.plot([t_excluido], [Cx_excluido], 'rx', markersize=11, markeredgewidth=2,
        label='Excluido (lisis celular)', zorder=5)
ax.plot(t_fino, logistic_function(t_fino, *popt), 'b-', linewidth=2, label='Ajuste logístico')
ax.set_xlabel('Tiempo (h)', fontsize=12)
ax.set_ylabel('Biomasa $C_x$ (g/L)', fontsize=12)
ax.set_title(
    f'Ajuste ecuación logística — C/N = 75\n'
    f'$\\mu_m$ = {mu_m:.3f} h$^{{-1}}$,  $C_{{xm}}$ = {Cxm:.1f} g/L,  '
    f'$X_0$ = {X0:.3f} g/L,  R² = {R2:.4f}',
    fontsize=11
)
ax.legend(fontsize=10)
ax.set_xlim(-5, 105)
ax.set_ylim(-2, 42)
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('ajuste_logistica.png', dpi=150)

# ---------------------------------------------------------------------------
# Resumen final
# ---------------------------------------------------------------------------
print("\n" + "=" * 65)
print("RESUMEN — PARÁMETROS AJUSTADOS (C/N = 75)")
print("=" * 65)
print(f"  X0    = {X0:.4f} g/L")
print(f"  mu_m  = {mu_m:.4f} h^-1")
print(f"  Cxm   = {Cxm:.3f} g/L")
print(f"  R²    = {R2:.6f}")
plt.show()
