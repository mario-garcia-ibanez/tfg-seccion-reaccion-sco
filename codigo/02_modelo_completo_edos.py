"""
Modelo cinético completo del bioproceso (sistema de EDOs)
=========================================================
TFG — Diseño de la sección de reacción para la producción biotecnológica de
lípidos (SCO) a partir de glicerol con Yarrowia lipolytica · Condición C/N = 75.

A partir de la ecuación logística de crecimiento ya ajustada (script
01_ajuste_logistico.py), este modelo integra el sistema de EDOs del bioproceso
y ajusta sus parámetros minimizando el error frente a los datos experimentales
de sustrato (glicerol), lípidos y ácido cítrico:

    - Consumo de sustrato            (ec. 3.12 de la memoria)
    - Producción de lípidos          (Luedeking-Piret, ec. 3.9)
    - Producción de ácido cítrico    (Luedeking-Piret, ec. 3.10)

Incluye el cálculo de los errores estándar de los parámetros (a partir del
jacobiano de los residuos) y una validación termodinámica del rendimiento
biomasa/sustrato. Genera la figura 'ajuste_parametros_EDOs.png'.

Autor: Mario García Ibáñez
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import matplotlib.pyplot as plt

# Se define primero la ecuación logística con los parámetros ya ajustados
Cx0  = 0.5230    # g/L
mu_m = 0.1297    # h^-1
Cxm  = 35.144    # g/L


def Cx_logistica(t):
    return Cxm / (1 + ((Cxm - Cx0) / Cx0) * np.exp(-mu_m * t))


def dCx_dt_logistica(t):
    Cx = Cx_logistica(t)
    return mu_m * Cx * (1 - Cx / Cxm)


# Se define el sistema de EDOs del bioproceso
def sistema_EDOs(t, y, params):
    Cs, CL, CCA = y
    alpha_L, beta_L, alpha_CA, beta_CA, Y_XS, ms = params

    Cx     = Cx_logistica(t)
    dCx_dt = dCx_dt_logistica(t)

    if Cs > 0.01:
        f = 1.0
    else:
        f = 0.0

    # Consumo de sustrato (ec. 3.12 de la memoria)
    dCs_dt  = -(1 / Y_XS) * dCx_dt - ms * Cx
    dCs_dt *= f   # se apaga si no hay sustrato

    # Producción de lípidos (Luedeking-Piret, ec. 3.9)
    dCL_dt  = alpha_L * dCx_dt + beta_L * Cx
    dCL_dt *= f   # también se apaga: sin sustrato no hay producción

    # Producción de ácido cítrico (Luedeking-Piret, ec. 3.10)
    dCCA_dt  = alpha_CA * dCx_dt + beta_CA * Cx
    dCCA_dt *= f

    return [dCs_dt, dCL_dt, dCCA_dt]


# Datos experimentales
t_exp   = np.array([0,  24,  48,  72,  96])    # tiempo (h)
Cs_exp  = np.array([150, 123, 46,  0,   0])    # glicerol (g/L)
CL_exp  = np.array([0,   0,   2.5, 5,   5])    # lípidos (g/L)
CCA_exp = np.array([0,   0,   18,  40,  40])   # ácido cítrico (g/L)

# Condiciones iniciales
Cs0  = 150.0   # glicerol inicial (g/L)
CL0  = 0.0     # lípidos iniciales
CCA0 = 0.0     # ácido cítrico inicial


# Función error para el ajuste de los parámetros
def funcion_error(params):
    sol = solve_ivp(
        fun      = lambda t, y: sistema_EDOs(t, y, params),  # pasa los parámetros sin que solve_ivp se queje
        t_span   = (0, 96),
        y0       = [Cs0, CL0, CCA0],
        t_eval   = t_exp,        # evaluar exactamente en los tiempos experimentales
        method   = 'RK45',       # Runge-Kutta de orden 4-5
        rtol     = 1e-4,
        atol     = 1e-6,
        max_step = 2.0
    )

    if not sol.success:
        return 1e10   # error enorme si la integración falla

    Cs_mod  = sol.y[0]
    CL_mod  = sol.y[1]
    CCA_mod = sol.y[2]

    # Suma de cuadrados normalizada por la varianza de cada variable, para evitar
    # que una variable domine el error total solo por tener valores más grandes
    err_Cs  = np.sum((Cs_mod  - Cs_exp ) ** 2) / np.var(Cs_exp )
    err_CL  = np.sum((CL_mod  - CL_exp ) ** 2) / np.var(CL_exp )
    err_CCA = np.sum((CCA_mod - CCA_exp) ** 2) / np.var(CCA_exp)

    return err_Cs + err_CL + err_CCA


print("=" * 65)
print("AJUSTE DE LOS PARÁMETROS DEL MODELO COMPLETO — C/N = 75")
print("=" * 65)

# Primero se definen los parámetros iniciales
p0 = [0, 0.005, 0, 0.02, 0.4, 0.05]

# Límites para los parámetros (todos positivos; alpha fijados a 0)
limites = [
    (0.0,    0.0),      # alpha_L  : g lípidos / g biomasa
    (0.0,    0.5),      # beta_L   : g lípidos / (g biomasa · h)
    (0.0,    0.0),      # alpha_CA : g CA / g biomasa
    (0.0,    0.5),      # beta_CA  : g CA / (g biomasa · h)
    (0.215,  0.590),    # Y_XS     : entre Y_obs y Y_max
    (0.0001, 1.0)       # ms       : g glicerol / (g biomasa · h)
]

# Optimización con L-BFGS-B (soporta límites)
resultado = minimize(
    fun     = funcion_error,
    x0      = p0,
    method  = 'L-BFGS-B',
    bounds  = limites,
    options = {'maxiter': 1000, 'ftol': 1e-8, 'disp': False}
)

# Parámetros óptimos
alpha_L, beta_L, alpha_CA, beta_CA, Y_XS, ms = resultado.x

print(f"\n  Convergencia: {resultado.success}")
print(f"  Iteraciones:  {resultado.nit}")
print(f"  Error final:  {resultado.fun:.6f}")

print("\n  Parámetros ajustados:")
print(f"  aL    = {alpha_L:.4f} g lípidos / g biomasa")
print(f"  bL    = {beta_L:.5f} g lípidos / (g biomasa · h)")
print(f"  aCA   = {alpha_CA:.4f} g CA / g biomasa")
print(f"  bCA   = {beta_CA:.5f} g CA / (g biomasa · h)")
print(f"  Y*X/S = {Y_XS:.4f} g biomasa / g glicerol")
print(f"  m*s   = {ms:.5f} g glicerol / (g biomasa · h)")

# Bondad del ajuste
sol_final = solve_ivp(
    fun     = lambda t, y: sistema_EDOs(t, y, resultado.x),
    t_span  = (0, 96),
    y0      = [Cs0, CL0, CCA0],
    t_eval  = t_exp,
    method  = 'RK45',
    rtol    = 1e-6,
    atol    = 1e-8,
    max_step= 1.0
)
Cs_pred  = sol_final.y[0]
CL_pred  = sol_final.y[1]
CCA_pred = sol_final.y[2]


def R2(exp, pred):
    SS_res = np.sum((exp - pred) ** 2)
    SS_tot = np.sum((exp - np.mean(exp)) ** 2)
    return 1 - SS_res / SS_tot


R2_Cs  = R2(Cs_exp,  Cs_pred)
R2_CL  = R2(CL_exp,  CL_pred)
R2_CCA = R2(CCA_exp, CCA_pred)

print("\n  Bondad del ajuste:")
print(f"  R² (sustrato)       = {R2_Cs:.4f}")
print(f"  R² (lípidos)        = {R2_CL:.4f}")
print(f"  R² (ácido cítrico)  = {R2_CCA:.4f}")

# ---------------------------------------------------------------------------
# Errores estándar de los parámetros ajustados
# ---------------------------------------------------------------------------
# minimize no devuelve la covarianza (a diferencia de curve_fit), así que se
# calcula linealizando el modelo en el óptimo:  C = sigma² · (Jᵀ·J)⁻¹
# donde J es el jacobiano de los residuos ponderados (diferencias finitas
# centradas) y sigma² = Σr² / (N − p) es la varianza residual.

def residuos(params):
    """Vector plano de residuos ponderados por la desviación estándar de cada variable."""
    sol = solve_ivp(
        fun     = lambda t, y: sistema_EDOs(t, y, params),
        t_span  = (0, 96),
        y0      = [Cs0, CL0, CCA0],
        t_eval  = t_exp,
        method  = 'RK45',
        rtol    = 1e-6,
        atol    = 1e-8,
        max_step= 1.0
    )
    r_Cs  = (sol.y[0] - Cs_exp ) / np.std(Cs_exp )
    r_CL  = (sol.y[1] - CL_exp ) / np.std(CL_exp )
    r_CCA = (sol.y[2] - CCA_exp) / np.std(CCA_exp)
    return np.concatenate([r_Cs, r_CL, r_CCA])


params_opt = resultado.x
p_par      = len(params_opt)          # nº de parámetros (6)
r0         = residuos(params_opt)     # residuos en el óptimo
N_dat      = len(r0)                  # nº total de puntos (15)

# Jacobiano por diferencias finitas centradas
J = np.zeros((N_dat, p_par))
for i in range(p_par):
    paso = 1e-5 * max(abs(params_opt[i]), 1e-6)
    p_mas = params_opt.copy(); p_mas[i] += paso
    p_men = params_opt.copy(); p_men[i] -= paso
    J[:, i] = (residuos(p_mas) - residuos(p_men)) / (2.0 * paso)

# Varianza residual, matriz de covarianza y errores estándar
sigma2  = np.sum(r0 ** 2) / (N_dat - p_par)
cov     = sigma2 * np.linalg.inv(J.T @ J)
errores = np.sqrt(np.diag(cov))

nombres  = ['aL', 'bL', 'aCA', 'bCA', 'Y*X/S', 'm*s']
unidades = [
    'g lípidos / g biomasa',
    'g lípidos / (g biomasa · h)',
    'g CA / g biomasa',
    'g CA / (g biomasa · h)',
    'g biomasa / g glicerol',
    'g glicerol / (g biomasa · h)'
]

print("\n" + "=" * 65)
print("ERRORES ESTÁNDAR DE LOS PARÁMETROS (intervalo ± 1σ)")
print("=" * 65)
for nombre, val, err, u in zip(nombres, params_opt, errores, unidades):
    if nombre in ('aL', 'aCA'):
        print(f"  {nombre:<6} = 0   (fijado — producción no asociada al crecimiento)")
    else:
        err_rel = 100.0 * err / abs(val) if val != 0 else float('inf')
        print(f"  {nombre:<6} = {val:.4f} ± {err:.4f}   ({err_rel:.1f} %)   {u}")

# Validación termodinámica: Y_obs (0.210) < Y*X/S < Y_max (0.594)
Y_obs = 0.210
Y_max = 0.594
print("\n" + "=" * 65)
print("VALIDACIÓN TERMODINÁMICA")
print("=" * 65)
print(f"  Y_obs (Dobrowolski)  = {Y_obs:.3f} g/g")
print(f"  Y*X/S (ajustado)     = {Y_XS:.3f} g/g")
print(f"  Y_max (balance e-)   = {Y_max:.3f} g/g")
if Y_obs < Y_XS < Y_max:
    print("  -> Se cumple Y_obs < Y*X/S < Y_max — termodinámicamente coherente")
else:
    print("  -> ATENCIÓN: la jerarquía de rendimientos NO se cumple")

# ---------------------------------------------------------------------------
# Gráfica de resultados (2x2)
# ---------------------------------------------------------------------------
t_fino = np.linspace(0, 96, 500)
sol_fina = solve_ivp(
    fun     = lambda t, y: sistema_EDOs(t, y, resultado.x),
    t_span  = (0, 96),
    y0      = [Cs0, CL0, CCA0],
    t_eval  = t_fino,
    method  = 'RK45',   # Runge-Kutta 4-5; suficiente para este sistema (no rígido)
    rtol    = 1e-6,
    atol    = 1e-8,
    max_step= 1.0
)

fig, axes = plt.subplots(2, 2, figsize=(13, 9))

# Biomasa (calculada a partir de la logística)
axes[0, 0].plot(t_exp, [0, 9, 31, 35, 32], 'ro', markersize=8, label='Experimental')
axes[0, 0].plot(t_fino, Cx_logistica(t_fino), 'b-', linewidth=2, label='Modelo logístico')
axes[0, 0].set_xlabel('Tiempo (h)')
axes[0, 0].set_ylabel('Biomasa $C_x$ (g/L)')
axes[0, 0].set_title('Biomasa (ajuste previo)')
axes[0, 0].legend()
axes[0, 0].grid(True, alpha=0.3)

# Sustrato
axes[0, 1].plot(t_exp, Cs_exp, 'ro', markersize=8, label='Experimental')
axes[0, 1].plot(t_fino, sol_fina.y[0], 'b-', linewidth=2, label='Modelo')
axes[0, 1].set_xlabel('Tiempo (h)')
axes[0, 1].set_ylabel('Glicerol $C_s$ (g/L)')
axes[0, 1].set_title(f'Sustrato (R² = {R2_Cs:.4f})')
axes[0, 1].legend()
axes[0, 1].grid(True, alpha=0.3)

# Lípidos
axes[1, 0].plot(t_exp, CL_exp, 'ro', markersize=8, label='Experimental')
axes[1, 0].plot(t_fino, sol_fina.y[1], 'b-', linewidth=2, label='Modelo')
axes[1, 0].set_xlabel('Tiempo (h)')
axes[1, 0].set_ylabel('Lípidos $C_L$ (g/L)')
axes[1, 0].set_title(f'Lípidos (R² = {R2_CL:.4f})')
axes[1, 0].legend()
axes[1, 0].grid(True, alpha=0.3)

# Ácido cítrico
axes[1, 1].plot(t_exp, CCA_exp, 'ro', markersize=8, label='Experimental')
axes[1, 1].plot(t_fino, sol_fina.y[2], 'b-', linewidth=2, label='Modelo')
axes[1, 1].set_xlabel('Tiempo (h)')
axes[1, 1].set_ylabel('Ácido cítrico $C_{CA}$ (g/L)')
axes[1, 1].set_title(f'Ácido cítrico (R² = {R2_CCA:.4f})')
axes[1, 1].legend()
axes[1, 1].grid(True, alpha=0.3)

plt.suptitle('Modelo cinético completo — C/N = 75', fontsize=13, y=1.00)
plt.tight_layout()
plt.savefig('ajuste_parametros_EDOs.png', dpi=150)
print("\n  Gráfica guardada: ajuste_parametros_EDOs.png")

# Resumen final
print("\n" + "=" * 65)
print("RESUMEN FINAL — TODOS LOS PARÁMETROS DEL MODELO (C/N = 75)")
print("=" * 65)
print("\n  Ecuación logística (sección 3.2.2):")
print(f"    X0    = {Cx0:.4f} g/L")
print(f"    mu_m  = {mu_m:.4f} h^-1")
print(f"    Cxm   = {Cxm:.3f} g/L")
print("\n  Luedeking-Piret y consumo de sustrato (esta sección):")
print("    aL    = 0   (fijado, producción no asociada al crecimiento)")
print("    aCA   = 0   (fijado, producción no asociada al crecimiento)")
print(f"    bL    = {beta_L:.5f} ± {errores[1]:.5f} g lípidos/(g biomasa·h)")
print(f"    bCA   = {beta_CA:.5f} ± {errores[3]:.5f} g CA/(g biomasa·h)")
print(f"    Y*X/S = {Y_XS:.4f} ± {errores[4]:.4f} g biomasa/g glicerol")
print(f"    m*s   = {ms:.5f} ± {errores[5]:.5f} g glicerol/(g biomasa·h)")
plt.show()
