# Código — Modelado cinético del bioproceso

Modelado cinético del cultivo de *Yarrowia lipolytica* (condición C/N = 75) para la producción de lípidos (SCO) a partir de glicerol.

## Scripts

- **`01_ajuste_logistico.py`** — Ajusta la ecuación logística de crecimiento a los datos de biomasa (`scipy.optimize.curve_fit`) y evalúa el R². Genera `ajuste_logistica.png`.
- **`02_modelo_completo_edos.py`** — Integra el sistema de EDOs del bioproceso (consumo de sustrato + cinética de Luedeking-Piret para lípidos y ácido cítrico) con `solve_ivp`, ajusta los parámetros con `minimize` (L-BFGS-B), calcula los errores estándar de los parámetros (jacobiano de los residuos) y valida el rendimiento termodinámico. Genera `ajuste_parametros_EDOs.png`.

## Ejecución

```bash
pip install -r ../requirements.txt
python 01_ajuste_logistico.py
python 02_modelo_completo_edos.py
```

## Resultados (C/N = 75)

| Variable | R² |
|---|---|
| Biomasa (logístico) | 0,9997 |
| Sustrato (glicerol) | 0,9995 |
| Lípidos | 0,9951 |
| Ácido cítrico | 0,9963 |

Validación termodinámica del rendimiento: Y_obs (0,210) < Y\*X/S (0,443) < Y_max (0,594). ✓
