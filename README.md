# Diseño de la sección de reacción para la producción biotecnológica de lípidos (SCO)

> **Trabajo Fin de Grado** · Grado en Ingeniería Química · Universidad Complutense de Madrid · 2026
> **Autor:** Mario García Ibáñez · **Tutora:** Victoria E. Santos Mazorra

Diseño de la sección de reacción de un proceso para producir **aceites unicelulares (SCO)** a partir de **glicerol** mediante la levadura oleaginosa *Yarrowia lipolytica*, una alternativa sostenible a los aceites vegetales (p. ej. el de palma). El trabajo abarca el **modelado cinético del bioproceso** en Python, el **dimensionamiento del biorreactor** y el **P&ID** de la sección de reacción.

---

## Contenido del repositorio

| Carpeta | Contenido |
|---|---|
| [`codigo/`](codigo/) | Scripts de Python del modelado cinético |
| [`memoria/`](memoria/) | Memoria técnica del TFG (PDF) |
| [`figuras/`](figuras/) | Figuras principales del trabajo |

---

## Modelado cinético (Python)

El bioproceso se modela en dos etapas:

1. **Crecimiento — ecuación logística** ([`01_ajuste_logistico.py`](codigo/01_ajuste_logistico.py)): ajuste de la biomasa por mínimos cuadrados no lineales (`scipy.optimize.curve_fit`). **R² = 0,9997**.
2. **Modelo completo — sistema de EDOs** ([`02_modelo_completo_edos.py`](codigo/02_modelo_completo_edos.py)): consumo de sustrato y producción de lípidos y ácido cítrico (cinética de Luedeking-Piret), integrado con `solve_ivp` y ajustado con `minimize` (L-BFGS-B). Incluye cálculo de **errores estándar** (vía jacobiano) y **validación termodinámica** del rendimiento.

![Modelo cinético completo del bioproceso](figuras/01_ajuste_cinetico.png)

---

## Resultados destacados

- **Ajustes con R² > 0,99** en las cuatro variables del bioproceso:

  | Variable | R² |
  |---|---|
  | Biomasa (logístico) | 0,9997 |
  | Sustrato (glicerol) | 0,9995 |
  | Lípidos | 0,9951 |
  | Ácido cítrico | 0,9963 |

- **Validación termodinámica** del rendimiento biomasa/sustrato: Y_obs (0,210) < Y\*X/S (0,443) < Y_max (0,594). ✓
- **Diseño del biorreactor R-101**: 12,4 m de altura, envolvente AISI 316L, 3 turbinas Rushton y accionamiento de 288 kW.
- **P&ID completo** de la sección de reacción, con lazos de control e instrumentación.

### P&ID de la sección de reacción
![P&ID de la sección de reacción](figuras/02_pid_seccion_reaccion.png)

### Diseño del reactor R-101
![Alzado en sección del reactor R-101](figuras/03_reactor_R101.png)

---

## Cómo ejecutar el código

```bash
pip install -r requirements.txt
python codigo/01_ajuste_logistico.py
python codigo/02_modelo_completo_edos.py
```

Requisitos: Python 3.10+ con `numpy`, `scipy` y `matplotlib`.

---

## Tecnologías

`Python` (NumPy · SciPy · Matplotlib) · `Excel` · `Draw.io` (P&ID)

---

## Autor

**Mario García Ibáñez** — Ingeniero Químico (Universidad Complutense de Madrid)

- LinkedIn: [mario-garcía-ibáñez-procesos](https://www.linkedin.com/in/mario-garc%C3%ADa-ib%C3%A1%C3%B1ez-procesos/)
- GitHub: [@mario-garcia-ibanez](https://github.com/mario-garcia-ibanez)
- mariog.iban@gmail.com

## Licencia

Código bajo licencia [MIT](LICENSE). La memoria técnica es obra académica del autor; se comparte con fines de divulgación y portfolio.
