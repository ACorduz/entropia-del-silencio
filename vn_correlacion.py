"""
Paso 4b - ¿Corrige von Neumann la correlación? Experimento controlado con una fuente sintética.

Fuente: cadena de Markov binaria (cada bit repite al anterior con probabilidad q).
q = 0.5 -> bits independientes; q > 0.5 -> correlación positiva.

Uso:
    python vn_correlacion.py
Salida: tabla en consola + resultados/vn_correlacion.csv
"""
import os

import numpy as np

os.makedirs("resultados", exist_ok=True)
rng = np.random.default_rng(2026)
N = 4_000_000


def autocorr(v):
    v = v.astype(np.float64) - v.mean()
    return float((v[:-1] * v[1:]).sum() / (v * v).sum())


def markov(q, n):
    cambio = rng.random(n) >= q          # cambia de valor con prob 1-q
    return (np.cumsum(cambio) % 2).astype(np.uint8)


def von_neumann(b):
    m = (len(b) // 2) * 2
    a, c = b[:m:2], b[1:m:2]
    return a[a != c], np.bincount(a * 2 + c, minlength=4) / (m // 2)


print("  q    | entrada: P(1)  autocorr  P(01)   P(10)  | salida VN: P(1)  autocorr  tasa")
filas = []
for q in (0.5, 0.6, 0.7, 0.8, 0.9):
    b = markov(q, N)
    vn, pares = von_neumann(b)
    fila = (q, b.mean(), autocorr(b), pares[1], pares[2], vn.mean(), autocorr(vn), len(vn) / N)
    filas.append(fila)
    print(f"  {q:.1f}  |        {fila[1]:.4f}  {fila[2]:+.4f}  {fila[3]:.4f}  {fila[4]:.4f} |"
          f"          {fila[5]:.4f}  {fila[6]:+.4f}  {fila[7]:.3f}")

np.savetxt("resultados/vn_correlacion.csv", np.array(filas), delimiter=",", fmt="%.6f",
           header="q,p1_in,autocorr_in,p01,p10,p1_vn,autocorr_vn,tasa_vn", comments="")
print("\nError estándar de la autocorrelación de la salida VN ~ 1/sqrt(n_salida)")
