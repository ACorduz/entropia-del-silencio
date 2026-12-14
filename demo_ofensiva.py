"""
Paso 5 - Componente ofensivo: una semilla con poca min-entropía colapsa el espacio de claves.

Modelo: clave = SHA-256(semilla), con semilla uniforme de k bits.
La clave "parece" de 256 bits, pero solo hay 2^k claves posibles.

Uso:
    python demo_ofensiva.py

Hace:
  A) Fuerza bruta real para k = 16, 20, 24: el atacante conoce el método (Kerckhoffs)
     y enumera semillas hasta reproducir la clave de la víctima. Mide el tiempo.
  B) Extrapola el tiempo a k = 32, 40, 64, 128 con la tasa medida (hashes/s).
  C) Colisiones: genera N = 10 000 "dispositivos" con semillas de k bits y cuenta
     claves repetidas (lo que encontraron Heninger et al. en 2012), vs. lo esperado
     por la paradoja del cumpleaños N(N-1)/2^(k+1).
Salidas: resultados/demo_fuerza_bruta.png y tabla en consola.
"""
import hashlib
import os
import secrets
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("resultados", exist_ok=True)


def clave(semilla, k):
    return hashlib.sha256(semilla.to_bytes((k + 7) // 8, "big")).digest()


# ---------- A) fuerza bruta real ----------
print("A) Fuerza bruta real (clave = SHA-256(semilla de k bits))")
print("   k   intentos     tiempo (s)   hashes/s")
medidos = []
for k in (16, 20, 24):
    secreto = secrets.randbits(k)
    objetivo = clave(secreto, k)
    t0 = time.perf_counter()
    for s in range(2 ** k):
        if clave(s, k) == objetivo:
            break
    dt = time.perf_counter() - t0
    tasa = (s + 1) / dt
    medidos.append((k, s + 1, dt, tasa))
    print(f"  {k:2d}  {s + 1:10d}  {dt:12.3f}  {tasa:10.0f}")

tasa = max(m[3] for m in medidos)

# ---------- B) extrapolación ----------
print(f"\nB) Extrapolación con {tasa:,.0f} hashes/s (un solo núcleo, Python) - caso peor 2^k")
anio = 365.25 * 24 * 3600
ks_ext = (32, 40, 64, 128)
for k in ks_ext:
    t = 2 ** k / tasa
    txt = f"{t:,.0f} s" if t < 3600 else (f"{t / 3600:,.1f} h" if t < 86400 * 2 else
                                          (f"{t / 86400:,.1f} días" if t < anio else f"{t / anio:.2e} años"))
    print(f"  k = {k:3d}: {txt}")

# ---------- C) colisiones entre dispositivos ----------
N = 10_000
print(f"\nC) {N} dispositivos generan su clave con semillas de k bits")
print("   k   claves distintas   pares que colisionan (medido)   esperado N(N-1)/2^(k+1)")
for k in (16, 20, 24, 32):
    claves = [clave(secrets.randbits(k), k) for _ in range(N)]
    from collections import Counter
    cnt = Counter(claves)
    pares = sum(c * (c - 1) // 2 for c in cnt.values())
    esperado = N * (N - 1) / 2 ** (k + 1)
    print(f"  {k:2d}   {len(cnt):8d}            {pares:8d}                     {esperado:10.1f}")

# ---------- gráfica ----------
fig, ax = plt.subplots(figsize=(7, 4))
ks_all = list(range(8, 129, 4))
ax.semilogy(ks_all, [2 ** k / tasa for k in ks_all], "-", label="extrapolado (caso peor)")
ax.semilogy([m[0] for m in medidos], [m[2] for m in medidos], "o", label="medido")
for ref, txt in ((1, "1 s"), (3600, "1 h"), (anio, "1 año"), (1.38e10 * anio, "edad del universo")):
    ax.axhline(ref, color="gray", lw=0.6, ls="--")
    ax.text(126, ref * 1.5, txt, ha="right", fontsize=8, color="gray")
ax.set_xlabel("min-entropía de la semilla k (bits)")
ax.set_ylabel("tiempo de fuerza bruta (s)")
ax.set_title("Clave SHA-256 de 256 bits: la seguridad la fija la semilla")
ax.legend()
fig.tight_layout()
fig.savefig("resultados/demo_fuerza_bruta.png", dpi=150)
print("\nGráfica: resultados/demo_fuerza_bruta.png")
