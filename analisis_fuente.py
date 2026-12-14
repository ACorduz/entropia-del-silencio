"""
Paso 2 - Caracterización de la fuente cruda (antes de cualquier extracción).

Uso:
    python analisis_fuente.py mic_48000_16bit.wav [--fs 48000] [--n 1000000]

Hace:
  * Estadísticas básicas de la señal (media, desviación, recorte).
  * Entropía de Shannon y min-entropía "ingenuas" (estimador plug-in) por muestra
    (16 bits y byte bajo) y por posición de bit (bit 0 = LSB ... bit 15 = signo).
  * Autocorrelación lag-1 de cada posición de bit.
  * Exporta los archivos para la herramienta NIST SP 800-90B:
        resultados/lowbyte.bin -> 1 byte por muestra (8 bits/símbolo)
        resultados/lsb.bin     -> 1 byte por muestra con valor 0/1 (1 bit/símbolo)
  * Gráfica resultados/entropia_por_bit.png y tabla resultados/entropia_por_bit.csv
"""
import argparse
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def cargar_audio(ruta, fs_defecto):
    """Lee .wav (PCM 16 bits) o .raw (int16 little-endian, mono). Devuelve (muestras, fs)."""
    if ruta.lower().endswith(".wav"):
        import wave
        try:
            with wave.open(ruta, "rb") as w:
                if w.getsampwidth() != 2:
                    raise SystemExit("El WAV debe ser PCM de 16 bits (Signed 16-bit PCM).")
                ch, fs = w.getnchannels(), w.getframerate()
                x = np.frombuffer(w.readframes(w.getnframes()), dtype="<i2")
        except wave.Error as e:
            raise SystemExit(f"No se pudo leer el WAV ({e}). Expórtalo como RAW (header-less), "
                             "Signed 16-bit PCM, y usa el .raw.")
        if ch > 1:
            print(f"AVISO: el WAV tiene {ch} canales; se usa solo el canal 1.")
            x = x.reshape(-1, ch)[:, 0]
        print(f"WAV leído: {fs} Hz, {len(x)} muestras ({len(x) / fs:.1f} s)")
        return x.copy(), fs
    return np.fromfile(ruta, dtype="<i2"), fs_defecto


def shannon(conteos):
    p = conteos[conteos > 0] / conteos.sum()
    return float(-(p * np.log2(p)).sum())


def min_entropia(conteos):
    return float(-np.log2(conteos.max() / conteos.sum()))


def h_bin(p1):
    p = np.array([p1, 1 - p1])
    p = p[p > 0]
    return float(-(p * np.log2(p)).sum())


ap = argparse.ArgumentParser()
ap.add_argument("archivo")
ap.add_argument("--fs", type=int, default=48000)
ap.add_argument("--n", type=int, default=1_000_000, help="muestras a analizar (90B usa 1e6)")
ap.add_argument("--saltar", type=float, default=2.0, help="segundos iniciales a descartar (transitorio)")
args = ap.parse_args()

os.makedirs("resultados", exist_ok=True)
x, args.fs = cargar_audio(args.archivo, args.fs)
ini = int(args.saltar * args.fs)
x = x[ini:ini + args.n]
if len(x) < args.n:
    print(f"AVISO: solo hay {len(x)} muestras útiles (se pidieron {args.n}).")
n = len(x)

# ---------- señal ----------
print(f"\n== Señal ({n} muestras = {n / args.fs:.1f} s a {args.fs} Hz) ==")
print(f"media = {x.mean():.2f} LSB   desv. estándar = {x.std():.2f} LSB")
print(f"mín/máx = {x.min()} / {x.max()}   recorte = {np.mean((x == 32767) | (x == -32768)) * 100:.4f} %")

# ---------- por muestra ----------
_, c16 = np.unique(x, return_counts=True)
u = x.astype(np.int32) & 0xFFFF
c8 = np.bincount(u & 0xFF, minlength=256)
print("\n== Entropía por muestra (plug-in, optimista) ==")
print(f"16 bits : Shannon = {shannon(c16):6.3f}  min-entropía = {min_entropia(c16):6.3f} bits/muestra"
      f"   ({len(c16)} valores distintos)")
print(f"byte bajo: Shannon = {shannon(c8):6.3f}  min-entropía = {min_entropia(c8):6.3f} bits/muestra (máx 8)")

# ---------- por posición de bit ----------
filas = []
for k in range(16):
    b = ((u >> k) & 1).astype(np.int8)
    p1 = b.mean()
    hs = h_bin(p1)
    hm = -np.log2(max(p1, 1 - p1))
    bc = b - b.mean()
    den = (bc * bc).sum()
    r1 = float((bc[:-1] * bc[1:]).sum() / den) if den > 0 else float("nan")
    filas.append((k, p1, hs, hm, r1))

print("\n== Por posición de bit (bit 0 = LSB, bit 15 = signo) ==")
print(" bit   P(1)    Shannon  min-ent  autocorr lag-1")
for k, p1, hs, hm, r1 in filas:
    print(f" {k:3d}  {p1:.4f}   {hs:.4f}   {hm:.4f}   {r1:+.4f}")
suma = sum(f[2] for f in filas)
print(f"\nSuma de Shannon por bit = {suma:.2f} bits  vs  Shannon por muestra = {shannon(c16):.2f} bits")
print("  -> si la suma es mayor, los bits NO son independientes (p. ej. bits altos = copia del signo).")

np.savetxt("resultados/entropia_por_bit.csv", np.array(filas), delimiter=",",
           header="bit,p1,shannon,min_entropia,autocorr_lag1", comments="", fmt="%.6f")

fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ks = [f[0] for f in filas]
ax[0].bar(np.array(ks) - 0.2, [f[2] for f in filas], 0.4, label="Shannon")
ax[0].bar(np.array(ks) + 0.2, [f[3] for f in filas], 0.4, label="Min-entropía")
ax[0].set_ylabel("bits / bit")
ax[0].set_ylim(0, 1.05)
ax[0].legend()
ax[0].set_title(f"Entropía marginal por posición de bit ({os.path.basename(args.archivo)})")
ax[1].bar(ks, [f[4] for f in filas], color="gray")
ax[1].axhline(0, color="k", lw=0.8)
ax[1].set_ylabel("autocorrelación lag-1")
ax[1].set_xlabel("posición de bit (0 = LSB)")
ax[1].set_xticks(ks)
fig.tight_layout()
fig.savefig("resultados/entropia_por_bit.png", dpi=150)

# ---------- exportar para SP 800-90B ----------
(u & 0xFF).astype(np.uint8).tofile("resultados/lowbyte.bin")
(u & 1).astype(np.uint8).tofile("resultados/lsb.bin")
print("\nExportado: resultados/lowbyte.bin (8 bits/símbolo) y resultados/lsb.bin (1 bit/símbolo)")
print("Gráfica:   resultados/entropia_por_bit.png")
