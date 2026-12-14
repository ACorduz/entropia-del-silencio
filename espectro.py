"""
Paso 2b - Espectro de la fuente: ¿de dónde viene la estructura de los bits altos?

Uso:
    python espectro.py mic_48000_16bit.wav

Hace:
  * Densidad espectral de potencia (método de Welch) de la señal completa.
  * Marca 60 Hz y sus armónicos (red eléctrica en Colombia).
  * Lista los picos más fuertes por debajo de 2 kHz (zumbido, ventilador).
  * Compara la potencia en baja frecuencia (< 500 Hz) con la de alta (> 5 kHz).
Salida: resultados/espectro.png
"""
import os
import sys
import wave

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) < 2:
    sys.exit(__doc__)
ruta = sys.argv[1]
fs = 48000
if ruta.lower().endswith(".wav"):
    with wave.open(ruta, "rb") as w:
        fs, ch = w.getframerate(), w.getnchannels()
        x = np.frombuffer(w.readframes(w.getnframes()), dtype="<i2")
    if ch > 1:
        x = x.reshape(-1, ch)[:, 0]
else:
    x = np.fromfile(ruta, dtype="<i2")
x = x[2 * fs:].astype(np.float64)
x -= x.mean()

# Welch: promedio de periodogramas con ventana de Hann, segmentos de 1 s (resolución 1 Hz)
nseg = fs
ventana = np.hanning(nseg)
paso = nseg // 2
n_seg = (len(x) - nseg) // paso + 1
psd = np.zeros(nseg // 2 + 1)
for i in range(n_seg):
    seg = x[i * paso:i * paso + nseg] * ventana
    psd += np.abs(np.fft.rfft(seg)) ** 2
psd /= n_seg * fs * (ventana ** 2).sum()
f = np.fft.rfftfreq(nseg, 1 / fs)
psd_db = 10 * np.log10(psd + 1e-20)

# picos por debajo de 2 kHz (máximos locales que sobresalen > 10 dB de la mediana local)
picos = []
for i in range(5, int(2000 * nseg / fs)):
    vecinos = psd_db[max(0, i - 20):i + 21]
    if psd_db[i] == vecinos.max() and psd_db[i] - np.median(vecinos) > 10:
        picos.append((f[i], psd_db[i] - np.median(vecinos)))
picos.sort(key=lambda p: -p[1])

print(f"Señal: {len(x) / fs:.1f} s a {fs} Hz, {n_seg} segmentos de 1 s")
print("\nPicos destacados por debajo de 2 kHz (frecuencia, dB sobre el fondo local):")
for fr, sob in picos[:12]:
    marca = "  <- múltiplo de 60 Hz" if abs(fr / 60 - round(fr / 60)) * 60 <= 1 else ""
    print(f"  {fr:7.0f} Hz   +{sob:5.1f} dB{marca}")
if not picos:
    print("  (ninguno: el espectro es suave, sin tonos dominantes)")

bajo = psd[(f > 1) & (f < 500)].sum()
alto = psd[f > 5000].sum()
total = psd[f > 1].sum()
print(f"\nPotencia < 500 Hz : {100 * bajo / total:5.1f} % del total")
print(f"Potencia > 5 kHz  : {100 * alto / total:5.1f} % del total")
print("Mucha potencia en baja frecuencia -> muestras vecinas parecidas -> bits altos correlacionados.")

os.makedirs("resultados", exist_ok=True)
fig, ax = plt.subplots(figsize=(8, 4))
ax.semilogx(f[1:], psd_db[1:], lw=0.7)
for k in range(1, 9):
    ax.axvline(60 * k, color="red", lw=0.5, ls="--", alpha=0.6)
ax.text(62, psd_db[1:].max(), "60 Hz y armónicos", color="red", fontsize=8, va="top")
ax.set_xlabel("frecuencia (Hz)")
ax.set_ylabel("DEP (dB, LSB²/Hz)")
ax.set_title(f"Espectro del ruido del micrófono ({os.path.basename(ruta)})")
ax.set_xlim(5, fs / 2)
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig("resultados/espectro.png", dpi=150)
print("\nGráfica: resultados/espectro.png")
