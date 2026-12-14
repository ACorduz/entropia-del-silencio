"""
Paso 4 - Extracción: von Neumann y SHA-256, con métricas antes/después.

Uso:
    python extractores.py mic_48000_16bit.wav --hmin <H_LSB_de_90B> [--fs 48000] [--max-seg 1200]

  --hmin : min-entropía POR BIT del LSB, la que reporta ea_non_iid sobre resultados/lsb.bin
           (línea "min(H_original, 1 X H_bitstring)" / "H_original").

Flujo crudo = el LSB de cada muestra (1 bit/muestra).
Salidas (en resultados/):
    crudo.bin  -> bits crudos empaquetados
    vn.bin     -> salida de von Neumann
    sha.bin    -> salida de SHA-256 (bloques de m bits crudos -> 256 bits)
    referencia_urandom.bin, referencia_lcg.bin -> mismo tamaño que sha.bin
    extraccion.csv -> tabla resumen
"""
import argparse
import hashlib
import math
import os

import numpy as np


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


def estadisticas(bits):
    """Métricas tipo `ent` sobre un vector de bits 0/1 (más autocorrelación y pares)."""
    n = len(bits)
    p1 = bits.mean()
    b = bits.astype(np.float64) - p1
    den = (b * b).sum()
    r1 = (b[:-1] * b[1:]).sum() / den if den > 0 else float("nan")
    # entropía por byte y chi-cuadrado sobre bytes (como `ent`)
    by = np.packbits(bits[: (n // 8) * 8])
    c = np.bincount(by, minlength=256)
    p = c[c > 0] / c.sum()
    h_byte = float(-(p * np.log2(p)).sum())
    esp = c.sum() / 256
    chi2 = float(((c - esp) ** 2 / esp).sum())
    # correlación serial entre bytes consecutivos (la misma métrica de `ent`)
    y = by.astype(np.float64) - by.mean()
    dy = (y * y).sum()
    r_byte = float((y[:-1] * y[1:]).sum() / dy) if dy > 0 else float("nan")
    # pares disjuntos 00/01/10/11
    m = (n // 2) * 2
    pares = bits[:m:2] * 2 + bits[1:m:2]
    cp = np.bincount(pares, minlength=4)
    return dict(n_bits=n, p1=p1, sesgo=p1 - 0.5, autocorr=r1, h_byte=h_byte, chi2=chi2, r_byte=r_byte,
                p00=cp[0] / cp.sum(), p01=cp[1] / cp.sum(), p10=cp[2] / cp.sum(), p11=cp[3] / cp.sum())


def von_neumann(bits):
    m = (len(bits) // 2) * 2
    a, b = bits[:m:2], bits[1:m:2]
    return a[a != b]  # 01 -> 0, 10 -> 1, 00/11 -> se descarta


def sha_condicionar(bits, m):
    """Cada bloque de m bits crudos -> 256 bits (SHA-256)."""
    n_bloques = len(bits) // m
    salida = bytearray()
    for i in range(n_bloques):
        bloque = np.packbits(bits[i * m:(i + 1) * m]).tobytes()
        salida += hashlib.sha256(bloque).digest()
    return np.unpackbits(np.frombuffer(bytes(salida), dtype=np.uint8))


def lcg_debil(n_bytes, semilla=12345):
    """LCG clásico mod 2^32 devolviendo el BYTE BAJO: periodo de ese byte = 256 (referencia negativa)."""
    x = semilla
    out = np.empty(n_bytes, dtype=np.uint8)
    for i in range(n_bytes):
        x = (1103515245 * x + 12345) & 0xFFFFFFFF
        out[i] = x & 0xFF
    return out


ap = argparse.ArgumentParser()
ap.add_argument("archivo")
ap.add_argument("--hmin", type=float, required=True, help="min-entropía por bit del LSB (de 90B)")
ap.add_argument("--fs", type=int, default=48000)
ap.add_argument("--max-seg", type=float, default=None, help="usar solo los primeros N segundos")
ap.add_argument("--saltar", type=float, default=2.0)
args = ap.parse_args()
os.makedirs("resultados", exist_ok=True)

x, args.fs = cargar_audio(args.archivo, args.fs)
ini = int(args.saltar * args.fs)
fin = None if args.max_seg is None else ini + int(args.max_seg * args.fs)
x = x[ini:fin]
seg = len(x) / args.fs
crudo = (x.astype(np.int32) & 1).astype(np.uint8)

vn = von_neumann(crudo)
# bloque SHA: m bits crudos con m * hmin >= 2 * 256 (margen x2 sobre la salida)
m = math.ceil(2 * 256 / args.hmin)
sha = sha_condicionar(crudo, m)

etapas = {"crudo (LSB)": crudo, "von Neumann": vn, "SHA-256": sha}

# referencias del mismo tamaño que la salida SHA
nb = len(sha) // 8
ref_u = np.frombuffer(os.urandom(nb), dtype=np.uint8)
ref_l = lcg_debil(nb)
etapas["/dev/urandom"] = np.unpackbits(ref_u)
etapas["LCG débil"] = np.unpackbits(ref_l)

for nombre, bits, archivo in [("crudo", crudo, "crudo.bin"), ("vn", vn, "vn.bin"), ("sha", sha, "sha.bin")]:
    np.packbits(bits).tofile(f"resultados/{archivo}")
ref_u.tofile("resultados/referencia_urandom.bin")
ref_l.tofile("resultados/referencia_lcg.bin")

print(f"\nAudio usado: {seg:.1f} s  |  H_min(LSB) = {args.hmin}  |  bloque SHA = {m} bits crudos -> 256 bits")
enc = f"{'etapa':14s} {'bits':>11s} {'bits/s':>9s} {'P(1)':>7s} {'autocorr':>9s} {'H/byte':>7s} {'chi2':>9s} {'corr byte':>9s}"
print(enc)
print("-" * len(enc))
filas = []
for nombre, bits in etapas.items():
    s = estadisticas(bits)
    tasa = s["n_bits"] / seg if nombre in ("crudo (LSB)", "von Neumann", "SHA-256") else float("nan")
    print(f"{nombre:14s} {s['n_bits']:11d} {tasa:9.0f} {s['p1']:7.4f} {s['autocorr']:+9.4f} "
          f"{s['h_byte']:7.4f} {s['chi2']:9.1f} {s['r_byte']:+9.4f}")
    filas.append([nombre, s["n_bits"], tasa, s["p1"], s["autocorr"], s["h_byte"], s["chi2"], s["r_byte"],
                  s["p00"], s["p01"], s["p10"], s["p11"]])

with open("resultados/extraccion.csv", "w", encoding="utf-8") as f:
    f.write("etapa,n_bits,bits_por_s,p1,autocorr_lag1,H_por_byte,chi2_bytes,corr_serial_byte,p00,p01,p10,p11\n")
    for r in filas:
        f.write(",".join(str(v) for v in r) + "\n")

print("\nchi2 de referencia (255 g.l.): ~255 ± 23. Fuera de ~[200, 310] es sospechoso:")
print("  muy alto = desviación de la uniforme; muy bajo = 'demasiado perfecto' (p. ej. un ciclo periódico).")
print("Entrada para ea_conditioning: n_in =", m, " n_out = 256  nw = 256  h_in =", round(m * args.hmin, 2))
print("Archivos en resultados/: crudo.bin vn.bin sha.bin referencia_urandom.bin referencia_lcg.bin extraccion.csv")
