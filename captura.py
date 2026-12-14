"""
Paso 1 - Captura de ruido del micrófono a un archivo .raw (int16, little-endian, mono).

Uso:
    python captura.py <frecuencia_Hz> <segundos>
Ejemplos:
    python captura.py 48000 1200     # 20 min a 48 kHz  (~115 MB)
    python captura.py 44100 600      # 10 min a 44.1 kHz (opcional)

Antes de grabar: desactivar supresión de ruido / ganancia automática del micrófono,
cerrar apps que usen audio y dejar el entorno en silencio (o anotar la condición).
"""
import sys
import time
import sounddevice as sd

if len(sys.argv) != 3:
    sys.exit(__doc__)

FS = int(sys.argv[1])
SEGUNDOS = float(sys.argv[2])
nombre = f"mic_{FS}_16bit.raw"

print("Dispositivo de entrada:", sd.query_devices(kind="input")["name"])
print(f"Grabando {SEGUNDOS:.0f} s a {FS} Hz -> {nombre}")

out = open(nombre, "wb")
problemas = 0


def callback(indata, frames, t, status):
    global problemas
    if status:  # overflow = se perdieron muestras; se reporta al final
        problemas += 1
    out.write(indata.tobytes())


with sd.InputStream(samplerate=FS, channels=1, dtype="int16",
                    blocksize=4096, callback=callback):
    inicio = time.time()
    while time.time() - inicio < SEGUNDOS:
        time.sleep(5)
        print(f"\r  {time.time() - inicio:6.0f} / {SEGUNDOS:.0f} s", end="", flush=True)

out.close()
print(f"\nListo. Bloques con advertencias (overflow): {problemas}")
