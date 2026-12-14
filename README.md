# Entropía del silencio

Evaluación del ruido del micrófono de un computador portátil como **fuente de entropía física** para generar números aleatorios criptográficos. El proyecto mide la entropía de Shannon y la **min-entropía** (la métrica que importa en criptografía), compara extractores (von Neumann y SHA-256) y muestra qué ocurre cuando una clave se genera a partir de una semilla con poca entropía.

Proyecto del curso de Teoría de la Información. El artículo completo está en [`articulo.tex`](articulo.tex).

## Resultados principales

- Con 278 s de audio a 48 kHz y 16 bits, el **78 % de la potencia está por debajo de 500 Hz** (red eléctrica de 60 Hz y ventilador). Solo los bits de menor peso se comportan como ruido.
- El bit menos significativo (LSB) tiene una min-entropía ingenua de 0,996 bits/bit. Los estimadores de **NIST SP 800-90B** le asignan entre **0,766 y 0,845 bits/bit**.
- **Von Neumann** elimina el sesgo, pero no la correlación (χ² = 415).
- **SHA-256**, con el tamaño de bloque calculado a partir de la min-entropía medida, entrega **18 368 bits/s** con entropía completa.
- Con una semilla de solo 24 bits de min-entropía, una clave nominal de 256 bits se recupera por **fuerza bruta en unos 12 s**.

## Requisitos

- Python 3.9 o superior
- Paquetes: `numpy`, `matplotlib` y `sounddevice` (este último solo para capturar audio)

```bash
pip install numpy matplotlib sounddevice
```

Opcional: la herramienta [NIST SP 800-90B Entropy Assessment](https://github.com/usnistgov/SP800-90B_EntropyAssessment) (`ea_non_iid`, `ea_conditioning`) para estimar la min-entropía de forma oficial.

## Uso paso a paso

Ejecuta todos los scripts desde la raíz del proyecto. Las salidas se guardan en [`resultados/`](resultados/).

| Paso | Script | Qué hace |
|------|--------|----------|
| 1 | `captura.py` | Graba ruido del micrófono en un archivo `.raw` (int16, mono) |
| 2 | `analisis_fuente.py` | Calcula la entropía y la autocorrelación por posición de bit, y exporta los datos para NIST 90B |
| 2b | `espectro.py` | Calcula la densidad espectral de potencia y detecta 60 Hz y sus armónicos |
| 3 | *(externo)* | Ejecuta `ea_non_iid` de NIST sobre `resultados/lsb.bin` |
| 4 | `extractores.py` | Aplica von Neumann y SHA-256, y compara con `/dev/urandom` y con un LCG débil |
| 4b | `vn_correlacion.py` | Experimento sintético: von Neumann no corrige la correlación |
| 5 | `demo_ofensiva.py` | Fuerza bruta y colisiones con semillas de poca entropía |

### 1. Captura

Antes de grabar, desactiva la supresión de ruido y la ganancia automática del micrófono, y cierra las aplicaciones que usen audio.

```bash
python captura.py 48000 1200      # 20 min a 48 kHz
```

El repositorio ya incluye una captura lista para usar: `mic_48000_16bit.wav`.

### 2. Caracterización de la fuente

```bash
python analisis_fuente.py mic_48000_16bit.wav
python espectro.py mic_48000_16bit.wav
```

Generan `entropia_por_bit.png`, `entropia_por_bit.csv`, `espectro.png`, `lsb.bin` y `lowbyte.bin`.

### 3. Estimación oficial de min-entropía (NIST SP 800-90B)

```bash
ea_non_iid -v resultados/lsb.bin 1
```

El valor de `H_original` es la min-entropía por bit que se usa en el paso siguiente.

### 4. Extracción

```bash
python extractores.py mic_48000_16bit.wav --hmin 0.766
python vn_correlacion.py
```

Generan `crudo.bin`, `vn.bin`, `sha.bin`, las referencias (`referencia_urandom.bin`, `referencia_lcg.bin`), `extraccion.csv` y `vn_correlacion.csv`.

### 5. Demostración ofensiva

```bash
python demo_ofensiva.py
```

Genera `demo_fuerza_bruta.png`.

## Estructura

```
.
├── articulo.tex             # Artículo (formato IEEE)
├── mic_48000_16bit.wav      # Captura de ruido usada en el artículo
├── captura.py
├── analisis_fuente.py
├── espectro.py
├── extractores.py
├── vn_correlacion.py
├── demo_ofensiva.py
└── resultados/              # Gráficas, tablas CSV y flujos binarios generados
```

## Autor

Andrés Camilo Orduz Lunar
