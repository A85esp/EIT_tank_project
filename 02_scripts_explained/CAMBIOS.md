# Cambios respecto a los scripts originales

Los scripts originales están en la carpeta `02_scripts` del proyecto, sin modificar.
Esta carpeta, `02_scripts_explained`, contiene la versión explicada línea a línea (en inglés) y simplificada.

## Cómo usarla

1. Descomprime la carpeta dentro del proyecto, al lado de `02_scripts` y `03_data`.
2. Ejecuta `py 02_scripts_explained/run_all.py`.
   Usa `py` y no `python`: en tu ordenador, `python` abre la versión 3.14, que no tiene numpy.
3. Los resultados se guardan en `04_results`, la misma carpeta que usan los originales, y sustituyen a los anteriores.

Para entender el código, lee en este orden: `eit_common.py`, `01`, `02`, `03`, `ct_lungs.py`, `04`, `05`, `06`,
`fusion_build_tank.py`.

## Qué se ha comprobado

| Parte | Cómo se comprobó | Resultado |
|---|---|---|
| Pasos 1, 2, 3 y 6 | Con tus datos reales, original contra nuevo | Todos los números de `all_results.json` son idénticos |
| Pasos 4 y 5 | Con un CT sintético, porque el real no está en la carpeta | Números idénticos. Falta probarlos con el CT real |
| Fantoma ICRP (paso 3) | Con un fantoma sintético, por el mismo motivo | Números idénticos. Falta probarlo con el zip real |
| Script de Fusion | Comparando la estructura del programa | Mismo programa: solo hay comentarios nuevos. No se ha probado dentro de Fusion |

**Única diferencia con tus datos:** los puntos de `tank_outline_mm.csv` cambian como máximo 0.003 mm, y los valores de
`electrodes_32.csv`, 0.01 mm. Esos puntos también pasan a la versión en cm y al script de Fusion. No afecta a la
fabricación. El motivo está en el cambio 1.

## Cambios que hacen el código más fácil

### 1. Recorrer el contorno del tanque (`01_shape_model.py`)

Antes se calculaba a mano la longitud acumulada, se creaban 40 000 puntos y se buscaba el más cercano al esternón.
Shapely ya sabe recorrer una línea:

```python
# antes (resumen)
s = np.r_[0, np.cumsum(np.hypot(*np.diff(np.vstack([ring, ring[:1]]), axis=0).T))]
fine_s = np.linspace(0, s[-1], 40000, endpoint=False)
fine = np.c_[np.interp(fine_s, s, ...), np.interp(fine_s, s, ...)]
start = np.argmin(np.where(fine[:, 1] > 0, np.abs(fine[:, 0]), np.inf))
fine = np.roll(fine, -start, axis=0)

# ahora
sternum = LineString([(0, 0), (0, 1000)]).intersection(ring)
start = ring.project(sternum)
point = ring.interpolate((start + length) % ring.length)
```

Ahora el recorrido empieza exactamente en el esternón, y no en el punto más cercano de los 40 000. De ahí salen las
pequeñas diferencias en las coordenadas.

### 2. Parte del contorno que el cinturón no toca (`01_shape_model.py`)

Antes se medía la distancia de cada segmento a la forma convexa. Ahora es una resta de líneas:
`unit.exterior.difference(hull.exterior.buffer(1e-4))`.

### 3. Un solo bucle para los tres cortes (`01_shape_model.py`)

El modelo final se calcula al principio, así que cada corte se mide y se compara en el mismo bucle. Antes había dos.

### 4. Límites del ajuste (`02_first_model_superellipse.py`)

Los límites de los parámetros se pasan al optimizador (`bounds=`) en lugar de comprobarlos con un `if` largo.
La búsqueda global ya no refina su resultado (`polish=False`), porque lo hace la búsqueda local que viene después.

### 5. Fantoma dividido en funciones (`03_other_thoraces.py`)

Todo el análisis estaba seguido dentro de un `if`. Ahora son tres funciones: `fourth_intercostal_slice` (encuentra el
corte), `phantom_section` (mide un corte) y `analyse_phantom` (lo une todo).

### 6. Segmentación de los pulmones (`ct_lungs.py`)

- `regions(mask)` recorre las piezas de una máscara. Ese bucle estaba repetido.
- `body_without_skin` separa la búsqueda del cuerpo del resto del cálculo.
- `lungs_in_volume` encuentra los píxeles oscuros en un solo bucle por los cortes. Antes necesitaba tres recorridos.

### 7. Funciones comunes (`eit_common.py`)

- Nuevas: `save_table`, `save_columns`, `save_figure`, `load_results`, `width_and_depth` y `depth_fraction_behind`.
  Sustituyen código que estaba repetido en varios scripts.
- `radius` ya no ordena los ángulos, porque `np.interp` con `period` lo hace solo. Además acepta otros ángulos.
- `mirror` usa `np.roll` en lugar de interpolar, y `symmetrise` usa `mirror`.
- Eliminada `predicted_weight`, que no se usaba en ningún script.

### 8. Alturas del dibujo (`06_tank_design.py`)

Los textos «55 mm», «110 mm», «130 mm» y «total 140 mm» salen ahora de `HEIGHTS`. Si cambias una altura, el dibujo
cambia solo. Las alturas de `fusion_build_tank.py` se siguen cambiando aparte.

### 9. Estilo, en todos menos el de Fusion

- `from eit_common import *` se ha sustituido por la lista de lo que usa cada script, para ver de dónde sale cada función.
- Una instrucción por línea y nombres más claros, por ejemplo `area_right` en vez de `area_r`.

## Error corregido

**`run_all.py` sin `--icrp` borraba los resultados del fantoma.** El paso 3 reescribía la tabla solo con los tres bebés
y se perdían la fila del fantoma y los datos de sus pulmones. Ahora se conservan los guardados, y la figura sin fantoma
va a otro archivo, `fig_other_thoraces_no_phantom.png`.

Los originales de `02_scripts` siguen teniendo este error: usa esta versión, o ejecuta siempre con `--icrp`.

## Lo que no se ha simplificado, y por qué

- **Las dos búsquedas del paso 2.** Con una sola búsqueda local, 4 de 5 puntos de partida acababan en un error de
  aproximadamente 8.2 %. La búsqueda global seguida de la local llega al 6.7 %.
- **La media de los dos lados en `fourier_coefficients`.** Matemáticamente no hace falta, porque los cosenos ya eliminan
  la asimetría. Se mantiene porque es uno de los pasos que describe tu informe.
- **La línea `DATA` dentro del script de Fusion.** Leer un archivo sería más limpio, pero el script se pega en Fusion,
  fuera de la carpeta del proyecto, y no encontraría los archivos.
