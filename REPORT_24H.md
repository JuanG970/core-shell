# Simulador CsPbBr₃–PbS, versión 1 (24 de diciembre de 2026)

Modelo mínimo, **sin calibrar** contra experimentos de coraza. Todo lo que sigue son
escenarios del modelo, no predicciones ni recomendaciones de síntesis. No se usó DFT.

## Resultados principales

1. **La receta alcanza para una coraza delgada.** Con 63 µL de TMS₂S (0.30 mmol de S)
   y 1.26 mL de Cs-oleato, si todo el Cs termina en cubos de 10 nm y todo el S los
   cubre, el espesor es **0.88 nm (unas 3 capas)**. Con 30 % de rendimiento de
   núcleos serían 2.35 nm.
2. **Para 6 nm no basta con más azufre: el Pb se acaba antes.** Tras los núcleos
   quedan unos 0.48 mmol de Pb (si la purificación no lo retiró), que llegan a
   1.3 nm como máximo. Hacen falta 13.6 veces menos núcleos, o 13.6 veces más S
   **y** 8.5 veces más Pb.
3. **A 0.88 nm no se sabe dónde están los portadores.** El electrón está
   probablemente en PbS (6 de 7 variantes); el hueco queda en el núcleo en tres,
   en PbS en tres (banda de valencia −5.8 o −6.0 eV, pared de ligandos), y con
   masas constantes ambos siguen en el núcleo. Además, 3 capas está fuera del
   dominio del modelo.
4. **Mojado completo (θ = 0°) da coraza** en las 11 variantes, con suministro de
   0.01 y de 1 s⁻¹. La coraza uniforme está puesta en el modelo; lo que se comprueba
   es que las partículas libres no compiten con ella.
5. **Con θ = 135° se forman partículas de PbS separadas** en 10 de 11 variantes
   (suministro de 0.0001, 0.01 y 1 s⁻¹).
6. **Entre 15° y 90° no se puede concluir:** depende de parámetros sin medir.

## Estados electrónicos (R = 6.20 nm, esfera de igual volumen)

| Espesor de PbS | Electrón | Hueco | Gap de partículas independientes |
|---|---|---|---|
| 0 | núcleo | núcleo | 2.44 eV |
| 1 capa (0.30 nm) | núcleo | núcleo | 2.42 eV |
| 2–3 capas | PbS | núcleo | 2.13 a 1.77 eV |
| 4 capas o más | PbS | PbS | 1.47 a 0.54 eV |

- Los offsets locales son tipo I con PbS como pozo (ΔEc = −1.36 eV, ΔEv = +0.59 eV).
  La separación a 2–3 capas la produce el confinamiento, no el alineamiento.
- El electrón supera 50 % en PbS a 0.56 nm y el hueco a 1.06 nm. Según masas, pared
  de ligandos y banda de valencia: 0.36–0.92 nm y 0.68–1.46 nm. Con la banda de
  valencia del CsPbBr₃ en −6.0 eV ambos cruzan a 0.73 nm y la etapa separada
  desaparece.
- No incluye excitón: el gap no es el gap óptico.
- A 1–3 capas un modelo continuo está fuera de su dominio.
- Video: `results/growth_animation.mp4` (avanza el espesor, no el tiempo).

## Nucleación y crecimiento

Nucleación clásica homogénea y sobre un núcleo esférico (factor de Fletcher),
penalización por strain coherente, crecimiento limitado por difusión y balance de
azufre. Detalle en `docs/model.md`; mapas en `results/kinetics_map.png`.

- La difusión vacía la solución en menos de 1 ms, así que **el tiempo de reacción lo
  fija la liberación del precursor**, que no conocemos. Por eso se barre.
- **Toda coraza uniforme del mapa sale sin barrera:** con θ > 0 el núcleo crítico
  es menor que una unidad de PbS (f·n* < 1), o sea depósito directo de monómero,
  fuera de la teoría clásica. La teoría aplica donde hay barrera: pocos núcleos
  cubiertos, mezcla o partículas separadas.
- Las corazas a 45–60° exigen 10 s⁻¹ o más, probablemente más rápido de lo que un
  matraz de 22 mL se mezcla; el modelo supone mezcla perfecta.
- Velocidad mínima de suministro que da coraza, a 120 °C:

| θ | resultado |
|---|---|
| 0° | coraza a toda velocidad |
| 15° | coraza desde 0.1 s⁻¹; más lento, pocos núcleos cubiertos |
| 45° | coraza desde 10 s⁻¹ |
| 60° | coraza solo a 100 s⁻¹ |
| 75–90° | pocos núcleos cubiertos (a 90° y rápido, mezcla) |
| 105° o más | partículas de PbS separadas |

- En ángulos intermedios, **suministrar lento deja pocos núcleos con mucho PbS**:
  los primeros que nuclean consumen el azufre y el resto queda desnudo.
- **Qué cambia el resultado:** la solubilidad del monómero (×100: pocos núcleos a
  45–90°), la energía superficial (0.10 J/m²: partículas separadas a 90°) y el
  prefactor de nucleación (si cada sitio superficial puede nuclear, a 135° ya no
  salen partículas separadas sino pocos cubos cargados). Tabla:
  `results/kinetics_sensitivity.csv`.
- **Temperatura:** los mapas a 25, 75 y 120 °C se parecen, pero la solubilidad se
  dejó constante porque no hay datos. No sirven para elegir temperatura.

## Estructura

- Desajuste cubo sobre cubo: +1.19 %.
- Energía de deformación coherente por unidad de PbS: 6.5, 5.1 y 4.4 meV en (100),
  (110) y (111), frente a kT = 25.7 meV. Penaliza poco.
- d(200) = 0.297 nm (PbS) y 0.2935 nm (CsPbBr₃): 1.2 % de diferencia. **El
  espaciado por sí solo no demuestra epitaxia** en TEM.

## Qué medir para decidir entre escenarios

1. TEM/STEM-EDS a tiempos cortos: coraza, islas, pocos cubos cargados o partículas
   separadas. Acota θ.
2. Concentración de núcleos (rendimiento real): fija el espesor alcanzable.
3. Banda de valencia del CsPbBr₃ (UPS) en las mismas muestras: fija dónde están los
   portadores.
4. Velocidad de liberación del azufre: fija la escala de tiempo.

## Límites

Núcleos críticos de pocas unidades o menos de una (la teoría clásica no aplica ahí),
mezcla perfecta, una isla recoge todo el flujo de su núcleo, solubilidad,
energía superficial y radio hidrodinámico supuestos, sin disolución del núcleo ni
intercambio iónico, la cinética no limita por Pb, sin distribución de tamaños, sin química
de ligandos ni defectos.

## Reproducir

```bash
uv sync && uv run pytest && uv run python main.py
uv run python -m core_shell_sim.cli animate --output results/growth_animation.mp4
```
