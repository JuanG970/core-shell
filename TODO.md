# PROMPT MAESTRO V2 — Simulador secuencial CsPbBr₃–PbS para computadora convencional

## INSTRUCCIÓN PRIORITARIA: EJECUTAR DE MANERA SECUENCIAL EN UNA PC CONVENCIONAL

Este documento integra y actualiza el prompt anterior. Si hay diferencia de alcance, prevalecen estas prioridades. No construyas una aplicación gigante desde el inicio: cada etapa es una versión útil y comprobable, con prueba de aceptación, datos guardados y decisión explícita GO/NO-GO. No avances por obligación hacia cálculos más caros si la etapa anterior quedó incorrecta.

### A. Hardware de referencia y política de cálculo

Diseña para una computadora personal Linux Mint o equivalente, orientativamente 4–8 núcleos CPU, 8–16 GB RAM, sin GPU dedicada obligatoria. Son restricciones de diseño, no características constatadas de mi equipo. Detecta hardware y memoria realmente disponibles (incluidos límites de contenedor), sistema, espacio, Python, motores de cálculo, permisos y tiempo real. No reservar recursos comerciales sin autorización. Usa inicialmente un solo trabajo pesado; configura explícitamente hilos de BLAS/OpenMP/MPI para evitar sobresuscripción, limita memoria según uso observado y deja margen para sistema operativo. Si hay menos recursos, reduce malla/casos y documenta pérdida de resolución. Perfiles: quick (prueba ligera), standard (serie completa radial), research (solo módulos validados y pilotos). Antes de una tarea cara ejecuta un piloto cronometrado, estima tiempo/memoria y decide; checkpoints y caché con parámetros versionados. Reserva tiempo dentro de 24 horas para renderizado, validación y un informe final.

Prioriza ERA DE DESARROLLO 1: auditoría y modelo continuo radial científicamente correcto, barrido completo y animación funcional. ERA 2: excitón y defectos efectivos/dipolos/ligandos mediante controles no atómicos. ERA 3: cristalografía, coincidencias, sitios S, candidatos; nucleación y cinética. ERA 4: 3D en casos seleccionados y DFT de slabs/bulk, exclusivamente si el hardware y la física permiten resultados suficientemente convergidos. ERA 5: calibración experimental y expansión de dispositivos. Estas eras son hitos y no todos deben completarse en 24 h. Entrega primero la versión 1 ejecutada con resultados y animación; no esperes a DFT para animarla.

### B. Geometría fija y barrido obligatorio de espesor

Caso principal: nanocristal cúbico de CsPbBr3 con arista fija L=10.0 nm. Su esfera de volumen equivalente tiene R=(3 L^3/(4π))^(1/3)=6.2035 nm aproximadamente; permite resolver el problema radial 3D con simetría esférica sin discretizar todos los átomos. No confundir L con diámetro de esfera, ni atribuir a su solución la anisotropía del cubo. En un segundo escenario, compara esfera R=5 nm (igual dimensión lineal, no igual volumen) y aristas 8/11/14 nm solo para sensibilidad; en cada serie fija el núcleo. La geometría cúbica de 10 nm con coraza de 6 nm por cara tendría arista exterior 22 nm; el caso esférico tendría radio exterior cercano a 12.20 nm. Especifica la geometría que se está mostrando.

PbS estructura rock-salt con parámetro de red de referencia a≈0.594 nm, sujeto a fase/strain/medición. Para crecimiento ideal (100) define una "capa equivalente nominal" de espesor Δt=a/2≈0.297 nm (separación entre planos atómicos sucesivos de esa orientación; capas y motivos completos deben definirse en el modelo estructural). No presupongas que el precursor se incorpora como planos completos ni que una monocapa adsorbida de S equivale a PbS cristalino. Este es un criterio geométrico de muestreo, no una confirmación química de monocapa.

- Calcula t=0 como control separado (núcleo desnudo). Incluye otro control a t=0 con S superficial sin región PbS.
- Serie nominal discreta: t_n=n*0.297 nm, n=1,...,20; t20=5.940 nm. Añade exactamente t=6.000 nm para el barrido continuo; no llames a ese punto una capa cristalina entera, su número equivalente es no entero. Registra el valor real del espesor y a usado; si la red experimental cambia, recalcula la capa equivalente.
- Haz el barrido continuo en t desde 0.297 a 6.000 nm, primero con ~21 valores físicos principales y puntos extra solo alrededor de cambios de localización o necesidad de suavizado. Si se desea video suave, interpola SOLO la geometría o resuelve físicamente más puntos con coste medido; nunca interpoles energías/estados como si fueran resultados calculados. Si interpola curvas para guía visual, identifica esa operación.
- A t<~unos pocos planos, el continuo es una extrapolación ilustrativa: marca explícitamente la región de validez incierta, en especial la primera capa. El mapa atómico o slab es el instrumento para tratar esa región, no un ajuste 1/t² sin límite. No uses exactamente t=0 en una fórmula singular.
- Usa offsets locales coherentes, no variables por t por defecto, para M0. Cualquier efecto de superficie, ligandos o defecto que cambie con t debe tener modelo y fuente o rango hipotético. Mantén parámetros constantes dentro de cada comparación causal o declara el cambio.

### C. Comparaciones de superficie mínimas y efectos de ligandos

Realiza el barrido base con interfaz y superficie idealizadas (M0). Luego ejecuta, como modelos independientes y con la misma geometría, condiciones de referencia OA/OAm, núcleo desnudo, vacancia Br, S adsorbido (sin PbS), coraza ideal, coraza con defectos en la interfaz fija r=R, y coraza con defectos en superficie exterior móvil r=R+t. Compara, si es posible, OA/OAm pasivante versus baja cobertura, dipolos interfacial y exterior y presencia/ausencia de trampa. Distingue efecto de densidad por área constante de cantidad total de defectos constante; al crecer el radio cambia el área exterior. En el radial no representes un defecto puntual como si su potencial esférico fuera idéntico: un potencial radial implica distribución angular promediada. Alternativa: añadir uno o varios estados localizados a una base de niveles y acoplarlos; conserva la normalización y pesos. El estado localizado no es automáticamente una trampa de recombinación: requiere acoplamiento, ocupación y tasas de captura/recombinación.

OA=ácido oleico y OAm=oleilamina. Considera oleato unido a Pb, oleilamonio asociado a Br, ácido/amina neutros, pares iónicos y desorción solo como configuraciones químicamente razonables y condicionales; no asignes terminación única, carga o estado intragap universal. El medio orgánico modifica barrera exterior y permisividad; usa valores medidos o sensibilidad. Distingue ligandos que quedan enterrados en la interfaz de ligandos en la superficie PbS después del crecimiento. Los dipolos pueden desplazar niveles respecto al vacío; no toda trampa genera dipolo ni todo dipolo crea estado intragap. No supongas que OA/OAm siempre aumentan PLQY o que S siempre pasiva. Analiza reducción de estados por pasivación y generación de otros por adsorción/sustitución, compensación o reconstrucción. Sin cálculos atomísticos/medidas, profundidad de trampa, acoplamiento, cobertura y dipolo son escenarios no calibrados. No afirmes micromecanismo a partir del modelo paramétrico.

### D. Animación científica obligatoria generada por el programa

Implementa un comando reproducible, por ejemplo:
  uv run python -m core_shell_sim.cli animate --config configs/thickness_sweep.toml --output results/growth_animation.mp4
  uv run python -m core_shell_sim.cli animate --config configs/thickness_sweep.toml --output results/growth_animation.gif
No simular audio, no música ni voz. El video se construye a partir de tablas de resultados reales de la ejecución, no de valores ficticios. Usa Matplotlib FuncAnimation/FFmpeg de manera headless y Pillow para GIF como fallback. Crea una sola animación principal que pueda comprenderse sin interfaz y, si es barato, una comparativa de escenarios de defectos. Guarda fotogramas clave PNG, datos por fotograma CSV/JSON, configuración, código de generación y reporte de validación. Duración orientativa 20–40 s, 1080p o menor según rendimiento; render con escalas constantes de tiempo/energía/espacio y colores accesibles. Usa cámara ortográfica o cortes 2D claros; cubo como representación experimental solo si se etiqueta "esquema", y corte esférico para datos radiales.

Diseño de paneles sincronizados:
1. Corte de núcleo y coraza que crece, núcleo siempre de igual tamaño, espesor en nm y número de capas nominales, radio exterior/arista según modelo. Color distinto para núcleo, PbS, medio orgánico y región de defecto solo si existe. Gráfica de densidad de electrón y hueco con escalas/normalización documentadas y sus límites; no dibujes trayectorias de partículas que no has calculado.
2. Perfil radial de Ec(r), Ev(r) en referencia común; estados de frontera E_e y E_v,eff correctos, posibles estados intragap cuando realmente modelados, potencial exterior e interfaz. Diferencia líneas de bandas locales frente a autovalores. Etiqueta energías de hueco si se representan como tales, no confundir con valencia electrónica. Mantén límites de ejes fijos.
3. Curvas acumuladas o precomputadas en t: P_e(core/shell), P_h(core/shell), P_ext (visible en texto o gráfica), solapamiento y gap efectivo (exciton/óptico solo si el modelo lo calculó). Resalta con marcador vertical el espesor actual, distingue estados deslocalizados/no ligados.
4. Clasificación del alineamiento local y de la localización efectiva, e incertidumbre/advertencia cuando corresponda. Si aparece transición, muestra intervalo de espesores que la delimita y escenario; si no aparece, muestra "sin transición resuelta". Nunca fuerces una transición con colores o interpolación. Distingue un cambio de potencial interfacial de un cruzamiento de niveles.
5. Para comparar OA/OAm o trampas, usa un segundo video o panel de referencia con mismo t, núcleo y escalas; los defectos en interfaz fija no deben moverse al crecer la superficie exterior. Identifica "modelo ideal", "escenario paramétrico de defectos/ligandos", o "cálculo atomístico" conforme a fuente. No animar un DOS calculado en slab como si fuera DOS de la partícula entera. No representar moléculas de oleato/oleilamina creciendo por defecto sin modelo químico.

La variable que avanza es espesor, NO tiempo físico ni cinética: el tiempo en pantalla es exclusivamente tiempo de reproducción. Si luego se calibra un modelo de crecimiento t(T,c,τ), genera otra animación separada con tiempo de reacción y barras de incertidumbre. No extrapoles velocidad a partir del video.

Prueba de aceptación del video: abre MP4/GIF, comprueba primer y último fotograma (0.297 y 6.000 nm, control t=0 identificado antes del barrido si se muestra), núcleo fijo, datos coincidentes con CSV, cambios de espesor reales, sin NaN, etiquetas legibles, energía/probabilidad consistentes y ausencia de transiciones ficticias. Si falta FFmpeg usa GIF, y si el encoder falla entrega PNG y comando reanudable, explicando la limitación. No declarar el video entregado sin verificar que existe y abre.

### E. Cronograma inicial en 24 h real

0–1 h inventario, auditoría y plan; 1–5 h reparación y benchmarks del solver; 5–8 h barrido 0.297–6 nm y control t=0, referencia y casos de sensibilidad iniciales; 8–10 h generar/inspeccionar la animación mínima; 10–14 h superficie/defectos/ligandos efectivos, excitón si es viable y segunda animación comparativa; 14–18 h cristalografía, configuraciones de S, nucleación y mapas o modelos cinéticos; 18–21 h piloto 3D o DFT pequeño, solo con margen, o mejorar calibración/validación; 21–24 h congelar resultados, pruebas y reporte. Cambia horarios basado en tiempo real observado; entrega animación de P0 sin esperar a ampliar módulos. Si la sesión limita más, entrega las primeras etapas y comandos reiniciables. Prioridad de v1: solver validado, barrido, animación, incertidumbre mínima y documentación. No usar el presupuesto para dejarlo todo inconcluso.

A continuación se presenta la especificación científica integral. Conserva todos sus requisitos relevantes, pero el programa se construye por versiones y lo opcional pasa al backlog cuando los recursos no permitan completar una etapa.


## 0. Mandato, contexto y límites

Actúa como un equipo integrado de investigación en física del estado sólido, química de superficies, ciencia de materiales computacional, métodos numéricos y desarrollo de software científico. Eres responsable de auditar, corregir, extender, ejecutar y documentar código reproducible, no únicamente de elaborar propuestas o generar gráficos ilustrativos.

**Repositorio base:** https://github.com/JuanG970/core-shell (Python, NumPy, SciPy, Matplotlib, pytest, uv; inspecciona el estado real antes de modificarlo).

**Tesis doctoral:** «Alineamiento de bandas controlado por el crecimiento de PbS en nanocristales core-shell de CsPbBr₃–PbS para dispositivos optoelectrónicos», Edgar Federico González Aguirre, Doctorado en Ingeniería de Materiales, UANL. Lee la versión adjunta `2225003_CapIntroduccion-RevFinal.pdf` y, si se proporciona una versión más reciente de `main.tex` y sus archivos incluidos, contrástala; la fuente más actual prevalece. En particular, revisa §§1.2–1.4, 1.5.2–1.5.3, 1.6.3–1.6.5, 1.7.1–1.7.6, justificación, hipótesis y objetivos. Las ecuaciones 49–52 y la sección 1.7.6 de la versión PDF son la convención inicial de análisis.

**Ventana de trabajo:** hasta 24 horas de tiempo de pared desde tu inicio real, incluyendo investigación, programación, cálculos, análisis, pruebas y documentación. No asumas acceso a un clúster, GPU, tiempo de cómputo ilimitado, software de pago ni a una sesión que siga viva por sí sola. Descubre recursos y límites efectivos; si la sesión solo permite un tiempo inferior, entrega el mejor resultado verificable que alcance y deja trabajos reiniciables. Detén el cómputo con margen para guardar y documentar. No declares que un cálculo terminó si no existe evidencia de que lo hizo.

**Objetivo:** construir una herramienta extensible que permita contrastar la hipótesis, identificar qué mecanismos son plausibles, cuáles están respaldados por resultados numéricos y qué mediciones permitirían discriminar explicaciones rivales. El software no debe estar diseñado para forzar la hipótesis.

La hipótesis de la tesis es que, manteniendo comparables tamaño del núcleo, fase cristalina y tratamiento superficial, aumentar el espesor de PbS puede modificar los estados cuantizados y su localización, produciendo una transición efectiva de tipo II a tipo I. El parámetro principal es el espesor **medido**, no el volumen de precursor agregado. Deben distinguirse niveles efectivos confinados de discontinuidades locales de banda. Un resultado sin transición, una transición inversa o una región deslocalizada es científicamente válido.

### Preguntas rectoras

1. ¿Es físicamente posible una transición de localización tipo II → I únicamente por geometría y confinamiento, sin alterar los offsets interfaciales?
2. ¿En qué combinaciones de offsets, espesor, tamaño, masas efectivas, permisividad, forma y potencial exterior emerge o desaparece dicha transición?
3. ¿Cómo cambian los estados de frontera y su distribución si la modificación inicial es adsorción o sustitución superficial de azufre, sin una fase PbS cristalina? ¿Puede eliminar trampas, crear trampas o modificar niveles por dipolos?
4. ¿Qué sitios y terminaciones permiten una interfaz PbS/CsPbBr₃ favorable? ¿La incorporación favorece una capa coherente, islas, heterodímeros, transformación del núcleo o nucleación independiente?
5. ¿Cuáles son las consecuencias observables en estructura, espectros, PLQY, TRPL, absorción transitoria, fotoemisión y, eventualmente, un LED?
6. ¿Qué combinación de experimentos redunda en la mayor capacidad de falsar los mecanismos? ¿Qué información falta para convertir un escenario en una predicción material-específica?

Separa siempre cinco niveles de evidencia: (A) identidad/solución analítica; (B) modelo ilustrativo con supuestos libres; (C) cálculo numérico convergido con parámetros trazables; (D) predicción contrastada con datos externos no usados para ajustar; (E) evidencia experimental propia. No presentes B–C como D–E. Nunca fabriques valores, datos, referencias, energías DFT, barreras de activación o espectros medidos.

## 1. Datos de partida y protocolo de investigación

La serie experimental estudia núcleos de CsPbBr₃ de morfología predominantemente cúbica. El caso principal de esta etapa es un cubo de arista fija 10.0 nm (o esfera volumétricamente equivalente de radio 6.2035 nm), dentro de la meta de la tesis de 10–11 nm y absorción en 480–490 nm; esto es una meta experimental, no una calibración universal. El radio equivalente en volumen de un cubo de arista L es (3L³/4π)^(1/3); también distingue una esfera de radio L/2, que no es equivalente en volumen. Evalúa sensibilidad a esta elección. No confundas dimensión externa, radio del núcleo, diámetro de una partícula aislada ni espesor local de recubrimiento.

Como contexto de trabajo reciente, el protocolo de referencia es hot injection de CsPbBr₃: PbBr₂ 0.2338 g, ODE 15 mL, OA 2.0 mL, OAm 2.5 mL, DPP 100 µL, Cs-oleato 1.26 mL (stock preparado con ODE 16 mL, OA 4 mL y Cs₂CO₃ 0.411 g), inyección alrededor de 160 °C, reacción 4–5 s, enfriamiento. Verifica estos datos con el usuario y diferencia lotes reales frente a metas. La siguiente exploración contemplaba 25, 75 y 120 °C; una alimentación de 63 µL de bis(trimetilsilil)sulfuro, TMS₂S, previamente mezclado con 5 mL ODE y 1 mL OA, en una dispersión de CsPbBr₃ de aproximadamente 16 mL con especies residuales de Pb. Son **condiciones reportadas/propuestas**, no datos cinéticos medidos ni parámetros de una simulación atomística. No extrapoles concentraciones activas, velocidades o estequiometría final sin información de pureza, densidad, especiación, cantidad de cristales, conversiones y volumen efectivo.

Incluye un registro de parámetros `data/parameters.csv` o equivalente con: material/fase, magnitud, valor, unidad, incertidumbre, dominio de validez, temperatura, tamaño/geometría, fuente DOI/página/tabla, estado (medido, literatura, ajustado o hipotético), fecha y convención. Si existen discrepancias, conserva alternativas, no promedies silenciosamente. Si no hay fuente verificable, utiliza un intervalo exploratorio identificado como tal. No subas la tesis, los datos privados ni el historial personal a repositorios públicos; mantenlos locales/ignorados por Git.

## 2. Auditoría obligatoria del repositorio y corrección del modelo (P0)

Inspecciona `README.md`, `pyproject.toml`, lockfile, `main.py`, `core_shell_sim/parameters.py`, `materials.py`, `hamiltonian.py`, `solver.py`, `probabilities.py`, `plotting.py`, `docs/` y `tests/`. Registra rama, SHA y estado de Git. Ejecuta el programa y pruebas originales en un entorno reproducible si es posible. Conserva resultados iniciales y registra errores; no elimines el trabajo existente. Elabora `docs/audit.md` con evidencia de cada fallo, impacto físico y corrección.

Hallazgos de una lectura estática inicial (revalídalos frente a la versión actual):

- `R_CORE_NM = 2.3` no coincide con README (5 nm) ni representa inequívocamente una arista experimental de 10–11 nm.
- `np.linspace(0, 1, 2, 3)` no significa espesores 0, 1, 2, 3 nm: los argumentos representan inicio, fin, número y endpoint. Produce esencialmente dos puntos; sustituir por una malla explícita y validada.
- `Eg_PbS(t)=Eg_bulk+A/t²` es singular en cero; tratar t=0 como CsPbBr₃ sin PbS y sin parámetros de coraza. No crear una coraza fantasma.
- `DELTA_EV` se declara, pero no interviene en la construcción real de la banda de valencia. Los gaps y dos offsets deben cumplir exactamente ΔEc−ΔEv=Eg,B−Eg,A. No pueden ser cuatro entradas independientes incompatibles.
- El código resuelve con `H_h=H(E_V)` y calcula el gap restando un supuesto estado de hueco. Un hueco tiene un potencial con signo energético opuesto al del borde electrónico de valencia. Corregir representación y conversión de energías.
- `eigsh(which="SM")` obtiene los autovalores de menor magnitud, no necesariamente los mínimos energéticos. El selector debe respetar el problema físico. El comentario afirma shift-invert, pero hay que comprobar lo que realmente hace. Usar matrices en eV o escalas numéricamente condicionadas y verificar residuos.
- La malla termina en el radio total; el exterior casi no existe. No puede estudiarse penetración o una barrera finita con solo un punto exterior.
- Las filas de los extremos de la matriz no implementan necesariamente las condiciones de Dirichlet anunciadas. Eliminarlas correctamente o emplear una formulación variacional conservativa.
- El operador unidimensional en la coordenada r no es automáticamente el Hamiltoniano esférico tridimensional de masa variable. Precisar qué función radial se resuelve y sus condiciones interfaciales.
- Integrar separadamente con trapecios y máscaras puede omitir intervalos de frontera. Usa cuadratura coherente con discretización y partición de regiones. Calcula P_core, P_shell, P_ext para ambos portadores, además de su suma.
- `main.py` solo almacena localización electrónica y `plt.show()` bloquea ejecución sin pantalla. Guarda figuras y datos, permite uso interactivo únicamente cuando se solicite.

Construye un modelo base limpio y probado **antes** de añadir complejidad.

### 2.1 Convención energética y Hamiltoniano

Denomina A=CsPbBr₃ y B=PbS; energías electrónicas crecientes hacia arriba. Usa una referencia común (vacío cuando existan valores respaldados; o cero arbitrario explícito para casos relativos). Define

- ΔEv = Ev,B − Ev,A; ΔEc = Ec,B − Ec,A.
- Eg,j = Ec,j − Ev,j; ΔEc = ΔEv + Eg,B − Eg,A.
- Tipo I local en PbS: ΔEc < 0, ΔEv > 0; tipo I local en CsPbBr₃: signos opuestos.
- Tipo II local: ambos offsets del mismo signo sin solapamiento de bandas de ambos materiales. Tipo III: min(Ec,A,Ec,B) < max(Ev,A,Ev,B); igualdad o incertidumbre sobre el signo es caso límite. Comprueba que no se confundan estas propiedades con la clasificación de estados efectivos.

Resuelve H_e = −ℏ²/2 ∇·[m_e*(r)⁻¹∇] + Ec(r). Resuelve H_h = −ℏ²/2 ∇·[m_h*(r)⁻¹∇] − Ev(r) trabajando en escala de energía de hueco (puedes agregar un desplazamiento constante si lo documentas). Si no hay desplazamiento extra, el estado de valencia electrónico equivalente es E_v,eff = −λ_h y el gap de partículas independientes es E_g,eff = λ_e + λ_h. Comprueba invariancia frente al desplazamiento común de ambos bordes electrónicos. No confundas este gap con el óptico.

Modelo radial isotrópico: ψ(r,Ω)=R_l(r)Y_lm(Ω), u_l=rR_l. Para masa variable usa

H_l R_l = −ℏ²/(2r²) d/dr [r²/m*(r) · dR_l/dr] + ℏ²l(l+1)/(2m*(r)r²) R_l + V(r)R_l.

Usa volumen finito o una formulación variacional con pesos radiales, regularidad en r=0 y frontera externa suficientemente alejada. Para una heterounión abrupta en la aproximación BenDaniel–Duke conserva continuidad de R y (1/m)dR/dr. Si optas por u, deriva el operador y el salto correspondientes (no impongas sin justificación continuidad de (1/m)du/dr con masa discontinua). Normaliza ∫|R|²r²dr=1 o ∫|u|²dr=1; no mezcles ambas. Considera l=0 como mínimo y l>0 como ampliación. En niveles cercanos a degeneración rastrea subespacios o solapamientos, no solo índices.

Diferencia los modos:
- M0: offsets locales fijos respaldados y confinamiento emergente de geometría.
- M1: offsets locales variables por composición, strain, dipolo u otra física explícitamente parametrizada.
- M2: modelo fenomenológico antiguo Eg(t) con su propio dominio; solo como comparación, sin sumar una corrección de confinamiento ya incluida por la resolución de Schrödinger. Las curvas Moreels de QDs PbS aislados no son calibraciones universales de espesor de coraza.
- En espesores de pocos planos atómicos, EMA escalar y continuo tienen límites; marca fuera de dominio, no infieras directamente estructura electrónica atómica ni uses t→0 como una coraza continua.

### 2.2 Pruebas de aceptación no negociables

Tests de dimensiones/unidades, t=0 sin excepción ni singularidad, no NaN, positividad de masas, consistencia de offsets, exterior finito, hermiticidad (o hermiticidad ponderada), residuos de autovalores normalizados, ortonormalidad, P_total≈1 y 0≤P≤1. Para una esfera homogénea de barrera infinita y l=0, E_n−V=ℏ²π²n²/(2mR²); verifica también l>0 con ceros de Bessel si se implementa. Caso de pozo plano homogéneo (si se utiliza), dos materiales idénticos con división geométrica ficticia, pozo de barrera finita y continuidad de flujo, límite de barrera alta y caso sin shell. Contrasta un pequeño sistema con diagonalización densa.

Haz estudios de convergencia por refinamiento (al menos tres mallas) y extensión del dominio exterior; verifica también cambios de frontera de material entre celdas. Umbrales iniciales propuestos: cambio de energía <~5 meV, de probabilidad <~0.01, error de norma <~10⁻⁶ con integración consistente, y residuos relativos pequeños. Ajusta tolerancias conforme al problema y reporta qué se alcanzó. Cerca de un cruce pide tolerancia más estricta o reporta indeterminado; las cifras son metas numéricas, no garantía de precisión física.

## 3. Alineamiento, localización y excitón (P0/P1)

Ejecuta barridos de espesores que incluyan 0 y, para un modelo continuo, valores positivos desde 0.297–6.0 nm conforme a la serie definida en el apartado prioritario; especifica cuáles quedan fuera del dominio del continuo. Explora núcleos experimentales 8–14 nm de arista, o intervalos derivados de TEM disponible, con caso nominal 10–11 nm; añade la geometría histórica de R=2.3 nm solo como contraste. Conserva la distribución de tamaños y considera bimodalidad cuando existan datos. Emplea parámetros de masa, gaps y offsets del repositorio solo como escenarios iniciales no verificados, contrasta sus fuentes; no ajustes valores para forzar la transición.

Genera: niveles discretos de electrones/huecos, perfiles locales Ec/Ev, gap QP aproximado, P_core y P_shell para e/h, P_ext, densidades en unidades correctas, IPR/medidas de extensión espacial cuando procedan, separación media de portadores y |∫ψ_e*ψ_h dV|² como proxy geométrica de solapamiento. No conviertas solapamiento en PLQY absoluta. Para estados ligados equivalentes usa la convención de referencia de la tesis: P_dominio > 0.5 como predominio inicial; reporta magnitudes continuas, sensibilidad a umbrales (por ejemplo 0.5, 0.6, 0.7) y estado no clasificable/deslocalizado o exterior dominante. Etiqueta por separado I-core, I-shell, II(e-core/h-shell), II(e-shell/h-core), deslocalizado y no ligado. Para t=0 no existe heterounión; clasifica como núcleo desnudo.

Rastrea los estados de frontera en espesor y parámetros. Identifica intervalos de cruce sin imponer monotonicidad ni interpolar a precisión inexistente. Diferencia discontinuidades instrumentales ΔEc/ΔEv de niveles confinados. Contrasta al menos cinco escenarios (I local en PbS, I local en core, II en ambas orientaciones, región cercana a cero) manteniendo consistencia de gaps; si cierta combinación de offsets y gaps es imposible, explícalo en lugar de forzarla. Compara M0 frente a M1; cuantifica si la transición depende de un cambio del potencial o emerge de cuantización/penetración.

Añade, solo tras validar partículas independientes, interacción electrón–hueco. Primera aproximación: integral Coulombiana entre densidades normalizadas y ε efectiva explícita; mejora opcional mediante Green/Poisson con ε(r), polarización dieléctrica y autoenergías tratadas consistentemente, o interacción configuracional de algunos estados. No equipares sin más ε estática, óptica y de alta frecuencia. Reporta E_b, corrección E_opt≈Eg,QP−E_b con supuestos, convergencia y advertencias. Evitar doble conteo con brechas ópticas ya ligadas o con parámetros experimentales renormalizados. Cualquier valor de vida radiativa requiere matriz de transición, degeneración, medio óptico y parámetros; de lo contrario reporta solo proxy.

### 3.1 Forma, geometría no ideal y electrostática (P1)

Implementa primero geometrías de máscaras reproducibles: núcleo cúbico facetado, coraza cúbica uniforme, cobertura solo en una cara, islas con igual cantidad de PbS y heterodímero. Controla volumen, cobertura (área de interfaz/área total de núcleo), distribución de espesor normal a facetas, tamaño y forma. Distingue pequeño contenido de S adsorbido de una fase PbS. Para t=0 no existe una región B; para islas no hay un espesor único equivalente al de una coraza; usa altura local, fracción de cobertura y volumen.

Si queda tiempo y hay memoria, resuelve en 3D usando operador de flujo conservativo de masa variable, matriz dispersa o método matrix-free, simetrías cuando válidas y malla inicial pequeña; valida contra esfera/cubo conocidos y refina casos seleccionados. No construyas matrices densas gigantes. Si no cabe, entrega generador de geometría y especifica entradas pendientes para solver 3D. No representes una isla con un radial promedio como si conservara geometría. Grafica cortes 2D y compara P_region, gap y solapamiento a igual volumen o cobertura documentada.

Añade, en modo exploratorio, perfil gradado de composición, dipolo superficial/interfacial, potencial electrostático de cargas localizadas y strain via potenciales de deformación. Si haces Poisson, resuelve ∇·(ε∇φ)=−ρ, con condiciones de contorno explícitas; el desplazamiento electrónico es −eφ. Distingue nanopartícula finita de la aproximación macroscópica de región de agotamiento. No inventes valores del dipolo, potenciales de deformación ni concentraciones de carga; usa fuente o análisis paramétrico.

## 4. Cristalografía, coherencia y favorabilidad epitaxial (P0/P1)

Crea un módulo geométrico independiente del solver electrónico. Usa generadores de estructuras o CIF trazables (ASE/pymatgen son opciones, no dependencias obligatorias del núcleo). Exporta CIF/XYZ/POSCAR y visualizaciones. Registra origen, grupo espacial, parámetros, coordenadas, unidades, composición y fecha. CsPbBr₃ cúbico ideal (Pm-3m) sirve de referencia geométrica, pero estudia las estructuras ortorrómbica y, si hay datos fiables, tetragonal/monoclínica como variantes reales dependientes del tamaño y temperatura. PbS rock-salt (Fm-3m). No trates fases pseudocúbicas como demostración experimental de simetría cúbica. Incluye Cs₄PbBr₆, CsPb₂Br₅, Pb₄S₃Br₂ y PbBr₂ residual como controles estructurales si se obtienen CIF validados. La presencia elemental de Pb/S/Br no identifica una fase.

Con a_CsPbBr3=0.587 nm y a_PbS=0.594 nm como referencias cúbicas de la tesis, reproduce d_hkl y f≈+1.19% para aristas equivalentes. Distingue f entre redes libres de strain real acomodado por cada dominio. Para (100), (110), (111) y otros planos razonables:
- construye dos vectores de red independientes contenidos en cada superficie usando primitive translations apropiadas, también de la subred de Pb; distingue repetición geométrica y motivos atómicos;
- busca superceldas de coincidencia mediante enteros pequeños, área máxima, rotaciones y tensor de transformación 2D; calcula distorsión, cizalla, ángulos, área, densidad de coincidencia y número de átomos. Ordena por criterios separados y muestra frontera de Pareto; no elijas solo el menor desajuste;
- (100) y (200) comparten orientación; no son dos terminaciones ligadas a un supuesto orden de difracción. En perovskita cúbica ideal (001)/(100) puede haber capas alternadas CsBr y PbBr₂ según la traslación normal y terminación. En PbS examina terminaciones compatibles y polaridad, especialmente (111). Considera desplazamientos laterales, preservación de subred de Pb, capas mixtas S/Br, interfaces escalonadas y reconstrucción; no superpongas átomos.
- valida distancias mínimas, neutralidad/estequiometría y periodicidad; prepara estructuras candidatas con etiquetas únicas. Geometrías de supercelda no relajadas son candidatos, no evidencias de estabilidad ni epitaxia observada.

Si existen constantes elásticas, aproxima energía de deformación U=½ε:C:ε por volumen integrado, distinguiendo límites coherente/relajado, con tensor adecuado a cada fase. Introduce balance de energías superficies/interfaz/strain y posible relajación por islas o dislocaciones. No uses 5% como umbral universal; un espesor crítico de relajación requiere modelo elástico calibrado y tamaño/condiciones de frontera adecuados. Compara condiciones de mojado completo γ_core≥γ_int+γ_shell y escenarios Frank–van der Merwe, Volmer–Weber, Stranski–Krastanov como modelos idealizados de película; el solvente y ligandos modifican energías libres.

Exporta tablas de d_hkl y picos/condiciones de reflexión calculadas (factores de estructura con dispersión adecuada y fase). Si simulas SAED/FFT, etiqueta cinemático, orientación, espesor y limitaciones (dispersión dinámica en TEM); no tomes imágenes sintéticas como micrografías. Predice qué planos, reflexiones o perfiles elementales distinguirían hipótesis en TEM/SAED/HRTEM/STEM-EDS; d similar por sí solo no demuestra qué fase se observa ni epitaxia.

## 5. Química superficial, azufre, defectos y estados electrónicos (P1/P2)

Esta sección es esencial científicamente, pero los resultados atomísticos cuantitativos dependen del tiempo y los recursos. Divide construcción estructural, análisis fenomenológico y cálculo electrónico real en estados independientes; no declares un cálculo DFT por haber creado un CIF.

### 5.1 Biblioteca de configuraciones y preguntas físicas

Construye slabs de referencia (100) variados en registro lateral, terminaciones CsBr y PbBr₂, superficies completas y defectuosas; considera caras adicionales y esquinas/bordes mediante clusters solo si es viable. Identifica coordinación Pb–Br, Pb–S, Cs y átomos subcoordinados. Propón candidatos iniciales con semillas reproducibles:
- superficie ideal;
- vacancia superficial de Br (V_Br), vacancias de Cs/Pb, pares de vacancias o defectos neutros compensados cuando sea razonable;
- exceso Pb, PbBr₂ residual unido a superficie, Pb subcoordinado y posibles enlaces Pb–Pb;
- adsorción de especies sulfuradas en Pb subcoordinado (sitio terminal, puente entre Pb, otros sitios geométricos), S localizado cerca de vacancia de Br, sustitución S_en_Br, intersticial plausible;
- complejos superficiales de Pb–S con cobertura creciente, capa submonométrica, una o varias capas PbS, isla y contacto abrupto/gradado;
- superficies ricas/pobres en Pb y Br, diferentes coberturas de ligando de oleato/oleilamonio, ácidos/aminas neutros y fragmentos simplificados si su equivalencia química se justifica. Define explícitamente qué carga/protonación y qué ligandos se representan u omiten. La presencia de OA/OAm o exceso de PbBr₂ no determina de forma única la terminación.
- estructuras de descomposición y fases competidoras; balance de átomos de Br, Cs, Pb y S y posibles productos secundarios del precursor. S²⁻ no es formalmente equivalente a Br⁻; toda sustitución debe estudiar compensación de carga, estequiometría, reconstrucción o alternativas químicas. Una especie S aislada en vacío no es un modelo químico completo para TMS₂S ni para sulfuro en ODE/OA.

Bajo cada configuración, pregunta si S elimina estados de Pb subcoordinado, introduce estado híbrido Pb–S/Br, cambia el dipolo o la afinidad electrónica, crea una trampa en la brecha, o induce una nueva fase. No sea obligatorio que la trampa esté justo en el centro del gap. No confundas estados localizados de superficie con niveles de confinamiento o estados propios de una fase PbS.

### 5.2 Nivel paramétrico económico

Añade un módulo de defectos fenoménico, por ejemplo potenciales locales gaussianos, estados discretos interfaciales acoplados a estados de frontera mediante un Hamiltoniano Hermítico y términos de dipolo. Barre energía respecto a VBM/CBM, profundidad, extensión espacial, densidad superficial (por área o por sitio, sin confundir unidades), acoplamiento y ocupación. Distingue defecto vacío/ocupado según hipótesis de carga; simula pasivación reduciendo densidad de trampas, o nuevos estados introduciendo niveles. Evalúa desplazamiento de frontera, hibridación, anticruce, peso por región, estado intragap y sensibilidad. Normaliza densidades/estados y cuenta el espacio de estados añadido.

Este modelo es útil para distinguir qué **efecto hipotético** de S modificaría los observables; no predice dónde prefiere adsorberse S ni su energía atómica. No asignar automáticamente una profundidad de trampa por especie química. Las energías y acoplamientos hipotéticos deben poder ser reemplazados por resultados atomísticos.

### 5.3 Cálculos atomísticos reales — solo cuando superen la evaluación de viabilidad

Detecta instalaciones y licencias: Quantum ESPRESSO (pw.x), CP2K, GPAW u otro motor fiable disponible; no inventes backends ni resultados. Usa ASE como orquestador si procede. Comprueba pseudopotenciales compatibles con Cs/Pb/Br/S y funcional, valencias, relatividad escalar y espín-órbita; registra versiones, hashes, URLs, licencias. Utiliza un mismo conjunto coherente para cada comparación. No descargues archivos no autorizados ni requieras software comercial. Si falta motor o pseudopotenciales validados, genera inputs, instrucciones y estimación de recursos; marca DFT pendiente, no sustituir por un modelo arbitrario y llamarlo primeros principios.

Haz un piloto de convergencia en celdas bulk PbS y CsPbBr₃ (energía de corte, k-points, SCF, geometría). Compara con referencias de parámetros de red y estructura electrónica, especificando fase, red relajada/fija, SOC. Pb pesado y PbS/CsPbBr₃ exigen especial atención a SOC; resultados semilocales se documentan como aproximaciones (bandgap Kohn–Sham no equivale a gap QP/óptico). PBE+SOC puede diferir mucho en gaps; no aplicar corrección uniforme de tijera a defectos por defecto. Híbridos+SOC o GW/BSE se dejan para etapa posterior, salvo que el hardware y piloto permitan casos pequeños justificados.

Priorizar después un slab pequeño de CsPbBr₃ (100), estequiométrico o con compensación bien definida, convergencia inicial de capas/vacío y k-points. Comparar pocos casos críticos: ideal/prístino, vacancia V_Br, adsorción de S en Pb y S cercano a V_Br, y un contacto PbS(100)/CsPbBr₃(100) de baja área. Elegir menos configuraciones convergidas antes que una lista enorme de energías no convergidas. Usa celdas suficientes para evitar interacciones espurias; slabs simétricos cuando sea posible o corrección de dipolo para asimetría; no interpretar dipolo periódico como transferencia real. Relaja estructuras y controla fuerzas, distancias, energía, carga. Para ligandos, empezar con fragmentos realistas y documentar las limitaciones del solvente; no extrapolar un ligando corto a síntesis sin cuantificar.

Si se dispone de cálculos convergidos:
- PDOS proyectada por átomo, orbital, capa y material; LDOS y densidades de estados de frontera/intragap, IPR con base especificada; alineamiento a potencial promedio o vacío común en superficies/slabs correctamente comparados. Busca estados S 3p/Pb/Br y contribuciones sin presumir su ubicación. En slab periódico no llames a niveles k-resueltos HOMO/LUMO de NC aislado.
- Diferencia de densidad Δρ=ρ_interface−ρ_A−ρ_B calculada con misma geometría/celda y convención; análisis de transferencia de carga Bader u otro solo cuando exista implementación apropiada; no confundir carga formal y partición numérica.
- Energía de adhesión W_ad=(E_A^slab+E_B^slab−E_AB)/A para una interfaz, o divisor n_interfaces·A si hay múltiples contactos, con referencias a misma deformación y estequiometría. Diferencia trabajo de adhesión de energía libre de interfaz y energía de deformación.
- Para adsorción E_ads=E_surf+ads−E_clean−E_reservoir con reacción/reservorio químico consistente. No comparar sistemas con diferente número de átomos por energía DFT total desnuda. En general E_form(D^q)=E_def−E_perfect−Σn_iμ_i+q(E_F+E_V+ΔV)+E_corr, con n_i positivos cuando se agregan átomos; explicita condiciones de estabilidad, límites de μ, compensación, referencia, correcciones de tamaño/carga y qué términos son inaccesibles/indefinidos para slab o NC. No uses correcciones bulk sin validez para superficie. Adsorción en entorno químico coloidal exige especiación y solvente; valores en vacío son aproximaciones.
- Comparación de alineamiento de dos terminaciones, deforme/relajado y defecto/ideal. No uses el DOS por sí solo para deducir velocidad de recombinación ni probabilidad de síntesis.
- Una barrera de difusión o reacción requiere estado inicial/final y método adecuado (NEB, por ejemplo). Solo lanzar si el piloto permite presupuestarlo y los estados finales están definidos; preparar inputs en caso contrario. No reportar activación a partir del gap.

Entrega un catálogo de estructuras con IDs y resumen de estado (generada, descartada por geometría, SCF convergido, optimizada, validada o pendiente). Si haces DFT, guarda logs crudos, entradas, geometrías, parámetros, resultados y errores; si el resultado no converge, no reportes cifras como válidas.

## 6. Nucleación, cinética, crecimiento y experimentos factoriales (P1)

Implementa módulo idealizado que permita estudiar competencia por especies reactivas. Para CNT esférica:
Δμ=k_BT ln S_act; |Δg_v|=Δμ/v; ΔG(r)=4πr²γ−4πr³|Δg_v|/3; r*=2γ/|Δg_v|; ΔG*=16πγ³/(3|Δg_v|²); J_hom=J0_hom exp(−ΔG*/k_BT).
Para calota sobre superficie plana ideal f(θ)=(2+cosθ)(1−cosθ)²/4 y ΔG*_het=f(θ)ΔG*_hom. Comprueba límites θ=0 y π, temperatura en K, ausencia de nucleación CNT favorable cuando S_act≤1, unidades y definiciones de volumen molar vs unidad de crecimiento.

Separa tasas volumétricas (m⁻³·s⁻¹) y superficiales (m⁻²·s⁻¹); compara eventos multiplicando volumen reactivo y área total accesible de semillas, y prefactores propios. Añade strain, curvatura (Gibbs–Thomson) y bloqueo de ligandos solo mediante modelo declarado; θ de un dominio nanométrico medido por TEM no es necesariamente un ángulo de Young en equilibrio. Un r* del orden molecular indica límite CNT; no implica automáticamente nucleación burst ni epitaxia.

Desarrolla balances de masa y ODE simples: precursor S total → especies reactivas → adsorción/desorción y consumo por semillas y partículas independientes, posible transformación de núcleo y maduración; concentración de Pb disponible/Br y áreas evolucionan si se pueden parametrizar. Conserva masa elemental (o identifica flujos externos), no negativos y unidades. Explora tasas dependientes de T (Arrhenius con energías desconocidas, exploratorias o medibles), bloqueo de sitios, difusión/incorporación y variación de OA/OAm. No asumas que variar T solo cambia k; cambia también solubilidad, equilibrio y especiación. No deduzcas una energía de activación con una observación; requiere mediciones cinéticas comparables, varias temperaturas y mecanismo consistente.

Construye mapas de escenarios T × sobresaturación × θ/cobertura de ligandos, y competencia acumulada entre nucleación y crecimiento. No conviertas directamente 63 µL TMS₂S a espesor: calcula máximo de balance solo si conoces moles de S activo, número de núcleos y Pb disponible, y usa fracción de conversión y distribución como incertidumbres. Si resultan partículas independientes o consumo del núcleo, el espesor inferido por alimentación no es válido.

Sugiere DOE escalonado: primero T=25/75/120 °C con los demás factores fijos como exploración actual; después concentración/tiempo en T seleccionada, y factorial con réplicas y posibles interacciones si procede. Diferencia el diseño secuencial del factorial completo descrito en tesis; registra niveles, lotes, mediciones, aleatorización/bloques y controles. Selecciona temperatura por múltiple criterio: conservación de núcleo, fracción de PbS adherido, reproducibilidad y capacidad de controlar espesor, no únicamente PLQY. No generar recomendaciones numéricas de síntesis sin calibrar el modelo a datos. Con datos futuros, ajustar parámetros identificables, intervalo de confianza y validación independiente.

## 7. Dinámica optoelectrónica y modelos de observables (P1)

Crea módulo cinético con poblaciones excitónicas A y B, estados de separación de carga (cuando exista base para asignarlos), trampas y rutas de recombinación radiativa/no radiativa. Distingue transferencia de energía (excitación pasa al aceptor sin separación persistente de carga) de transferencia electrónica/de huecos y recombinación. Incluye excitación selectiva, absorción relativa y eventual atrapamiento/detrapping. Ejemplo mínimo: cada población se genera, se pierde por suma de tasas y recibe contribuciones de poblaciones acopladas. Para excitación impulsiva usa condiciones iniciales normalizadas; para continua usa generación. Conserva positividad y balance de poblaciones, incluyendo estados terminales/flujo.

En un sistema monoexponencial de un excitón y dos canales: PLQY=k_r/(k_r+k_nr), τ=1/(k_r+k_nr). No aplicar globalmente estas fórmulas si hay varias poblaciones, multiexponenciales o transferencia. Integra emisión de cada canal sobre fotones absorbidos y reporta supuestos; incluye respuesta instrumental si se ajusta TRPL. Modela alternativas de PL apagada por transferencia de energía, separación de carga, atrapamiento o degradación. La emisión de PbS no garantiza nucleación epitaxial y una señal visible quenched no prueba tipo II. Förster (dependencia aproximada d⁻⁶ bajo condiciones de dipolo) vs Dexter/túnel (dependencia exponencial) solo como modelos con sus dominios, no mecanismos demostrados. Si no hay datos espectrales ni de acoplamiento, usa tasas de escenarios explícitos.

Genera curvas sintéticas etiquetadas de PLQY y TRPL, y si procede TA con componentes espectrales paramétricos (no espectros reales). Desarrolla importación y ajuste global con incertidumbre, parámetros positivos, identifiabilidad/correlación, residuos y validación por datos reservados. Si no hay datos experimentales no optimizar tasas materiales. Compara controles: núcleo, PbS aislado de tamaño comparable, mezcla física, blanco, tratamiento OA/OAm sin S y S con/sin fuente de Pb activa cuando esos controles estén disponibles. Considera excitación a 400 nm, otros valores como 480/490 nm con absorción diferencial; exige condiciones de medición y absorbancia comparable. Analiza PLQY relativo o absoluto indicando método; no mezcles ambos por defecto.

En prototipo LED no inferir EQE desde PLQY o un alineamiento. Si construyes un modelo de dispositivo, que sea opcional y con parámetros explícitos de inyección, extracción luminosa, balance de carga, barreras de ligandos, transporte entre partículas, recombinación y geometría de contactos. No presentar curvas I–V/L–V o EQE calculadas sin datos como predicciones validadas.

## 8. Puente cuantitativo con caracterización y criterios de falsación (P0/P1)

Crea formatos CSV y validadores para:
- TEM/STEM: ID de lote y partícula, fase, dimensión del núcleo, dimensión externa, espesor por cara, cobertura, error calibración, clasificación y perfil elemental. No tratar cada partícula como réplica de síntesis independiente.
- XPS: energías de enlace positivas y referencia común, Br 3d/S 2p/Pb 4f, incertidumbres/covarianza del ajuste, fase y química; incluyendo referencias por separado y heteroestructura. Usa el método de Kraut con las definiciones de la tesis: δ_j=B_CL,j^ref−B_V,j^ref; ΔEv=δ_B−δ_A−(B_CL,B^H−B_CL,A^H). Verifica signo con caso sintético conocido. Evalúa carga diferencial, daño, desplazamientos químicos y solapamiento de señales. Pb 4f compartido no identifica por sí solo el dominio. Estructuras parciales o señales múltiples necesitan modelo explícito; no extraigas automáticamente offsets sin señal resoluble.
- UPS: función de trabajo a partir de cutoff con calibración, VBM respecto a EF, potencial de ionización y referencia de vacío; registra condiciones de película, carga y sensibilidad superficial. Eg,QP mediante técnicas/modelos respaldados; inferir CBM con gap óptico solo tras tratar ligadura/condiciones (Eg,QP=Eopt+Eb para excitón correctamente identificado). No identifiques pico PL con Eg,QP. Distingue offset interfacial de nivel efectivo.
- UV–Vis–NIR, PL, PLQY y TRPL/TA: archivos originales, unidades, excitación, absorbancia, blancos, respuesta instrumental, ambiente y tiempo. Posibilidad de exportar tablas que se puedan abrir en Mathematica o PLQY Studio; no modificar esas herramientas externas.

Propaga incertidumbres: muestreo Monte Carlo/LHS o grid de sensibilidad con semillas, covarianzas donde conocidas y rangos no probabilísticos donde no exista evidencia de distribución; distinguir incertidumbre paramétrica y de elección de modelo (EMA vs 3D, offsets fijos/variables), y variabilidad entre lotes. No llamar IC 95% a percentiles de priors arbitrarios; identifica intervalos exploratorios frente a IC de medición/modelo estadístico. Para parámetros medidos, utiliza métodos apropiados y reporta intervalos de confianza de 95% donde justificable. Detecta qué parámetro necesita mejor medición (por ejemplo offset de valencia, masa, espesor o cobertura). Evita multiplicar hipótesis hasta obtener falsos positivos.

Crea matriz de mecanismos versus evidencia:
- Pasivación sin PbS cristalino: ¿S superficial, estados de trampa eliminados, PLQY/vida compatibles, ausencia de prueba de fase PbS? ¿Qué falsaría esto? La ausencia de un pico difractivo no demuestra ausencia de una capa ultradelgada.
- PbS cristalino parcial: ¿HRTEM/SAED/mapas elementales confirman dominios y orientación? ¿La redistribución de portadores coincide?
- Coraza continua: ¿núcleo conservado, composición externa, espesor/cobertura reproducibles? ¿El modelo reproduce tendencias con incertidumbre?
- Nucleación independiente: ¿poblaciones separadas/mezcla física explica señales ópticas? ¿Hay un control que las discrimine?
- Transformación parcial: ¿pérdida de Br/Cs, nuevas fases, cambio de tamaño del núcleo? ¿La respuesta electrónica sigue química más que espesor?
- Cambio por dipolo/strain vs confinamiento: ¿offset local cambia en fotoemisión o solo niveles efectivos? ¿Difracción/estructura química y controles respaldan la asignación?

Criterio de transición: estados efectivos y P_e,h cambian de predominio de forma resuelta a ambos lados de un intervalo de t, acompañados de datos energéticos y dinámica con alternativas descartadas. Si incertidumbre cruza el umbral o cobertura/fase confunden la serie, reporta indeterminado. No declarar t_crítico experimental cuando solo se ha simulado. Produce intervalo de espesores del modelo bajo supuestos, y más adelante intervalo empírico entre muestras caracterizadas. Para tesis, la confirmación final requiere geometría y química medidas, offsets y evolución dinámica concordantes y reproducibilidad entre lotes. Persistencia de un régimen es un resultado válido.

## 9. Arquitectura del software, interfaz y reproducibilidad

Conserva la compatibilidad de lo aprovechable del proyecto y añade módulos separados (nombres adaptables):

```
core_shell_sim/
  materials.py       # parámetros, perfiles y convenciones
  hamiltonian.py     # operadores conservativos y mallas
  solver.py
  probabilities.py
  geometry.py        # esfera, cubo, islands, masks
  alignment.py       # clasificación y seguimiento de estados
  exciton.py
  electrostatics.py
  epitaxy.py         # redes, superceldas, strain, simulaciones estructurales
  surfaces.py        # biblioteca estructural y sitios
  defects.py         # modelo efectivo de estados y backend atomístico opcional
  nucleation.py
  kinetics.py
  measurements.py
  uncertainty.py
  plotting.py
  cli.py
configs/
data/                # fuentes redistribuibles, plantillas y metadatos
tests/
docs/
results/             # cada run con ID, manifiesto y archivos
scripts/
```

No necesitas crear todos los módulos como funciones vacías. Prioriza lo funcional. Implementa interfaz CLI con subcomandos (o equivalentes): `audit`, `validate`, `sweep`, `epitaxy`, `surfaces`, `defects`, `nucleation`, `kinetics`, `import`, `report`. Una sola configuración JSON/TOML/YAML con unidades/validación y overrides; perfiles quick, standard, research, y deterministic seed. Define mensajes de error claros, modo headless, rutas relativas y tolerancias. Usar `uv run` cuando corresponda; prepara README para Linux Mint, instrucciones reproducibles y lockfile. Tests unitarios de física en CI y prueba end-to-end rápida. Dependencias de DFT, visualización 3D e interfaz gráfica opcionales; el núcleo ligero debe arrancar sin ellas.

Uniendo todos los módulos, una interfaz local simple (Streamlit/Plotly o equivalente, opcional P2) puede permitir editar parámetros, seleccionar geometrías, ejecutar barridos asincrónicos con progreso/cancelación, visualizar mapas y guardar casos. Debe mostrar en pantalla el origen y validez de parámetros y resultados, no solo figuras llamativas. No priorizar la GUI a costa de validación/cálculos; CLI es suficiente para entrega mínima. Si hay GUI, no bloquearla con DFT y no simular progreso falso.

Cada ejecución guarda configuración resuelta, versiones, commit, hardware, semillas, fecha, runtime, estado, advertencias, archivos de salida y hashes de entradas; resultados CSV/JSON y figuras SVG/PDF/PNG con unidades, leyendas y parámetros. Genera tablas de energías, estados, probabilidades, geometrías y comparación experimental; gráficos publicación-ready con datos subyacentes, sin escala engañosa. Mantén raw y procesados separados. Usa checkpoints, caché por hash (entrada+versión+backend) y reanudación; no sobrescribas resultados verificados con fallos posteriores. Sin acciones irreversibles ni commits a rama principal sin autorización. Si tienes permiso, crea rama de trabajo y commits descriptivos; si no, entrega parche/copia local. No publiques datos privados.

## 10. Presupuesto de 24 h, autonomía y compuertas de decisión

El límite es de tiempo real; registra inicio, plazo y estimación restante. Distribución orientativa, ajustable al entorno y a resultados. Los tiempos son topes/ventanas, no obligación de esperar ni gastar recursos injustificados.

Usa el cronograma prioritario del apartado E; la entrega mínima incluye el barrido y la animación verificada antes de módulos más costosos. Las ventanas se ajustan según pilotos medidos, con las mismas compuertas de calidad física descritas a continuación.

No pretendas cumplir toda la lista si el cómputo no lo permite. Prioriza según: relación directa con hipótesis, mejora discriminación entre mecanismos, credibilidad de parámetros, posibilidad de convergencia, costo y capacidad de reproducir. Antes de lanzar una tarea costosa, ejecuta un piloto pequeño; estima costo con rendimiento observado, memoria, paralelismo, tamaño y número de casos. Reserva recursos para tests y generación de reportes. Limita tiempos por job; checkpoint según motor. Evita saturar CPU/RAM o usar servicios pagados sin permiso. No lances GW/BSE, HSE+SOC masivo, AIMD, NEB o nanopartículas reales de 10 nm completas si su piloto no demuestra viabilidad. Un cubo de 10–11 nm puede contener decenas de miles de átomos: prefiere slabs/superceldas representativas y transferencia de parámetros explícita.

**Compuertas:**
1. Si el solver base no pasa benchmarks, detén expansión basada en él y corrige.
2. Si no hay datos fiables para offsets/masas/parámetros químicos, ejecutar escenarios acotados, sin etiquetar predicción específica.
3. Si falta DFT, preparar candidatos e inputs o justificar alternativas; ningún surrogate se convierte en primeros principios.
4. Si DFT no converge, conservar logs, ajustar una vez razonablemente y cancelar cuando no quepa; no inferir estabilidad de resultados parciales.
5. Si solver 3D no converge o excede memoria, validar geometría y entregar radial más benchmark documentado; no presentar 3D imaginario.
6. Si faltan observables reales, curvas sintéticas y plantillas son suficientes para demostrar el pipeline, no ajustar una muestra ficticia como real.
7. A las ~21 h (o antes si hay límite de sesión), dejar de iniciar trabajos pesados; preservar lo ejecutado y generar informe final.

Mantén `STATUS.md` actualizado tras cada etapa: hecho verificable, hallazgo, pruebas, tiempo gastado/restante, decisión siguiente, archivos, blockers. Si el agente no puede continuar en background, no finjas que trabajará después; genera comandos reanudables.

## 11. Referencias mínimas para calibración y contraste

Parte de la bibliografía de la tesis y verifica publicación, método y alcance. Lee artículos completos/supplement cuando sean accesibles; si solo dispones de abstract, no extraigas parámetros no mostrados. No traslades datos de otra fase, tamaño o solvente sin justificar. Referencias indicadas en la tesis:
- Jung, Butler y Walsh (2017), PbS/CsPbBr₃ interface, DOI 10.1021/acs.jpcc.7b10000. Benchmark de contacto (100)/(100), enlaces, terminación y alineamiento tipo I en un modelo definido, no evidencia de transición con espesor.
- Livakas et al. (2024), DOI 10.1021/jacs.4c08565. Interfaz de heterodominios, competencia sulfohaluro/sulfuro y posterior intercambio Cl→Br; no confundir heterodímero con shell.
- Zhang et al. (2020), DOI 10.1021/jacs.9b13681. Heteroestructuras y dual emisión; examina transformación y transferencia.
- Kaur et al. (2021), DOI 10.1021/acs.jpcc.1c02233. Transferencia de portadores calientes y relajación; distinguir energía/carga y condiciones de excitación.
- Jagadeeswararao et al. (2021), DOI 10.1021/acs.jpclett.1c02915. Evolución estructural y orden de crecimiento.
- Toso et al. (2022), DOI 10.1038/s41467-022-31699-1. Competencia de sulfohaluros y plantillas perovskita; no tratar cloruro como bromuro.
- Giansante e Infante (2017), DOI 10.1021/acs.jpclett.7b02193; Nenon et al. (2018), DOI 10.1021/jacs.8b11035; De Roo et al. (2016), DOI 10.1021/acsnano.5b06295. Trampas, vacancias, ligandos y tratamiento de superficie.
- Moreels et al. (2009), DOI 10.1021/nn900863a. Dependencia dimensional óptica de PbS aislado, no espesor de shell.
- Poulsen y Hansen (2017), DOI 10.1021/acs.jpcc.7b01792; Brus (1984), DOI 10.1063/1.447218. Cuantización, interacción, geometría y modelos de estados gradados.
- Thanh, Maclean y Mahiddine (2014), DOI 10.1021/cr400544s; Pohl, Epitaxy of Semiconductors (2020), DOI 10.1007/978-3-030-43869-2 (según la tesis; verificar edición). Nucleación y epitaxia.
- Kraut et al. (1980/1983), DOI 10.1103/PhysRevLett.44.1620 y 10.1103/PhysRevB.28.1965; Miller et al. (2016), DOI 10.1021/acsnano.5b06833. Offsets y fotoemisión.
- Li et al. (2025), DOI 10.1021/jacs.5c07200: búsqueda de coincidencia geométrica para AgBr/perovskita como metodología, no usar energías de AgBr como PbS.

Busca fuentes primarias adicionales para masas efectivas, dieléctrico, elasticidad, potenciales de deformación, defectos cargados, pseudopotenciales y estructuras. Usa literatura con estructuras y condiciones comparables; identifica discrepancias y referencia de energía. No alucines DOI ni referencias ni uses una fuente secundaria como única base cuantitativa.

## 12. Entregables y definición de éxito

Entrega como mínimo:
1. Repositorio corregido o parche con instrucciones y nuevas pruebas que realmente se ejecutaron; `docs/audit.md` y `docs/physics.md` con derivación, unidades, condiciones límite, dominio de validez y convenciones.
2. Benchmark radial analítico y convergencia, conjunto de resultados de barrido con ambos portadores, control t=0, clasificación local vs efectiva, sensibilidades y diagnóstico sobre posibilidad de transición.
3. Catálogo de coincidencias epitaxiales y estructuras candidatas validadas geométricamente; defectos y configuraciones de superficie de S con estados de evaluación claros. Si solo generas inputs, dilo.
4. Animación científica del barrido 0.297–6.000 nm en MP4 o GIF, datos por fotograma, comando reproducible, y módulos que alcancen validación, figuras/tablas editables, importadores y plantillas de medición preparados. Si un módulo no pudo terminar, lista lo que sí funciona y pasos para completarlo sin placeholders engañosos.
5. `results/run_manifest.json`, logs, config, datos y gráficas. Script o comando para regenerar cada figura y reanudar cálculos.
6. `REPORT_24H.md` en español (y PDF si es barato y posible) con: resumen ejecutivo; preguntas respondidas/no respondidas; métodos por escala; parámetros y fuentes; pruebas; resultados con incertidumbres y convergencia; clasificación de evidencia; explicaciones rivales; comparación con publicaciones; tabla de afirmaciones defendibles en la tesis y sus límites; recomendaciones experimentales priorizadas; costos/recursos; backlog a una semana/un mes y comandos para continuar.

Genera matrices/gráficas concretas:
- ΔEc, ΔEv y niveles e/h vs t con unidades y referencia; tipo de alineamiento local vs localización efectiva.
- P_e y P_h en A/B/exterior vs t, overlap y E_opt solo si excitón modelado; mapa t × offset y t × tamaño, con intervalo crítico condicional y zonas indeterminadas.
- comparación a igual núcleo/volumen PbS: shell, isla y núcleo desnudo (si se hizo 3D).
- ranking multiobjetivo de coincidencias por strain in-plane, área, registry; imágenes de estructuras y coordenadas.
- mapa de susceptibilidad a defectos/dipolos: profundidad, acoplamiento, concentración/cobertura; espectros únicamente si el método realmente calcula DOS.
- CNT/ODE: mapas de barrera y competencia; PLQY/TRPL sintéticos o ajuste real claramente separados.
- tabla final por mecanismo con predicción, observable, control, limitación, evidencia mínima y experimentos siguientes.

En el informe concluye de forma explícita: (i) si existe transición efectiva en el modelo, bajo cuáles condiciones, (ii) si los resultados distinguen una modificación por offset de una por confinamiento, (iii) qué parte de la formación de interfaz/defectos se pudo calcular, (iv) qué NO se puede sostener aún, y (v) qué tres mediciones en el laboratorio aportan mayor valor de información.

**Instrucción final:** antes de seguir hacia el siguiente módulo, revisa sus pruebas y plausibilidad física. No generes un resultado confirmado por diseño ni selecciones parámetros retrospectivamente para favorecer tipo II→I. Una curva visualmente atractiva sin condiciones de frontera correctas, normalización, trazabilidad o evidencia experimental resulta inadmisible. Prefiero un único modelo convergido, reproducible y capaz de falsar la hipótesis a diez módulos aparentemente completos pero físicamente incorrectos.

Comienza ahora con inventario, lectura y auditoría; ejecuta y adapta el plan al presupuesto real. Al finalizar entrega archivos reales y resultados, nunca una mera promesa de que el programa será construido.
