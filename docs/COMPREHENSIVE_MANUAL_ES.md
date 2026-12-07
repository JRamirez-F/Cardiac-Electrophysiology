# Manual de usuario y referencia científica

**[Abrir simulador en línea](https://jramirez-f.github.io/Cardiac-Electrophysiology/)** · RC02c


## Arquitectura simplificada de la preparación

Este simulador utiliza una preparación reducida de 27 células, diseñada con fines docentes y para poder ejecutarse en el navegador.

![Arquitectura simplificada del modelo](figures/model_architecture_es.svg)

La secuencia implementada es:

- 1 célula marcapasos del nodo sinoauricular,
- 1 cardiomiocito auricular,
- 5 células nodales auriculoventriculares (`AN`, `N1`, `N2`, `N3`, `NH`),
- 8 células de Purkinje (`P1`–`P8`),
- 12 cardiomiocitos ventriculares (`V1`–`V12`).

Este diagrama es deliberadamente simple y esquemático. La procedencia detallada de los modelos y las decisiones exactas de implementación se documentan en `SCIENTIFIC_MODEL.md` y `REFERENCES.md`.


**Laboratorio virtual de electrofisiología cardíaca · RC02c · Español**

## 1. Qué calcula el laboratorio

Se trata de un experimento numérico, no de una reproducción de respuestas fisiológicas pregrabadas. Los modelos iónicos publicados especifican ecuaciones diferenciales para el potencial de membrana, variables de compuerta, concentraciones y mecanismos de regulación. En una formulación normalizada por la capacitancia, dV/dt = −(suma de densidades de corrientes iónicas + estímulo + corriente de acoplamiento). Una variable de compuerta x puede satisfacer dx/dt = (x∞(V)−x)/τ(V). Estas expresiones son ilustrativas: algunos modelos utilizan permeación de Goldman–Hodgkin–Katz, transiciones de Markov y flujos de concentración. Las ecuaciones ejecutadas se encuentran en `application_source/upstreamSource.js` y `engine/ionic_ph01.c`. Las respuestas dependen de los estados iniciales, parámetros, paso temporal y acoplamiento. Los factores de intervención y retardos entre regiones son decisiones explícitas de implementación; las respuestas eléctricas se calculan. Sin finalidad clínica.

![Interfaz real RC02c](assets/overview_es.png)

**Procedencia:** distinguir el modelo publicado de las adaptaciones propias y del método numérico. Una referencia de un modelo no valida automáticamente los intervalos seleccionables, retardos o extrapolaciones farmacológicas. Consultar [identidad de las fuentes](../licensing/SOURCE_IDENTITY.csv). Se enumeran todos los controles experimentales ajustables; las constantes cinéticas fijas se conservan en las ecuaciones editables y registros históricos.

## 2. Manejo del simulador

Al entrar, seleccionar idioma en el tutorial y pulsar Reproducir para iniciar el cálculo. Esperar varios ciclos basales completos antes de intervenir. La iluminación indica activación eléctrica, no contracción. Pausar detiene el avance; Reiniciar todo borra el experimento y recupera la preparación inicial. Exportar antes de reiniciar o cambiar idioma. Abrir los paneles necesarios. El tiempo simulado es distinto del tiempo real; la velocidad efectiva depende del equipo.

## 3. Modelos y derivación

### Nodo sinoauricular

Una célula marcapasos; modelo humano de Fabbri derivado del de conejo de Severi, extensión electrolítica y cascada AC–AMPc–PKA. La integración propia conserva ecuaciones basales y adapta el acoplamiento de señalización; ganancia provisional 0,5 del desplazamiento de ICaL. Las entradas son concentraciones del modelo, no índices universales de tono simpático.

[S1 — Fabbri et al. (2017)](https://doi.org/10.1113/JP273259); [S2 — Loewe et al. (2019)](https://doi.org/10.1016/j.bpj.2019.07.037); [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557).

### Cardiomiocito auricular

Una célula auricular de 42 estados, MMT Voigt–Heijman 20251006 derivado de Grandi. Se añaden órdenes adrenérgicas y colinérgicas filtradas; modo AF fijo a cero. K y Cl intracelulares fijos; sin reentrada ni fibrilación auricular tisular. Estímulo tras activación sinoauricular aceptada y retardo de 30 ms.

[A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011).

### Nodo auriculoventricular

Modelo de conejo derivado de Inada: AN, tres células N y NH; 145 estados y conductancia de acoplamiento de 2 nS. INa rápida presente en AN/NH y coeficiente cero en las N centrales. Estimulación de AN por captura auricular o de forma independiente. La especie y topología limitan la interpretación. Se conservan fuentes CellML corregidas y antiguas; N2 documenta problemas de reproducibilidad, no certifica que se hayan aplicado todas las correcciones.

[N1 — Inada et al. (2009)](https://doi.org/10.1016/j.bpj.2009.06.056); [N2 — Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021)](https://doi.org/10.1371/journal.pone.0254749).

### Haz de His y fibras de Purkinje

Ocho células de Purkinje de 46 estados (MMT 20240904) acopladas en cadena con separación de 250 µm; las cuatro proximales reciben el estímulo de relevo. Cinética y manejo de calcio específicos del modelo humano. La red y la unión Purkinje-ventrículo son decisiones propias; no existe árbol anatómico ni ritmo de escape validado.

[P1 — Trovato et al. (2020)](https://doi.org/10.1016/j.yjmcc.2020.04.001).

### Cardiomiocitos ventriculares

Doce cardiomiocitos endocárdicos ToR-ORd-dynCl de 45 estados. El cloro dinámico es una actualización posterior al modelo de cloro fijo de 2019. El motor P/V integra 908 estados y acoplamiento bidireccional; sin estímulo ventricular directo en el laboratorio habitual. No representa la heterogeneidad transmural ni el corazón completo.

[V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890); [V2 — Tomek et al. (2020)](https://doi.org/10.1101/2020.06.01.127043).

## 4. Todos los parámetros experimentales ajustables

Los factores son fracciones conservadas: 50% significa f=0,5, no reducción del 50% de todas las corrientes medidas. Opciones genéricas: 25, 50, 75, 90, 100, 125, 150, 200%; 100% nativo. Aplicar cambios confirma la región; Aplicar todos confirma todas las selecciones. Los coeficientes del código conservan unidades nativas, no armonizadas.

![Intervention panel](assets/interventions_es.png)

### Nodo sinoauricular

[S1 — Fabbri et al. (2017)](https://doi.org/10.1113/JP273259); [S2 — Loewe et al. (2019)](https://doi.org/10.1016/j.bpj.2019.07.037); [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557)

**INa (`fac_SAN_0`)** — Corriente rápida de Na⁺: despolarización regenerativa y excitabilidad; su reducción puede dificultar la propagación.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `i_Na.g_Na = 0.0223 × f`.

**ICaL (`fac_SAN_1`)** — Corriente de Ca²⁺ de tipo L: corriente entrante durante la despolarización, meseta y entrada de calcio; especialmente importante en la excitación nodal.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `i_CaL.P_CaL = 0.5046812 × f`.

**IKr (`fac_SAN_2`)** — Corriente rectificadora tardía rápida de K⁺: corriente repolarizante saliente; su reducción puede prolongar la repolarización.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `i_Kr.g_Kr = 0.004989099 × sqrt(Ko/5.4) × f`.

**IKs (`fac_SAN_3`)** — Corriente rectificadora tardía lenta de K⁺: contribuye a la reserva de repolarización; el efecto depende de la frecuencia y del modelo.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `i_Ks.g_Ks_ = 0.000863714 × f`.

**ISO (nM) (`iso`)** — Isoproterenol, agonista β-adrenérgico; estimula la regulación del automatismo dependiente de AMPc. Concentración del modelo, no dosis sistémica.

Valor basal / opciones / unidades: 0 / 0, 10, 100, 1000 / nM.

Correspondencia implementada: `Rate_modulation_experiments.Iso_cas → u[0]; cAMP.kiso`.

**ACh (nM) (`ach`)** — Acetilcolina; modifica la señalización muscarínica y GIRK/IKACh. Puede reducir el automatismo.

Valor basal / opciones / unidades: 0 / 0, 10, 100, 1000 / nM.

Correspondencia implementada: `Rate_modulation_experiments.ACh_cas → u[1]; cAMP.kach and donor IKACh`.

**K⁺ outside (mM) (`ko`)** — El K⁺ extracelular modifica potenciales de equilibrio, corrientes y disponibilidad a través del potencial de membrana; los efectos pueden ser no monótonos.

Valor basal / opciones / unidades: 5.4 / 3.2, 3.5, 5.4, 7 / mM.

Correspondencia implementada: `Ionic_values.Ko → u[2]`.

**Ca²⁺ outside (mM) (`cao`)** — El Ca²⁺ extracelular modifica la fuerza impulsora, entrada y retroalimentación dependiente de calcio; no es calcio intracelular ni un baño global.

Valor basal / opciones / unidades: 1.8 / 1.2, 1.8, 2.4 / mM.

Correspondencia implementada: `Ionic_values.Cao → u[3]`.


### Cardiomiocito auricular

[A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011)

**INa (`fac_Atrium_0`)** — Corriente rápida de Na⁺: despolarización regenerativa y excitabilidad; su reducción puede dificultar la propagación.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `ina.gNa = 23 × f`.

**ICaL (`fac_Atrium_1`)** — Corriente de Ca²⁺ de tipo L: corriente entrante durante la despolarización, meseta y entrada de calcio; especialmente importante en la excitación nodal.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `ical.scale = (1 + 0.5 β) × f`.

**IKr (`fac_Atrium_2`)** — Corriente rectificadora tardía rápida de K⁺: corriente repolarizante saliente; su reducción puede prolongar la repolarización.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `ikr.gKr = 0.035 × f`.

**IKs (`fac_Atrium_3`)** — Corriente rectificadora tardía lenta de K⁺: contribuye a la reserva de repolarización; el efecto depende de la frecuencia y del modelo.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `iks.gKs_base = 0.0035 × f; gKs = (1 + AF + 2β) × gKs_base`.

**β drive (%) (`abeta`)** — Orden adrenérgica normalizada, no concentración. Modula ICaL, IKs, IKur, bomba Na/K, SERCA, RyR y troponina C.

Valor basal / opciones / unidades: 0 / 0, 25, 50, 75, 100 / %.

Correspondencia implementada: `mode.beta_command → u[0]; dβ/dt=(command−β)/5000 ms`.

**IKACh target (%) (`achatr`)** — Activación diana de la vía colinérgica de K⁺, no porcentaje de bloqueo; depende también del voltaje, Na⁺ y K⁺.

Valor basal / opciones / unidades: 0 / 0, 9.1, 33.3, 50, 80, 90.9 (internal: 0, .0125, .0625, .125, .5, 1.25) / % target / internal CCh command.

Correspondencia implementada: `ikach.cch_command → u[1]; dC/dt=(command−C)/1000 ms; activation C/(C+0.125)`.

**K⁺ outside (mM) (`ako`)** — El K⁺ extracelular modifica potenciales de equilibrio, corrientes y disponibilidad a través del potencial de membrana; los efectos pueden ser no monótonos.

Valor basal / opciones / unidades: 5.4 / 3.2, 2.5, 3.5, 5.4, 7, 9 / mM.

Correspondencia implementada: `ion.K_o → u[4]`.

**Ca²⁺ outside (mM) (`acao`)** — El Ca²⁺ extracelular modifica la fuerza impulsora, entrada y retroalimentación dependiente de calcio; no es calcio intracelular ni un baño global.

Valor basal / opciones / unidades: 1.8 / .9, 1.2, 1.8, 2.4, 3 / mM.

Correspondencia implementada: `ion.Ca_o → u[5]`.

**Na⁺ outside (mM) (`anao`)** — El Na⁺ extracelular modifica la fuerza impulsora del sodio y términos de intercambio/bombeo auriculares.

Valor basal / opciones / unidades: 140 / 120, 130, 140, 150, 160 / mM.

Correspondencia implementada: `ion.Na_o → u[6]`.


### Nodo auriculoventricular

[N1 — Inada et al. (2009)](https://doi.org/10.1016/j.bpj.2009.06.056); [N2 — Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021)](https://doi.org/10.1371/journal.pone.0254749)

**INa (`fac_AVN_0`)** — Corriente rápida de Na⁺: despolarización regenerativa y excitabilidad; su reducción puede dificultar la propagación.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `PH.AVN[0]: AN/NH native coefficient 5e-7 × f; N1–N3 zero`.

**IKr (`fac_AVN_2`)** — Corriente rectificadora tardía rápida de K⁺: corriente repolarizante saliente; su reducción puede prolongar la repolarización.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `PH.AVN[2]: AN 0.0015, N1–N3 0.0035, NH 0.002, each × f`.

**Input source (`avnMode`)** — Seguir captura auricular o estimular AN independientemente; no se impone captura ventricular.

Valor basal / opciones / unidades: Atrial capture / Atrial capture, Independent pacing / mode.

Correspondencia implementada: `avnMode: follow / paced`.

**Lab BCL (ms) (`avnBCL`)** — Longitud de ciclo básica de estimulación independiente de AN; sin efecto en modo de seguimiento. Permite estudiar recuperación y conducción.

Valor basal / opciones / unidades: 825 / 825, 325, 225, 190, 175, 150 / ms.

Correspondencia implementada: `avnBCL; nextAVNStim increment in paced mode`.

**ACh (µM) (`avnAch`)** — Acetilcolina en la formulación nodal; las unidades y mecanismos difieren de los controles sinoauricular y auricular.

Valor basal / opciones / unidades: 0 / 0, 0.05, 0.1, 0.2, 0.35, 0.5, 1 / µM.

Correspondencia implementada: `AVN inputs u[0]`.

**gCaL (% native) (`avnG`)** — Escala de conductancia de Ca²⁺ tipo L; modifica despolarización y conducción. Puede producir fallo sostenido, no un patrón de bloqueo predefinido.

Valor basal / opciones / unidades: 100 / 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100, 105, 110, 115, 120, 125, 130, 135, 140, 145, 150, 155, 160, 165, 170, 175, 180, 185, 190, 195, 200 / %.

Correspondencia implementada: `AVN inputs u[1]; AN 0.0185, N1–N3 0.009, NH 0.021 × u[1] × PH.AVN[1]`.

**K⁺ outside (mM) (`avnK`)** — El K⁺ extracelular modifica potenciales de equilibrio, corrientes y disponibilidad a través del potencial de membrana; los efectos pueden ser no monótonos.

Valor basal / opciones / unidades: 5.4 / 3.2, 3, 4, 5.4, 7, 9 / mM.

Correspondencia implementada: `AVN inputs u[2]`.


### Haz de His y fibras de Purkinje

[P1 — Trovato et al. (2020)](https://doi.org/10.1016/j.yjmcc.2020.04.001)

**INa (`fac_Purkinje_0`)** — Corriente rápida de Na⁺: despolarización regenerativa y excitabilidad; su reducción puede dificultar la propagación.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `pp[2]; ina.gNa = 39.4572 × f`.

**ICaL (`fac_Purkinje_1`)** — Corriente de Ca²⁺ de tipo L: corriente entrante durante la despolarización, meseta y entrada de calcio; especialmente importante en la excitación nodal.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `pp[3]; ical.PCa scaling`.

**IKr (`fac_Purkinje_2`)** — Corriente rectificadora tardía rápida de K⁺: corriente repolarizante saliente; su reducción puede prolongar la repolarización.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `pp[4]; ikr.gKr = 0.0342 × f`.

**IKs (`fac_Purkinje_3`)** — Corriente rectificadora tardía lenta de K⁺: contribuye a la reserva de repolarización; el efecto depende de la frecuencia y del modelo.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `pp[7]; iks.gKs = 0.0029 × f`.

**INaL (`fac_Purkinje_4`)** — Corriente tardía de Na⁺: componente entrante sostenido durante el potencial de acción; su aumento puede prolongar la meseta.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `pp[8]; inal.gNaL = 0.0189 × f`.

**K⁺ outside (mM) (`pK`)** — El K⁺ extracelular modifica potenciales de equilibrio, corrientes y disponibilidad a través del potencial de membrana; los efectos pueden ser no monótonos.

Valor basal / opciones / unidades: 5.4 / 3.2, 3.5, 4, 5.4, 7, 9 / mM.

Correspondencia implementada: `pp[0]`.

**Ca²⁺ outside (mM) (`pCa`)** — El Ca²⁺ extracelular modifica la fuerza impulsora, entrada y retroalimentación dependiente de calcio; no es calcio intracelular ni un baño global.

Valor basal / opciones / unidades: 1.8 / 1.2, 1.8, 2.4 / mM.

Correspondencia implementada: `pp[1]`.


### Cardiomiocitos ventriculares

[V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890); [V2 — Tomek et al. (2020)](https://doi.org/10.1101/2020.06.01.127043)

**INa (`fac_Ventricle_0`)** — Corriente rápida de Na⁺: despolarización regenerativa y excitabilidad; su reducción puede dificultar la propagación.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `vp[2] = 11.7802 × f; INa.GNa`.

**ICaL (`fac_Ventricle_1`)** — Corriente de Ca²⁺ de tipo L: corriente entrante durante la despolarización, meseta y entrada de calcio; especialmente importante en la excitación nodal.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `vp[3] = 0.000083757 × f; ICaL.PCa_b`.

**IKr (`fac_Ventricle_2`)** — Corriente rectificadora tardía rápida de K⁺: corriente repolarizante saliente; su reducción puede prolongar la repolarización.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `vp[1] = 0.0321 × f; IKr.GKr_b`.

**IKs (`fac_Ventricle_3`)** — Corriente rectificadora tardía lenta de K⁺: contribuye a la reserva de repolarización; el efecto depende de la frecuencia y del modelo.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `vp[4] = f; native IKs.GKs_b 0.0011`.

**INaL (`fac_Ventricle_4`)** — Corriente tardía de Na⁺: componente entrante sostenido durante el potencial de acción; su aumento puede prolongar la meseta.

Valor basal / opciones / unidades: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Correspondencia implementada: `vp[5] = f; native INaL.GNaL_b 0.0279`.

**K⁺ outside (mM) (`vK`)** — El K⁺ extracelular modifica potenciales de equilibrio, corrientes y disponibilidad a través del potencial de membrana; los efectos pueden ser no monótonos.

Valor basal / opciones / unidades: 5 / 3.2, 3.5, 4, 5, 7, 9 / mM.

Correspondencia implementada: `vp[0]`.

## 5. Señalización autonómica

La extensión sinoauricular se fundamenta en [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557); [S4 — Behar & Yaniv (2016)](https://doi.org/10.1152/ajpheart.00076.2016). ISO y ACh modulan la regulación dependiente de AMPc/GIRK; la adaptación propia incluye ganancia provisional 0,5 del desplazamiento de ICaL. En la aurícula, β se aproxima exponencialmente a la orden con τ=5000 ms. Los efectos estáticos proceden del código de Grandi y la interpolación dinámica es propia. Para β=1, AF=0 y factores nativos: escala ICaL 1,5, argumento de voltaje +3 mV; conductancias IKs e IKur ×3, argumento IKs +40 mV; KmNai de bomba Na/K 11→8,25 mM; Kmf de SERCA 0,000615→0,0003075 mM; coeficiente de activación RyR ×2; tasa de disociación de troponina C ×1,5. Son parámetros de ecuaciones, no cambios idénticos de todas las corrientes. La variable colinérgica C se aproxima a la orden con τ=1000 ms; activación C/(C+0,125). La ACh del NAV no es intercambiable con estas órdenes. Consultar [correspondencias archivadas](../registries/historical_model_registries/Atrial_beta_mapping.json) y [A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011).

## 6. Perfiles farmacológicos

Seleccionar Farmacología, elegir un perfil y aplicar. Los factores multiplican parámetros nativos en un límite temporal común, sin reiniciar estados iónicos. Restaurar antes de elegir otro perfil. Son intervenciones agudas, sin cinética de unión ni farmacocinética. Las concentraciones de referencia históricas NO son dosis clínicas ni controles de la interfaz. Para bloqueo simple del poro, fracción conservada f=1/(1+(C/IC50)^h), con h=1 en el registro candidato. Los factores no indicados valen uno.

### Mexiletine

Tomek 2019 Fig. 5C; referencia V de 10 µM. INa auricular 0,95 y bloqueo tardío P son extrapolaciones propias. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Cardiomiocito auricular: INa ×0.95
- Haz de His y fibras de Purkinje: INaL ×0.46
- Cardiomiocitos ventriculares: ICaL ×0.8, IKr ×0.91, INaL ×0.46

### Dofetilide

Tomek 2019 Fig. 4A/B; referencia V 0,1 µM. A/P 0,5 son aproximaciones; V 0,15 queda fuera de las opciones genéricas. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Cardiomiocito auricular: IKr ×0.5
- Haz de His y fibras de Purkinje: IKr ×0.5
- Cardiomiocitos ventriculares: IKr ×0.15

### Lidocaine

10 µM ilustrativos; IC50 INa 44, INaL 10,79 µM citadas en apéndice de Tomek (Passini/Crumb); INa auricular 0,95 es propia. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Cardiomiocito auricular: INa ×0.95
- Haz de His y fibras de Purkinje: INa ×0.814815, INaL ×0.519
- Cardiomiocitos ventriculares: INa ×0.814815, INaL ×0.519

### Flecainide

44 µM ilustrativos; IC50 INa 127, INaL 44 µM de Nagatomo citadas en Tomek; extrapolación regional aproximada. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Cardiomiocito auricular: INa ×0.74269
- Haz de His y fibras de Purkinje: INa ×0.74269, INaL ×0.5
- Cardiomiocitos ventriculares: INa ×0.74269, INaL ×0.5

### Quinidine

Trovato 2022 Tabla 1, 3 µM; IC50 INa 35, ICaL 2,9, IKr 1,26 µM. Ito candidato no integrado. [D1 — Trovato et al. (2022)](https://doi.org/10.3389/ftox.2022.992650).

- Cardiomiocito auricular: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775
- Haz de His y fibras de Purkinje: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775
- Cardiomiocitos ventriculares: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775

### Verapamil

Trovato 2022 Tabla 1, 0,1 µM; IC50 INa 29, ICaL 0,2, IKr 0,6 µM. ICaL SAN 0,9 y NAV 0,85 son ajustes propios tras pruebas, no IC50 nodales publicadas. Ito omitida. [D1 — Trovato et al. (2022)](https://doi.org/10.3389/ftox.2022.992650).

- Nodo sinoauricular: ICaL ×0.9
- Cardiomiocito auricular: ICaL ×0.666667
- Nodo auriculoventricular: ICaL ×0.85
- Haz de His y fibras de Purkinje: INa ×0.996564, ICaL ×0.666667, IKr ×0.857143
- Cardiomiocitos ventriculares: INa ×0.996564, ICaL ×0.666667, IKr ×0.857143

## 7. Fisiopatología

| Perfil | Intervención real | Interpretación |
|---|---|---|
| LQT2-like | IKr P/V ×0,5 | Menor reserva de repolarización |
| LQT3-like | INaL P/V ×2 | Corriente entrante sostenida |
| SQT1-like | IKr P/V ×1,5 | Repolarización más rápida |
| Hiperpotasemia | K extracelular 7 mM en las cinco regiones | Despolarización basal y disponibilidad de Na⁺ |
| Hipopotasemia | K extracelular 3,2 mM en las cinco regiones | Hiperpolarización y prolongación en la preparación ensayada |
| Bradicardia sinusal | ICaL SAN ×0,9 | Reducción de frecuencia espontánea |
| Deterioro progresivo de conducción AV | ICaL NAV ×0,75 | Retardo y posible fallo sostenido, sin patrón de bloqueo impuesto |

Factores elegidos y ensayados en el proyecto, no mutaciones específicas ni predicciones clínicas. Referencias de base: [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890); [N1 — Inada et al. (2009)](https://doi.org/10.1016/j.bpj.2009.06.056). Resultados históricos DS02 de APD90 media V1: basal 285,20 ms; LQT2 379,29; LQT3 360,89; SQT1 229,90; hiperpotasemia 230,72; hipopotasemia 363,53. Son resultados de ensayos cortos históricos, no valores garantizados de la interfaz final. LQT1 y trastornos globales de calcio no se incorporaron como perfiles definitivos. Consultar [validación](VALIDATION.md).

## 8. Registros y medidas

![Comparación celular](assets/ap_es.png)

Potencial en mV; los registros de calcio son concentraciones citosólicas de los modelos, no fluorescencia. Corrientes adicionales auriculares INa, ICaL, IKur, IKACh y del NAV ICaL, IKACh, IKr, INaCa en pA/pF; Cai del NAV en nM. Seleccionar célula o nodo y comprobar unidades. Los marcadores indican cruces de activación, no inicio del estímulo. Activar Cursores, seleccionar A/B y situarlos sobre el registro. Los valores detallados corresponden a la instantánea conservada anterior más próxima.

La comparación celular necesita dos eventos adyacentes válidos; el control corresponde a un ciclo completo anterior a la intervención. Capturar el último ciclo completo de la condición vigente. Se exigen 40 ms previos, separación de eventos ≥80 ms y ≥20 muestras; se conserva hasta 300 ms de historia previa. Basal = mínimo previo, pico = máximo entre −3 y +100 ms, pendiente máxima muestreada entre −20 y +30 ms. Medida tipo APD90 = tiempo desde activación hasta primer cruce descendente del nivel basal + 0,1×(pico−basal), tras el pico y con amplitud >10 mV; interpolación lineal. No equivale necesariamente a APD90 desde umbral. Muestras cada 0,2 ms limitan pendiente y tiempo; sin cruce, no hay medida válida.

## 9. ECG simplificado

![Comparación ECG](assets/ecg_es.png)

E(t)=0,01[V1(t)−V12(t)]+0,0012[A(t)−A(t−30 ms)]. Voltajes en mV, salida en unidades arbitrarias. Proyección propia reducida, sin torso ni derivación II clínica. El segundo término supone separación espacial auricular efectiva. Refinado/Suave aplican filtro gaussiano simétrico únicamente al término auricular (σ 8/12 ms, ±3σ), sin modificar el ventricular. Hasta 36 ms de cálculo adelantado para alinear. Escala fija 0,92458 mV equivalentes/u.a., no calibración clínica. QRS estrecho por cadena corta; ST puede no ser isoeléctrico; P/T aproximadas. Se omite la contribución directa del sistema de conducción. Para dos ciclos completos se necesitan tres límites auriculares; alinear por despolarización auricular para estudiar bloqueo, o ventricular si existe respuesta. Sin estiramiento temporal. No aplicar criterios clínicos de QT/PR.

## 10. Parámetros numéricos fijos

SAN: RK4 máximo 20 µs; aurícula RK4 máximo 5 µs; NAV RK4 máximo 10 µs con reducción de paso; P/V método Lawson RK4 de factor integrante para compuertas seleccionadas y RK4 ordinario en los demás estados, máximo 0,04 ms con restricciones adicionales. P/V: 908 estados; separación 250 µm; capacitancias P 399,1393461825 pF y V 153,3576 pF; conductancias internas C×0,9/0,0625 (P) y C×0,1171/0,0625 (V), unión 100 nS. Relevo SAN→A +30 ms; A→AN −2 nA durante 1 ms; NH→P +20 ms, −66 A/F durante 2 ms en cuatro nodos proximales. Muestreo 0,2 ms, lotes 8 ms, instantáneas 8 ms. Los estados iniciales son fijos y se recuperan al reiniciar. Estos ajustes son de la implementación propia, no parámetros publicados como red completa. Myokit se utilizó como referencia de desarrollo ([M1 — Clerx et al. (2016)](https://doi.org/10.1016/j.pbiomolbio.2015.12.008)); el navegador ejecuta otros motores. Consultar [arquitectura](SCIENTIFIC_MODEL.md) y [compilación](../BUILD.md).

## 11. Reproducibilidad y uso docente

Reiniciar, seleccionar célula y modo de registro, esperar control completo, anotar longitud de ciclo basal, aplicar intervención, registrar instante efectivo y duración, esperar ciclos completos, capturar y exportar CSV/diagnósticos/configuración. Para comparaciones independientes, reiniciar: el lavado no restablece el estado iónico previo. JSON de configuración no es un punto de restauración del estado. CSV contiene muestras conservadas, no todos los estados del integrador. Contrastar la hipótesis con las respuestas calculadas. Ante ausencia de propagación, inspeccionar registros antes y después; ante fallo numérico, guardar diagnóstico y no interpretarlo como patología. Consultar [limitaciones](LIMITATIONS.md) y [prácticas](CLASSROOM_EXERCISES.md).

## 12. Índice de controles de visualización y adquisición

| ID | Opciones (interfaz inglesa / código) | Significado |
|---|---|---|
| `speed` | 0.1×, 0.2×, 0.25×, 0.5×, 1×, Max · hardware limited | Velocidad solicitada, no paso de integración |
| `recording` | Left-to-right sweep, Rolling window | Barrido o ventana móvil |
| `timebase` | 20 ms, 100 ms, 500 ms, 1 s, 3.3 s, 10 s, 30 s, 1 min, 2 min, 5 min, Fit recording, Custom… | Duración visible, no duración calculada |
| `displayRefresh` | Auto (15–30 fps), 30 fps, 15 fps · Eco | Frecuencia de dibujo |
| `traceHeight` | Compact, Normal, Tall | Altura visual |
| `voltageScale` | Fixed, Auto | Límites fijos/automáticos del eje |
| `historyBudget` | 64 MiB, 128 MiB, 256 MiB, 512 MiB, Entire session (RAM; caution) | Presupuesto de memoria; 0 sin límite |
| `compareCell` | SAN, A, AN, N1, N2, N3, NH, P1, P2, P3, P4, P5, P6, P7, P8, V1, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, V12 | Célula para comparación de PA |
| `sanExtra` | None, Cytosolic Ca²⁺ | Calcio citosólico opcional |
| `atrialExtra` | None, Cytosolic Ca²⁺, INa (pA/pF), ICaL (pA/pF), IKur (pA/pF), IKACh (pA/pF) | Registro de calcio/corriente opcional |
| `avnView` | AN, N1, N2, N3, NH, All five cells | Seleccionar célula o superposición NAV |
| `avnCell` | AN, N1, N2, N3, NH | Célula NAV para registro adicional |
| `avnSignal` | None, ICaL (pA/pF), IKACh (pA/pF), IKr (pA/pF), INaCa (pA/pF), Cai (nM) | Variable adicional NAV |
| `pNode` | P1 · proximal, P2, P3, P4, P5, P6, P7, P8 · junction | Nodo de registro de Purkinje |
| `pExtra` | None, Cytosolic Ca²⁺ | Calcio opcional |
| `vNode` | V1 · junction, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, V12 · distal | Nodo de registro ventricular |
| `ventExtra` | None, Cytosolic Ca²⁺ | Calcio opcional |
| `ecgMode` | Raw, Refined · σ 8 ms, Soft · σ 12 ms | Filtrado del ECG, no dinámica iónica |
| `ecgAlign` | Atrial activation, Ventricular activation | Referencia temporal de comparación ECG |
| `drugProfile` | No drug / washout, Mexiletine, Dofetilide, Lidocaine, Flecainide (approx.), Quinidine (approx.), Verapamil (approx.) | Perfil farmacológico pendiente |
| `dsProfile` | Healthy condition, LQT2-like, LQT3-like, SQT1-like, Hyperkalemia, Hypokalemia, Sinus bradycardia, Progressive AV conduction impairment | Perfil fisiopatológico pendiente |

Controles adicionales: Reproducir/Pausa (global, repetido por panel), Reiniciar todo, Tutorial, pantalla completa, segundos personalizados y establecer, inspeccionar PA distal ventricular mientras sigue la integración, zoom ±, desplazamiento temporal, En directo, ajustar registro, Cursores A/B/Borrar, marcadores de activación, visibilidad de cadena, intensidad de iluminación (solo visual), exportar registros y diagnóstico, capturar último ciclo, superposición/sombreado ECG y expandir, capturar dos ciclos, aplicar región/global, lavado/restauración, guardar/cargar JSON. El selector de idioma recarga la interfaz. Los ajustes visuales no cambian la cinética iónica.

## 13. Referencias científicas

- **S1.** Fabbri et al. (2017), Computational analysis of the human sinus node action potential: model development and effects of mutations. [DOI](https://doi.org/10.1113/JP273259).
- **S2.** Loewe et al. (2019), Hypocalcemia-Induced Slowing of Human Sinus Node Pacemaking. [DOI](https://doi.org/10.1016/j.bpj.2019.07.037).
- **S3.** Linder et al. (2025), Sympathetic stimulation can compensate for hypocalcaemia-induced bradycardia in human and rabbit sinoatrial node cells. [DOI](https://doi.org/10.1113/JP287557).
- **S4.** Behar & Yaniv (2016), Dynamics of PKA phosphorylation and gain of function in cardiac pacemaker cells: a computational model analysis. [DOI](https://doi.org/10.1152/ajpheart.00076.2016).
- **A1.** Grandi et al. (2011), Human atrial action potential and Ca2+ model: sinus rhythm and chronic atrial fibrillation. [DOI](https://doi.org/10.1161/CIRCRESAHA.111.253955).
- **A2.** Voigt, Heijman et al. (2013), Impaired Na+-dependent regulation of acetylcholine-activated inward-rectifier K+ current modulates action potential rate dependence in patients with chronic atrial fibrillation. [DOI](https://doi.org/10.1016/j.yjmcc.2013.03.011).
- **N1.** Inada et al. (2009), One-dimensional mathematical model of the atrioventricular node including atrio-nodal, nodal, and nodal-his cells. [DOI](https://doi.org/10.1016/j.bpj.2009.06.056).
- **N2.** Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021). [DOI](https://doi.org/10.1371/journal.pone.0254749).
- **P1.** Trovato et al. (2020), Human Purkinje in silico model enables mechanistic investigations into automaticity and pro-arrhythmic abnormalities. [DOI](https://doi.org/10.1016/j.yjmcc.2020.04.001).
- **V1.** Tomek et al. (2019), Development, calibration, and validation of a novel human ventricular myocyte model in health, disease, and drug block. [DOI](https://doi.org/10.7554/eLife.48890).
- **V2.** Tomek et al. (2020), ToR-ORd-dynCl update (preprint). [DOI](https://doi.org/10.1101/2020.06.01.127043).
- **D1.** Trovato et al. (2022), Cross clinical-experimental-computational qualification of in silico drug trials on human cardiac Purkinje cells for proarrhythmia risk prediction. [DOI](https://doi.org/10.3389/ftox.2022.992650).
- **M1.** Clerx et al. (2016), Myokit: A simple interface to cardiac cellular electrophysiology. [DOI](https://doi.org/10.1016/j.pbiomolbio.2015.12.008).

Antecedentes adicionales y repositorios: [REFERENCES.md](REFERENCES.md). Las IC50 secundarias se atribuyen al apéndice del modelo; quedan referencias secundarias por verificar. No se interpreta individualmente cada constante cinética fija; consultar [registros históricos](../registries/historical_model_registries/README.md) y código ejecutable. Se agradecen validaciones independientes y avisos de posibles errores.

## Resultados publicados y protocolos experimentales


**Reproducción cualitativa** significa que un resultado numérico histórico reproduce la dirección del efecto publicado, no que se haya replicado cuantitativamente el trabajo original ni realizado una nueva validación de RC02c.

| Referencia | Evidencia histórica | Protocolo en RC02c |
|---|---|---|
| [Loewe et al. (2019)](https://doi.org/10.1016/j.bpj.2019.07.037) | **Reproducción cualitativa:** 72,76 → 46,34 latidos/min con Ca extracelular 1,2 mM (SAN-0.3, ventana tardía). | Reiniciar; reducir Ca de 1,8 a 1,2 mM en el nodo sinoauricular; ISO 0; aplicar y medir ciclos completos. |
| [Linder et al. (publicación electrónica 2025)](https://doi.org/10.1113/JP287557) | **Reproducción cualitativa:** 46,34 → 107,01 latidos/min con ISO 100 nM y Ca 1,2 mM. Se supera la frecuencia basal, no se restaura exactamente. | Comparar condiciones independientes tras reiniciar: basal, Ca 1,2 mM, Ca 1,2 mM con ISO 10, 100 o 1000 nM. |
| [Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890), mexiletina | **Reproducción cualitativa:** duración V1 285,06 → 264,06 ms (PH03c2b2a). | Capturar control, aplicar mexiletina, comparar ciclos completos. El perfil regional actual no es idéntico al histórico. |
| [Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890), dofetilida | **Reproducción cualitativa** de prolongación: 285,06 → 375,40 ms; no se ha reproducido el protocolo de posdespolarizaciones precoces. | Aplicar dofetilida y comparar duración del potencial de acción de V1. |

Consultar [datos y metodología](REPRODUCED_FINDINGS.md). Las exposiciones agudas no equivalen a los protocolos publicados en estado estacionario. En DS02 no se detectaron eventos SAN en la ventana breve de hipocalcemia; repetir en RC02c y no asumir el resultado. Si no hay ciclos completos, indicar que la frecuencia no es medible.

## Experimento propuesto: influencia electrotónica recíproca

La unión P8–V1 (100 nS) permite corrientes iguales y opuestas, dependientes de la diferencia de potencial. Reiniciar; registrar P8 y V1; modificar IKr ventricular al 50 % dejando IKr de Purkinje al 100 %; aplicar únicamente los cambios ventriculares. Comparar duración de los potenciales de acción en P8, P1 y V1 y retraso P8–V1; repetir con 150 % tras reiniciar. La intervención afecta a los doce cardiomiocitos ventriculares, no solo a V1. El resultado aún no se ha comprobado específicamente. No existe acoplamiento electrotónico retrógrado entre Purkinje y NH en este modelo.

