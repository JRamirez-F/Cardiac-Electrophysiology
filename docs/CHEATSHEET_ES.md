# Electrofisiología cardíaca · Guía rápida

## ¿Qué se está simulando?

Los registros celulares se obtienen mediante la integración numérica de las ecuaciones diferenciales de modelos biofísicos publicados. Las intervenciones experimentales modifican parámetros de dichas ecuaciones; los cambios en el potencial de membrana, el calcio intracelular, el automatismo, la conducción y la repolarización se calculan durante la simulación, no se seleccionan de una colección de registros predefinidos. El ECG simplificado se obtiene a partir de la actividad eléctrica simulada. Son predicciones de los modelos, no medidas experimentales ni resultados fisiológicos garantizados.


**Inicio en pausa → Reproducir → 0,1× o 0,2× → registrar en condiciones basales → intervenir → comparar → exportar.**

| Para… | Pasos |
|---|---|
| Cambiar la velocidad | Seleccionar la velocidad de reproducción; Máx. depende del equipo |
| Examinar una región | Seleccionar AN/N1/N2/N3/NH, P1–P8 o V1–V12 |
| Ampliar o consultar registros previos | Ajustar la base de tiempos, +/− o flechas; En directo vuelve al registro actual |
| Medir | Activar Cursores; seleccionar A o B y hacer clic o arrastrar sobre el registro |
| Modificar una región | Experimental → región → ajustar valores → Aplicar cambios |
| Combinar intervenciones | Ajustar valores en varias regiones → Aplicar todos los cambios |
| Aplicar un fármaco | Farmacología → perfil → aplicar; el lavado restablece los parámetros |
| Explorar una alteración | Fisiopatología → perfil → activar; restablecer las condiciones basales |
| Comparar potenciales de acción | Abrir el comparador, esperar a completar un ciclo basal, seleccionar la célula y capturar el último potencial completo |
| Comparar el ECG | Abrir el ECG y el comparador; registrar dos ciclos basales completos, intervenir y capturar los dos últimos ciclos |
| Guardar | CSV: registros; JSON de diagnóstico: eventos/rendimiento; JSON de configuración: parámetros |
| Empezar de nuevo | Restablecer todo (borra los registros y vuelve a pausa) |

**Tres prácticas:** 1) Modulación adrenérgica del nodo sinoauricular: frecuencia e intervalo TP. 2) Perfiles tipo LQT2 y SQT1: duración del potencial de acción y repolarización. 3) Deterioro progresivo de la conducción auriculoventricular: actividad auricular sin respuesta ventricular.

**Conceptos clave:** nodo sinoauricular, cardiomiocito auricular, nodo auriculoventricular, haz de His y fibras de Purkinje, cardiomiocito ventricular. 100% representa el valor basal; 50%, la mitad. Los parámetros guardados no restauran el estado iónico. El ECG es una aproximación docente en mV equivalentes, no una derivación clínica. Exportar antes de restablecer o cambiar de idioma.
