# IIQ3843 – Procesamiento de hidrógeno para energías sostenibles.

# Proyecto Individual - Modelamiento isobárico en tanques de LH2 con radiación solar
## Ignacio Campos Silva



## Tecnología y contexto energético

### El hidrógeno verde y la transición energética en Chile
El hidrógeno verde (H2V) es el hidrógeno producto de la electrólisis del agua por medios energéticos renovables (como pueden ser las fuentes electricas solares o eólicas). El H2V y sus derivados como el amoniaco o metanol, son claves para el desarrollo de opciones energéticas de bajas emisiones, en especial en contextos complejos de electrificar, como pueden ser el transporte terrestre, maritimo o aéreo de larga distancia. De manera adicional, también se hallan usos en el almacenamiento energético y fabricación de otros productos como fertilizantes, cemento, explosivos, entre otros (CORFO, 2026).

Chile adoptó el desarrollo del H2V como política de estado con la Estrategia Nacional de Hidrógeno Verde (Ministerio de Energía, 2020), esto en base a su gran potencial de desarrollo en base a los recursos renovables del país, la estrategia presenta los siguientes focos:
* Recursos: Se estima un potencial energético renovable de más de 1.800 GW, lo que equivale a a más de 70 veces la demanda electrica nacional. Además, se destaca que en el norte del país se cuenta con la mayor radiación solar del planeta junto a una condición ideal de vientos en tierra en la zona austral.
* Metas: Producir el hidrógeno verde más competitivo del planeta (< 1,5 USD/Kg) y contar con un potencial de producción de 160 Mton/año para el 2030.
* Impacto climático: Se podrían mitigar hasta el 25% de las emisiones del país al 2050 mediante el uso de H2V.
* Impacto económico: Chile podría alcanzar cerca del 6% del comercio internacional de H2V hacia el 2050, lo que se traduce en hasta US$13.000 millones anuales, lo que sería equivalente a 3,9 puntos adicionales del PIB, y hasta 85.000 empleos directos.

A nivel global, el hidrógeno verde igualmente se presenta como una de las principales alternativas para alcanzar los objetivos internacionales de descarbonización energética. Otro caso de desarrollo de esta industria es el de Acciona Energía con la planta industrial de hidrógeno verde de España, denotando un interés de la industria eléctrica por el desarrollo de proyectos en pro del medio ambiente (Acciona Energía, s.f).

En la actualidad, no se ha tenido el avance deseado tanto en la estrategia nacional de hidrógeno verde, como su evolución de mercado a nivel global, lo que ha llevado al retiro de grandes proyectos como es el caso de H2Magallanes, el cual según sus directivos, no resulta economicamente viable dadas las evoluciones vistas del mercado y demanda para este tipo de alternativas (Lopez, 2026). Sin embargo, esta tecnología sigue presentando un potencial enorme para su desarrollo dentro de nuestro país, además de suponer una solución para la dependencia de combustibles importados, junto con formar parte uno de los grandes desafíos a nivel de ingeniería para poder hacer de esta solución energética algo fáctico y viable para un uso másivo como reemplazo de los combustibles fósiles. En esta última linea, aún se presenta un interés por el H2V como lo es el reciente proyecto para el uso de hidrógeno como fuente de respaldo energético para Data Centers en la zona sur del país (Oyarzun, 2026).


## Objetivo del Proyecto
Cuantificar el efecto de la radiación solar sobre el BOG, tasa de evaporación y temperatura del BOG en un tanque de LH2 isobárico, utilizando un modelo de vapor en no equilibrio y forzando con datos solares medidos en la costa y en el interior del norte de Chile.

### Motivación
Con tal de poder análizar el proceso de funcionamiento de la industria del hidrógeno y como podría ser aplicada en el caso nacional, se realizará un estudio de los efectos solares en los tanques de almacenamiento de LH2 en norte del país, donde operarán en el sitio con la mayor irradiancia del planeta, por lo que cualquier tanque de LH2 que se encuentre en la zona estará expuesto a este sol durante el día, seguido de una noche con un cieo muy seco y frio. Saber si este forzamiento extremo genera perdidas apreciables por evaporación es de gran relevancia para el diseño de tanques y sistemas de manejo del BOG.

## Brecha y modificaciones

### Brecha
Los modelos de evaporación isobárica de líquidos criogénicos en tanques verticales han desarrollado modelos de equilibrio y no equilibrio para un perfil de temperaturas verticales (Huerta. Vesovic, 2019a & 2019b), realizado validaciones computacionales por CFD (Huerta. Vesovic, 2021 & 2024) y entregado herramientas de código abierto para su análisis. Sin embargo, para los propósitos de este proyecto se han hallado las siguientes brechas
* **Forzamiento externo dado solamente por la temperatura del aire:** Los modelos analizados y otros estudios sobre los efectos ambientales (Yu. et al, 2026)(Ravichandran. Cavaliere, 2025) la condición de borde externa está tada por la temperatura del aire, ya sea como un valor promedio o variable, pero la radiación solar y sus efectos no se representan.
* **Los estudios con radiación son para GNL:** Se hallaron estudios que si incluyen los efectos de radiación (Wu et al, 2026), pero presentan resultados para un tanque de GNL, con un modelo simplificado para el fluido.
* **CryoEvap se desarrolló y validó con GNL y nitrógeno:** Los estudios vistos sobre CryoEvap trabajan con gases distintos al LH2, por lo que hay que considerar efectos como los cambios de propiedades ante la variación de temperatura

### Modificaciones
El proyecto se elaboró en base a los modelos de Huerta & Vesovic (2019a,b, 2021, 2024 y 2025) y Yu et al. (2026). Tomando como base el estudio de tanques en CryoEvap, y aplicando correcciones tras cada caso base. El proyecto considera 4 Casos bases y un Caso Final, los objetivos y modificaciones de cada caso con respecto a lo realizado en las referencia se muestran a continuación:
* **Caso 0 (modelo de equilibrio):** a diferencia de los estudios vistos, el proyecto trabaja con LH2, por lo que se implementó un primer lugar un entorno de trabajo en base a para-hidrógeno utilizando CoolProp. 
* **Caso 1 (modelo de no equilibrio):** presenta la primera aproximación a los trabajos referenciados, donde se tuvo que modificar la base de código de CryoEvap para trabajar con propiedades locales en vez de promedio para los parámetros de denisdad, conductividad y calor específico, dado a que estas presentan grandes variaciones con la temperatura en para-hidrógeno. De manera adicional, dado al uso de parametros localess e tuvo que cambiar el método de integración numérica, pasando de RK45 el cual resultaba altamente costoso en tiempo para este caso a una integración por BDG.
* **Caso 2 (modelo con techo tipo Robin):** La formulación original de CryoEvap no considera un modelo para el techo del tanque, por lo que se estaría ignorando la zona de mayor actividad solar, ante esto se implementó un modelo de techo tipo Robin que permite la entrada de calor al tanque.
* **Caso 3 (modelo con temperatura no constante):** Este caso incluye una entrada para los datos obtenidos desde el explorador solar, para en primera instancia permitir obtener un cálculo en base a la temperatura de la zona bajo distintas condiciones. Esta modificación permitirá a futuro obtener de manera directa los datos solares.
* **Caso 4 (modelo final):** Este caso incluye los efectos solares considerando como base el modelo de Wu et al. (2026), y Aasen et al. (2025), realizando una comparación entre dos zonas de la región de Antofagasta, una estación costera (Puerto Angamos) y una interior (Crucero 2).


![Resumen de resultados del modelo final](figs/Comparación_C4.png)

*Figura 1. Comparación del efecto del sol con otras fuentes de variación del BOG en el mismo modelo (escala logarítmica fuera de ±5 %).*

## Resultados principales
La radiación solar presenta un efecto real, pero de menor orden. Considerando una aislación lineal, el BOG medio diario cambia entre −0,7 % (pintura blanca) y +1,4 % (pintura oscura), lo que equivale a desplazar la temperatura del aire entre −1,9 y +3,7 °C. Con una aislación no lineal (perlita) el efecto llega a +4,2 % (Figura 1). Este resultado es de la misma magnitud que variaciones como las dadas por la diferencia estacional de temperatura (3,5%) y la oscilación diaria sin sol (3-4%). Efectos como la partición de calor que va hacia la pared seca o la calidad del aislación tienen ordenes dos veces mayores en los efectos sobre el BOG. Del análisis de ambas estaciones, se puede concluir que el interior del desierto de Atacama no es más desfavorable que su costa, esto dado al efecto de un cielo más seco y frío que compensa la mayor irradiancia.


## Referencias

Aasen, A., Blakseth, S.S., Massing, A., Nekså, P., Gjennestad, M.Aa. (2025). Thermal performance estimation for cryogenic storage tanks: Application to liquid hydrogen. International Journal of Hydrogen Energy, 144, 42–54.

ACCIONA. (s.f.). Hidrógeno verde. Recuperado el 9 de diciembre de 2026, de https://www.acciona.com/es/soluciones/energia/areas-actividad/hidrogeno-verde

CORFO, Gobierno de Chile (2026). La relevancia de impulsar la industria del hidrógeno verde y sus derivados en chile

Huerta, F., Vesovic, V. (2019). A realistic vapour phase heat transfer model for the weathering of LNG stored in large tanks. Energy, 174, 280–291.

Huerta, F., Vesovic, V. (2019). Analytical solutions for the isobaric evaporation of pure cryogens in storage tanks. International Journal of Heat and Mass Transfer, 143, 118536.

Huerta, F., Vesovic, V. (2021). CFD modelling of the isobaric evaporation of cryogenic liquids in storage tanks. International Journal of Heat and Mass Transfer, 176, 121419.

Huerta, F., Vesovic, V. (2024). CFD modelling of the non-isobaric evaporation of cryogenic liquids in storage tanks. Applied Energy, 356, 122420.

Huerta, F., Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. SoftwareX, 30, 102099.

López, F. (2026, 17 de noviembre). Por "económicamente inviable": El mayor proyecto de hidrógeno verde en Chile se quedó solo en el papel. BioBioChile. https://www.biobiochile.cl/noticias/economia/negocios-y-empresas/2026/11/17/por-economicamente-inviable-el-mayor-proyecto-de-hidrogeno-verde-en-chile-se-quedo-solo-en-el-papel.shtml

Ministerio de Energía, Gobierno de Chile (2020). Estrategia Nacional de Hidrógeno Verde. Chile,cfuente energética para un planeta cero emisiones.

Oyarzún, P. (2026, 8 de diciembre). Hidrógeno verde en vez de diésel: El piloto que busca un respaldo sin combustibles fósiles para los data centers. El Desconcierto. https://eldesconcierto.cl/hoja-ruta/hidrogeno-verde-vez-diesel-el-piloto-que-busca-un-respaldo-combustibles-fosiles-los-data-centers-n5464733

Wu, X., Tang, H., Chen, Q., Guo, C., Fan, F., Kong, D., Ding, R., Zhao, D. (2026). Performance evaluation of radiative cooling for reducing the evaporation rate of LNG tank. International Communications in Heat and Mass Transfer, 170, 110030.

Yu, M.H., Tapia, I., Huerta, F., Vesovic, V. (2026). The effect of varying ambient temperature on the boil-off gas rates during the isobaric storage of liquid ammonia. Journal of Energy Storage, 170, 122706.


## Declaración de uso de IA
Se hizo uso de Claude Opus 5.5 (Anthropic) para el desarrollo del proyecto individual. Esto se trabajó por medio de la sección de proyectos utilizando de base una carpeta para este, donde se tenía la bibliografía y documentos de código generados.

El presente proyecto considero uso de IA en el código para:
* **Escribir, depurar y modificar el código**

Ademas de usos adicionales con respecto a:
* **Mejoras del modelo matemático:** en la fase inicial del proyecto se solicitó una revisión del modelo matemático que se llevaba de momento, con el siguiente Prompt: "En consideración de la modelación isobárica de un tanque de almacenamiento de LH2 en modo isobárico, quiero que me indiques en base a la literatura adjunta y el modelo dado, si este último resulta adecuado, de manera adicional, quiero que me indiques cuales oportunidades de mejora se tienen presentes". Tras esto, hasta el momento de desarrollar el modelo final se mantuvieron las recomendaciones dadas por la IA de utilizar propiedades locales para el para-hidrógeno (utilizado en C2), y utilizar una aproximación lineal para obtener la aislación con respecto al BOG. En este caso, la primera recomendación fue de gran utilidad dado a que ayudó a comprender de mejor manera cual era la implicancia de trabajar con hidrógeno y como esto afecta al desarrollo con respecto a modelos con otros gases, mientras que la forma de simplificación lineal permitió poder avanzar con el modelo a pesar de no tener datos para la aislación específica de los distintos materiales que pueden conformar un tanque.

* **Generación de documentos de resumen de los estudios referenciados:** dado a que se trabajó con una gran cantidad de estudios, se le pidió a la IA que genere un resumen de estos, indicando el aporte individual en los casos bases y el modelo final. El prompt utilizado fue el siguiente "En base a los archivos de bibliografía disponibles en la carpeta del proyecto, quiero que me generes un documento de estudio para este, indicando la utilidad de cada estudio y cómo estospueden aplicarse para el desarrollo de casos bases y el modelo final del proyecto". Esto resultó de particular utilidad para la preparación de las charlas relampagos, donde había que tener una buena claridad de todo lo visto.

En lo general, y a modo de reflección, el uso de IA en este proyecto fue necesario para poder llegar a los resultados obtenidos, considerando que esta fue la principal responsable del desarrollo del código, donde luego se realizó un análisis crítico sobre su desarrollo y resultados, concluyendo que el modelo resultaba adecuado dentro de los resultados que eran esperables. Este caso es una muestra de como se puede optimizar el trabajo individual con IA para poder tomar una extensión más allá de las habilidades individuales (como en este caso están dadas por el conocimiento con respecto al almacenamiento de hidrógeno en el curso) junto a aspectos que de momento se encuentran fuera del alcance personal (como lo es el desarrollo de un código complejo con base en CryoEvap).