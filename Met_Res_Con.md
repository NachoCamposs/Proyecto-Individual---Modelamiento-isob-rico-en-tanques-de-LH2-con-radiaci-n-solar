# IIQ3843 – Procesamiento de hidrógeno para energías sostenibles.

# Proyecto Individual - Modelamiento isobárico en tanques de LH2 con radiación solar
## Ignacio Campos Silva



## Metodos numéricos
En lo general la explicación completa del desarrollo numérico se encuentra en el archivo de modelo.md, sin embargo cabe destacar algunos aspectos de la metodología. 

Todo el código fue formulado desde 0 utilzando IA generativa (Claude Opus 5.5) para la formulación de los casos bases y final, tomando como base de trabajo la librería de CryoEvap 1.2.0 y los resultados obtenidos en los estudios de Huerta & Vesovic y Yu. La principal diferencia con respecto a los métodos empleados son el cambio del integrador numérico tipo Runge-Kuta que utiliza la base de CryoEvap, la cual resulta muy lenta con los cambios propuestos en la implementación de propiedades locales del hidrógeno en vez de las promedio, por lo cual se implementó un integrador numérico tipo BDF, el cual fue probado en el Caso base 1 obteniendo resultados análogos con respecto a RK45.

## Análisis e Interpretación de Resultados

### Linea base sin efectos sol (C2):
Este caso base presenta un resultado equivalente a lo visto en estudios como los de Huerta & Vesovic (2024), donde ya se tiene una modelación completa del sistema del tanque, incluyendo efectos relevantes como la modelación del techo y la partición del calor por conducción del calor por la pared interna. En este caso, la partición del calor que se traspasa por el interior de la pared seca impone el mayor efecto con respecto al resultado de BOG. Con 𝐿𝐹0 = 50 %, al pasar de 𝜂𝑤 = 0 a 0,97 se lleva el BOG del 45 % al 90 % del valor de equilibrio (Figura 1). Mientras que con 𝜂𝑤 = 0,8 casi todo el calor de la pared seca evapora líquido directamente, y la temperatura del BOG baja de 64 K a 30 K.

![Sensibilidad del BOG en C2](figs/BOG_C2.png)

*Figura 1. Sensibilidad del BOG a las particiones 𝜂𝑤 y 𝜂𝑟 (𝐿𝐹0 = 50 %, 21 días). La línea punteada indica el BOG de equilibrio.*

### Temperatura del aire (C3)
Con los datos del aire y el viento medidos en Puerto Angamo, el BOG dentro del día oscila un 3,4 % en verano y un 4,4 % en invierno. Por otra parte, la temperatura del BOG oscila menos de 0,1 K. Considerando los efectos estacionales, se tiene que entre verano e invierno (diferencia de temperatura media de 9,3 K) el BOG medio cambia +3,5 %, es decir 0,38 %/K.

![Sensibilidad del BOG en C3](figs/BOG_C3.png)

*Figura 2. Respuesta en el día 6 de C3 para cada día tipo y llenado: BOG normalizado por su promedio diario, temperatura del BOG y calor que entra al tanque.*

### Efectos de la radiación solar
El efecto de mayor relevancia que se puede observar por la radiación solar es en la envolvente externa del tanque, donde con una pintura oscura (𝛼𝑠 = 0,9) la carcasa del techo llega al mediodía a una temperatura entre 27–33 °C sobre la del aire. Por otra parte, la temperatura de la pared muestra dos máximos (mañana y tarde) y un mínimo al mediodía. Con pintura blanca (𝛼𝑠 = 0,2) las carcasas quedan a una temperatura ligeramente superior a la del aire durante el día y un tanto por debajo durante la noche.

![Temperatura de carcasas en el modelo final](figs/Carcasa_C4.png)

*Figura 3. Temperatura de las carcasas del techo y de la pared en verano (considerando cubrimiento con pintura blanca y oscura) frente a la temperatura del aire..*

Por otra parte parte, el BOG responde poco a los efectos solares, el calor que entra al tanque cambia solo 0,3–0,5 W sobre un total de unos 27 W, y
el BOG medio diario cambia entre −0,7 % y +1,4 %.

![Comparación del BOG en C4](figs/BOG_C4.png)

*Figura 4. BOG adicional medio diario por el sol (C4/C3 − 1) con aislación lineal y 𝜂𝑤 = 0,8..*


## Conclusiones
Como fue mencionado en el modelo, las principales conclusiones del modelo final son las siguientes:

1. **El sol cambia mucho la temperatura de la envolvente, pero poco el BOG:** Al considerar un tanque con cubrimiento de pintura oscura (αs=0,9) el techo alcanza temperaturas entre 27-33 K sobre las del aire a mediodía, sin emabrgo, el flujo que atraviesa la aislación es de ≈ 1 W/m², y el calor que entra al tanque sube solo 0,3–0,5 W sobre ≈ 27 W.. El BOG medio sube +0,8 a +1,4 % (≈ 0,04–0,07 kg/día), con un máximo horario de ≈ +5–6 % al mediodía. Por otra parte, Con pintura blanca el efecto es nulo o levemente negativo (−0,1 a −0,7 %), por lo que la ganancia solar de día y el enfriamiento radiativo de noche generan un efecto compensativo. El efecto relativo es practicamente el mismo al considerar llenados del 97 % y 50 %.

2. **Puerto Angamos frente a Crucero 2:** Crucero 2 recibe ≈ 10 % más radiación en verano, pero su cielo es cerca de 33 K más frío que el aire (con respecto a la diferencia de 16 K en la costa). El resultado es contraintuitivo, dado a que en verano el sol agrega menos BOG en Crucero 2 (+0,8 %) que en Puerto Angamos (+1,4 %), mientras que en invierno, agrega algo algo más (+1,2 % frente a +1,0 %). En este caso, más radiación no implica mayor BOG, dado a que en el desierto interior el enfriamiento radiativo nocturno compensa buena parte de la ganancia de calor durante el día.

3. **Por dónde entra el efecto solar:** El techo recibe la mayor irradiancia, pero aproximadamente el 80 % del calor adicional entra por la pared, dado a que su área es cerca de 10 veces la del techo. La $T_{BOG}$ responde al techo y casi no cambia (≤ 0,4 K al mediodía con $\eta_w$ = 0,8). Considerando el caso donde no hay traspaso de calor por la pared interna hacia el líquido ($\eta_w$ = 0) el sol se nota algo más en la $T_{BOG}$ (+0,5 K al mediodía), pero el BOG sigue variando de manera poco significativa (< 1 %).

4. **La aislación no lineal amplifica el efecto en ambos sentidos:** En este caso, el análisis de sensibilidad tuvo un efecto del 1 %/K frente a los 0,37 %/K del caso base. Con pintura oscura el sol agrega +2,6 % (Crucero 2) a +4,2 % (Puerto Angamos), con picos horarios de hasta +17 %, mientras que con pintura blanca el efecto es de −0,26 a −1,9 %. La ley no lineal también cambia el BOG sin sol (+3,7 a +5,6 %), porque la temperatura media del sitio difiere de la de calibración.

5. **Relevancia:** El efecto solar sobre el BOG medio es de −1 a +1,5 % con aislación lineal, mientras que en el caso no lineal puede ser de hasta +4 %, presentando la misma magnitud que la diferencia entre verano e invierno por la temperatura del aire (3,5 %) y que la oscilación diaria sin sol (3–4 %). Sin embargo es de un orden menor al  efecto de $\eta_w$ (×2) o a la calidad de la aislación (BOR de 0,3 a 2 %/día).
Para un tanque de LH₂ bien aislado en el norte de Chile, la radiación solar es un efecto de segundo orden sobre el BOG medio, donde dominan la calidad de la aislación y el reparto del calor en la pared. El color del tanque resulta en un aspecto de relevancia en el margen, presentando una de las medidas más simples de mitigación del BOG, donde con pintura blanca o un recubrimiento de enfriamiento radiativo ($\alpha_s$ = 0,05: −0,4 a −1,1 %) el sol pasaría a reducir levemente el BOG.

**Límitaciones del modelo:** Para el desarrollo de este caso se consideró una aislación sin inercia propia, una sola carcasa para toda la pared (no se considera el efecto de la cara más soleada), y la temperatura del suelo se igualó con la del aire $T_{gnd} = T_{air}$, lo cual puede no resultar adecuado en Atacama, donde el suelo puede estar 20–30 K más caliente de día.

### Trabajo futuro
El modelo desarrollado presenta una buena oportunidad para seguir mejorando la modelación de tanques de almacenamiento de criógenos, al incluir efectos que pueden tener impactos relevantes en las condiciones externas del tanque (carcasa) como lo son la radiación solar. A futuro, para poder mejorar este tipo de modelos sería necesario realizar un análisis de la operación no isobárica, donde los riesgos de cambios de presión interna presentan mayores implicancias en seguridad, y por ende se requiere tener un estudio más profundo con respecto a la variación del BOG. De manera adicional, también se presenta otro desafío, con respecto al estudio de materiales de la aislación a modo de poder tener un modelo que represente los efectos de aislación de manera realista para tanques de perlita, vidrio o MLI