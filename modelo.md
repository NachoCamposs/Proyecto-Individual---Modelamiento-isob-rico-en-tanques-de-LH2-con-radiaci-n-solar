# Modelo - Modelamiento isobárico en tanques de LH2 con radiación solar

Este documento describe el modelo físico y matemático implementado en los casos bases y final del proyecto (C0-C4) sobre CryoEvap 1.2.0. [1]. El modelo predice, en función del tiempo, tasa de evaporación $\dot B_L$, tasa de boil-off $\dot B$, temperatura del BOG $T_{BOG}$ y el perfil de temperatura del vapor de un tanque de para-hidrógeno líquido (LH2) isobárico. Se consideró ua operación en el norte de Chile, utilzando los datos solares de la zona de Mejillones y Maria Helena, los efectos solares se obtienen de la comparación del modelo con radiación (C4) y uno forzado solo con la temperatura del aire (C3).

---

## Descripción del modelo físico

### Sistema

El sistema es un tanque cilíndrico vertical de 8 m³ ($d_i$ = 1,604 m, $d_o$ = 1,630 m, $l$ = 3,96 m), el mismo tanque de referencia de [2] y [3], que contiene para-hidrógeno a $P$ = 1,2 bar. El tanque ventea de forma continua el gas evaporado (BOG), por lo que la presión se mantiene constante. Se distinguen cuatro subsistemas:

El sistema es un tanque cilíndrico vertical de 8 m³ ($d_i$ = 1,604 m, $d_o$ = 1,630 m, $l$ = 3,96 m), que se tomó en base a los modelos iniciales de [2] y [3] tomados de referencia. Se utilizó para-hidrógeno a $P$ = 1,2 bar, y ell tanque ventea de forma continua el gas evaporado (BOG), manteniendo la presión constante. 

En el modelo se distinguen cuatro subsistemas:

| Subsistema | Descripción | Variables de estado |
|:--|:--|:--|
| Líquido | Para-$H_2$ saturado, homogéneo | $V_L(t)$ |
| Vapor | Para-$H_2$ sobrecalentado, con perfil de temperatura vertical | $T_V(z,t)$, $V_V(t)$ |
| Envolvente | Carcasa externa de acero considerando tres zonas (techo $r$, pared $w$ y fondo $b$),  y  una separación por aislación del contenido del interior del tanque | $T_{s,r}(t)$, $T_{s,w}(t)$, $T_{s,b}(t)$ |
| Ambiente | Aire, viento, radiación solar, cielo y suelo  | Forzamiento externo |

Propiedades de saturación a 1,2 bar (CoolProp, "ParaHydrogen" [4]): $T_L$ = 20,86 K, $\rho_L$ = 70,15 kg/m³, $\rho_{V,sat}$ = 1,56 kg/m³ y $\Delta h_{LV}$ = 443,2 kJ/kg.

### Fenómenos considerados

**Transferencia de calor por la envolvente.** Dado a que el tanque presenta dos fases distintas se consideraron cuatro vías de transferencia: la pared mojada ($\dot Q_{in,wL}$), la pared seca ($\dot Q_{in,wV}$), el techo ($\dot Q_{in,r}$) y el fondo ($\dot Q_{bot}$).

**Evaporación en la interfase.** Todo el calor que llega al líquido saturado se usa en evaporar. Como el líquido está a $T_{sat}(P)$ y $P$ es constante, no hay acumulación de calor sensible en el líquido: el flujo de evaporación $\dot B_L$ es el calor total que recibe el líquido dividido por $\Delta h_{LV}$.

**Sobrecalentamiento y perfil del vapor.** El vapor recibe calor por la pared seca y el techo mientras asciende desde la interfase hasta la zona de ventilación. Se forma un perfil vertical de temperatura, con una zona fría abajo ($T_L$) y caliente en el techo ($T_{BOG}$). Además, Una fracción del calor del vapor vuelve al líquido por conducción en la interfase ($\dot Q_{VL}$).

**Partición del calor en la pared seca.** Parte del calor que entra por la pared seca no calienta el vapor, sino que se conduce por el metal del recipiente hasta la interfase y evapora líquido de forma directa ($\dot Q_{w,int}$). Esta fracción, $\eta_w$, fue cuantificada con CFD en [5]; el caso base usa un coeficiente $\eta_w$ = 0,8.

**Balance de la envolvente expuesta.** Cada carcasa externa intercambia calor por cuatro vías:
* convección con el aire ($T_{air}$, viento $v$);
* absorción de radiación solar ($G_r$ en el techo, $G_w$ en la pared);
* intercambio infrarrojo con el cielo ($T_{cielo}$)
* Ingreso de calor hacia el tanque a través de la aislación.


### Supuestos
En lo que respecta al modelo, cabe destacar que las influencias principales son las del modelo isobárico para criógenos de Huerta & Vesovic [6][2][3][5] y [1].

| N° | Supuesto | Justificación | Ref. |
|:--|:--|:--|:--|
| H1 | **Operación isobárica**, la presión se mantiene constante por la salida continua del BOG | Modelo estandar para un tanque con venteo o con recuperación de BOG; la presión de vapor fija la $T_L$ | Basado en los modelos isobáricos de Huerta & Vesovic [2], [3], [1] |
| H2 | **Para-hidrógeno puro**, sin conversión orto–para | El LH₂ se entrega catalizado al equilibrio a 20 K (99,8 % para); la conversión no catalizada es lenta frente al tiempo de residencia del vapor | proporción de 100% para-hidrógeno según los modelos de LH2 [7], [8] |
| H3 | **Líquido homogéneo y saturado**, $T_L = T_{sat}(P)$, propiedades constantes | La mezcla en el líquido evita su estratificación | [2], [6] |
| H4 | **Interfase plana en equilibrio térmico**, $T_V(0,t) = T_L$ | Resistencia de interfase despreciable frente a la del vapor | [2], [6] |
| H5 | **Vapor unidimensional** en la vertical, con flujo pistón | El CFD muestra un vapor radialmente homogéneo y estratificado de forma estable | [3], [6] |
| H6 | **Calor de pared al vapor como fuente volumétrica** distribuida en la altura | La capa límite de pared es delgada frente al diámetro | [6] |
| H7 | Una fracción **$\eta_w$ del calor de la pared seca va directo a la interfase** | Conducción por la pared metálica, cuantificada con CFD | [5], [1] |
| H8 | **Efectos térmicos solo en la carcasa externa**, el recipiente interno y la aislación son cuasi-estacionarios | La aislación es la resistencia dominante |  Propuesta propia |
| H9 | **Aislación con flujo cuasi-estacionario**, lineal ($U$) en el caso base | Estructura sólido + radiación de una perlita al vacío | [2], [9] |
| H10 | **Envolvente en tres zonas** (techo, pared y fondo) | Simplificación para enfocar el estudio en el efecto solar medio | Basado en el modelo con radiación [10] |
| H11 | **Suelo a la temperatura del aire**, el fondo no recibe irradiancia solar | El fondo está a la sombra del propio tanque | Propuesta propia |
| H12 | **Cielo despejado** para la temperatura del cielo | Fórmula empírica validada para cielo despejado | [11] |


---

## Esquema físico

![Esquema físico del sistema](figs/esquema_fisico.png)

*Figura 1. Diagrama de un tanque isobárico de almacenamiento de LH2 (Elaboración propia).*

El esquema físico muestra los flujos principales considerados en las ecuaciones del modelo, este fue realizado en draw.io y tomó como base el diagrama en [6], donde las flechas de calor del esquema ($\dot Q_{in,\cdot}$, $\dot Q_{bot}$) son los flujos que atraviesan la aislación, y del lado externo de la aislación, cada zona tiene una carcasa con temperatura $T_{s,j}$ ($j$ = $r$, $w$, $b$), que es la que recibe directamente el sol, el aire y el cielo.

| Tipo | Símbolo  | Significado |
|:--|:--|:--|
| Masa | $\dot B_L$ | Flujo evaporado en la interfase |
| Masa | $\dot B$ (con $T_{BOG}$) | Flujo de BOG que sale por el venteo, a la temperatura del techo |
| Masa / momentum | $T_V(z,t)$, $V_V(t)$ | Vapor 1-D que asciende como flujo pistón con velocidad $\bar v_z$ |
| Energía | $\dot Q_{in,wL}$ | Calor por la pared mojada, hacia el líquido |
| Energía | $\dot Q_{bot}$ | Calor por el fondo, hacia el líquido |
| Energía | $\dot Q_{in,wV}$ | Calor por la pared seca, hacia el vapor |
| Energía | $\dot Q_{w,int}$ | Fracción $\eta_w$ de $\dot Q_{in,wV}$ conducida por la pared hasta la interfase |
| Energía | $\dot Q_{in,r}$ | Calor por el techo, hacia el vapor |
| Energía | $\dot Q_{VL}$ | Calor conducido del vapor al líquido |
| Forzamiento | $G_r$, $G_w$ | Irradiancia solar sobre el techo y la pared |
| Forzamiento | $T_{cielo}$ | Temperatura radiativa del cielo (pérdida infrarroja) |
| Forzamiento | $T_{air}$, viento | Convección exterior |


---

## Descripción del modelo matemático

Las ecuaciones se agrupan por las relaciones de conservación de masa y energía (líquido, vapor, salidas y envolvente), relaciones constitutivas (flujos de calor, aislamiento y forzamiento) y condiciones de borde e iniciales. En conjunto a las ecuaciones se presentan las secciones del código que cubren cada una.

El modelo matemático para el subsistema líquido, vapor y balances globales (tasa de BOG y límite de equilibrio) se basó en los modelos de Huerta & Vesovic [6][2][3][5] y [1] y Yu. et al [12], los cuales dan un buen marco para el desarrollo de los casos bases evaluados (Casos 0,1,2 y 3), los cuales sirven como base comparativa para evaluar el caso sin efectos de radiación solar.

### Líquido: conservación de masa y energía

Para un líquido saturado a presión constante, los balances de masa y energía se combinan en una sola EDO:

$$
\frac{dV_L}{dt} = -\frac{\dot Q_{L,tot}}{\rho_L\,\Delta h_{LV}},\qquad \dot B_L = -\rho_L\,\frac{dV_L}{dt} = \frac{\dot Q_{L,tot}}{\Delta h_{LV}}
\tag{1}
$$

donde $\dot Q_{L,tot}$ es todo el calor que llega al líquido:

$$
\dot Q_{L,tot} = \dot Q_{in,wL} + \dot Q_{bot} + \dot Q_{w,int} + \dot Q_{VL}
\tag{2}
$$

Como $P$ es constante, $\rho_L$ y $h_L$ no cambian, y el término de acumulación de energía del líquido se anula.
**Código:** `TankLH2.sys_liq_volume` 

### Flujos de calor hacia el fluido

Flujos de calor por la pared mojada, fondo y pared seca:

$$
\dot Q_{in,wL} = U_w A_{wL}\,(T_{s,w} - T_L),\qquad \dot Q_{bot} = U_b A_T\,(T_{s,b} - T_L),\qquad \dot Q_{in,wV} = U_w A_{wV}\,(T_{s,w} - \bar T_V)
\tag{3}
$$

De manera adicional se considera un efecto adicional de transferencia de calor, el cual ingresa por la pared seca y se transfiere hacia la parte líquida.

$$
\dot Q_{w,int} = \eta_w\,\dot Q_{in,wV},\qquad \dot Q_{VL} = A_T\,k_V(T_L)\left.\frac{\partial T_V}{\partial z}\right|_{z=0}
\tag{4}
$$

Además, se tiene la transferencia de calor del vapor al líquido $\dot Q_{VL}$, la cual se evalúa con la conductividad en la interfase, $k_V(T_L)$, y no con la media del vapor. Esta es una de las correcciones a CryoEvap 1.2.0 necesarias para $LH_2$.
**Código:** `TankCorregido.Q_VL`.

### Vapor: conservación de energía

La temperatura del vapor cumple una ecuación de advección–difusión en la zona seca del tanque ($0 < z < l_V(t)$):

$$
\frac{\partial T_V}{\partial t} = \bar\alpha_V\,\frac{\partial^2 T_V}{\partial z^2} - \left(\bar v_z - v_{int}\right)\frac{\partial T_V}{\partial z} + \frac{\bar\alpha_V}{\bar k_V}\,\dot S_{wall}
\tag{5}
$$

Esta ecuación describe como el vapor evaporado sube (advección), conduce calor hacia la interfase (difusión) y se calienta con la pared seca (fuente volumétrica)

$$
\dot S_{wall}(z,t) = \frac{4\,d_o}{d_i^2}\,(1-\eta_w)\,U_w\,\big(T_{s,w}(t) - T_V(z,t)\big)
\tag{6}
$$

La Fuente volumétrica de pared $S_{wall}(z,t)$ describe el flujo por unidad de área en la pared seca externa a una fuente por unidad de volumen de vapor.
En esta ecuación se realizó un remplazo con respecto a lo que se tiene en [5], a modo de poder considerar la temperatura de la carcasa en vez de la ambiente para poder a posterior considerar los efectos solares.

Las propiedades del vapor dependen fuertemente de la temperatura, en especial para el $LH_2$, donde entre 20 y 300 K, $\rho_V$ cae unas 16 veces y $k_V$ sube unas 10 veces.
Ante esto, se utilizó una recomendación de la IA para realizar una evaluación con propiedades locales en vez de las promedio. En la Ec. (5) se usan sus promedios sobre el perfil, $\bar\psi = \frac{1}{l_V}\int_0^{l_V}\psi(T_V)\,dz$ para $\psi \in \lbrace\rho_V, k_V, c_{p,V}\rbrace$, con $\bar\alpha_V = \bar k_V/(\bar\rho_V\,\bar c_{p,V})$, evaluadas con CoolProp [4].
**Código:** `Tank.sys_temperature` (CryoEvap) con las correcciones de `TankCorregido`.

### Vapor: velocidad advectiva media y en la interfase

La velocidad media con la que el calor evaporado asciende se obtiene desde la conservación de masa

$$
\bar v_z = \frac{4\,\dot B_L}{\pi d_i^2\,\bar\rho_V},\qquad v_{int} = \bar v_z\,\frac{\bar\rho_V}{\rho_L}
\tag{7}
$$

se introduce una velocidad para la variación de la interfase dado a que se usa la densidad media del vapor, $\bar\rho_V$.
CryoEvap 1.2.0 usa $\rho_{V,sat}$, que en $LH_2$ puede ser unas tres veces mayor que $\bar\rho_V$. Eso subestima la advección, sobrecalienta el vapor y hace que el modelo no conserve la energía con llenados bajos.
**Código:** `TankCorregido.v_z`.

### Salidas: BOG y temperatura del BOG

Se define el BOG como una salida de vapor equivalente a lo que fue evaporado de líquido menos la masa que se acumula en el vapor ($M_V = \bar\rho_V V_V$), y sale a la temperatura del techo (en $z=l_V$)

$$
\dot B = \dot B_L - \frac{d\left(\bar\rho_V\,V_V\right)}{dt},\qquad V_V = V_T - V_L,\qquad T_{BOG}(t) = T_V\big(l_V(t),\,t\big)
\tag{8}
$$

**Código:** `TankCorregido._reconstruct` y `TankLH2._reconstruct`.

### Condiciones de borde e iniciales

**Interfase** Equilibrio térmico (H4):

$$
T_V(0,t) = T_L
\tag{9}
$$

**Techo (Condición de Robin):** el flujo conducido por el vapor en el techo es igual al que atraviesa la aislación del techo, referido al área interna:

$$
k_V(T_{BOG})\left.\frac{\partial T_V}{\partial z}\right|_{z=l_V} = \left(\frac{d_o}{d_i}\right)^2 U_r\,\big(T_{s,r} - T_{BOG}\big)
\tag{10}
$$

$$
\dot Q_{in,r} = U_r\,A_r\,\big(T_{s,r} - T_{BOG}\big),\qquad A_r = \frac{\pi d_o^2}{4}
\tag{11}
$$

La Ec. (10) se impone en forma algebraica, con $k_V$ evaluada en el techo.

CryoEvap 1.2.0 no divide por $k_V$, omite el factor $(d_o/d_i)^2$ e impone la derivada temporal de la condición, por lo que con esa forma no entra calor por el techo. Ante esto se implementó un codigo para el techo por Robin.
**Código:** `TankLH2.T_techo`.

**Condiciones iniciales:**

$$
V_L(0) = LF_0V_T \ ,donde \ LF_0 = 0,97 \ o  \ 0,50
$$
$$
T_V(z,0) = T_L \ (vapor \ recién \ formado) \ ; \ T_{s,j}(0) = T_{air}(0).
$$

### Envolvente: conservación de energía en la carcasa

Cada zona $j \in \lbrace r, w, b\rbrace$ del tanque tiene una carcasa externa con capacidad térmica por unidad de área $(\rho c\delta)_s$ = 2,3·10⁴ J/(m²·K). La carcasa de acero se calienta con la radiación solar absorbida, y se enfría por convección con el aire, radiación con el entorno y el flujo que atraviesa la aislación. Esta sección se trabajó en base al estudio de Wu et al [10] y la Clase 3 del curso [13].

$$
(\rho c\delta)_s\,\frac{dT_{s,j}}{dt} = \underbrace{h_o\left(T_{air} - T_{s,j}\right)}_{\text{convección}} + \underbrace{\alpha_s\,G_j}_{\text{solar}} + \underbrace{\varepsilon\,\sigma\left(T_{rad,j}^4 - T_{s,j}^4\right)}_{\text{infrarrojo}} - \underbrace{\dot q''_{in,j}}_{\text{hacia el tanque}}
\tag{12}
$$

Esta ecuación permite incorporar los efectos solares de manera efectiva en el modelo al incluir en los efectos de variación de temperatura los factores de convección (primer término), solares (segundo término) y de radiación infrarroja (tercer término) junto al flujo por unidad de área $\dot q''_{in,j}$ que atraviesa la aislación de cada zona.

En lo que respecta al analisis comparativo posterior, al utilizar $\varepsilon$ = 0,9. Con $\alpha_s = \varepsilon = 0$ se recupera el caso C3, el cual solo incorpora los efectos con la temperatura del aire.
 **Código:** `TankEnvolvente.sys_isobaric` y `TankSolar.ganancia_externa`.

**Convección exterior.** Se usa la correlación empírica de Wu et al. [10]:

$$
h_o = 8{,}3 + 2{,}5\,v\quad\left[\mathrm{W\,m^{-2}\,K^{-1}}\right]
\tag{13}
$$

**Código:** `h_o_W26`.

### Forzamiento externo

**Irradiancia por zona:** A partir de la irradiancia global (GHI), directa normal (DNI) y difusa (DHI) obtenidas desde el explorador solar, se utilizó un modelo de irradiancia en base a lo visto en la Clase 3 [13], y cómo esto fue empleado por Wu et al. [10]

$$
G_r = \mathrm{GHI},\qquad G_w = \frac{\mathrm{DNI}\,\cos h}{\pi} + \frac{\mathrm{DHI}}{2} + \rho_g\,\frac{\mathrm{GHI}}{2},\qquad G_b = 0
\tag{14}
$$

* **Techo:** (horizontal) recibe la irradiancia global.
* **Pared:** el término directo considera el factor $\cos h/\pi$ que es la sombra que proyecta el cilindro ($d\,l\cos h$) repartida sobre su área lateral ($\pi d\,l$). Por otra parte, los terminos difusos y reflejados, se obtienen por medio cielo y medio suelo, con $\rho_g$ = 0,25.

**Código:** `geometria_solar` y `forzamiento_solar`.

**Temperatura del cielo:** Con la emisividad de cielo despejado de Berdahl y Martin [11]:

$$
T_{cielo} = \varepsilon_{cielo}^{1/4}\,T_{air},\qquad \varepsilon_{cielo} = 0{,}711 + 0{,}56\,\frac{T_{dp}}{100} + 0{,}73\left(\frac{T_{dp}}{100}\right)^2
\tag{15}
$$

donde $T_{dp}$ es el punto de rocío en °C.

Cada zona intercambia radiación infrarroja con lo que ve, en este caso el techo solo ve el cielo, la pared mitad cielo y mitad suelo, y el fondo solo el suelo.

$$
T_{rad,r}^4 = T_{cielo}^4,\qquad T_{rad,w}^4 = \tfrac{1}{2}\left(T_{cielo}^4 + T_{air}^4\right),\qquad T_{rad,b}^4 = T_{air}^4
\tag{16}
$$

**Código:** `t_cielo_berdahl_martin`.

### Aislación

**Caso base (lineal):** Para el caso base, sin tener datos específicos sobre el material aislante, se consideró una aislación lineal con $U_r = U_w = U_b = U$, constante. El valor de $U$ se calibra para que el tanque tenga un BOR de referencia de 1 %/día en equilibrio con aire a 288,15 K y $LF$ = 0,97. Obteniendo su resultado a partir de la ecuación original de ingreso de calor en la pared y la definición de BOR de referencia de Aasen et al.[9]:

$$
U = \frac{\dot B_{ref}\,\Delta h_{LV}}{\left(1 - \rho_{V,sat}/\rho_L\right)\,A_{tot}\,\left(T_{ref} - T_L\right)},\qquad \dot B_{ref} = \frac{\mathrm{BOR}_{ref}}{100}\,\frac{\rho_L\,V_T\,LF}{86\,400\ \mathrm{s}}
\tag{17}
$$

con $A_{tot} = \pi d_o l + A_T + A_r$. Resulta $U$ = 0,00438 W/(m²·K). 

**Código:** `calibrar_U`.

**Sensibilidad (caso no lineal):** En una perlita al vacío el calor cruza por conducción sólida y por radiación entre partículas, que crece con $T^3$. En base a [9], se usa $k(T) = a\,(1 + r\,T^3)$, y se describe el factor no lineal como un coeficiente lineal que depende de la temperatura de la carcasa de cada zona, utilizando las relaciones en función de $U_j$

$$
U_j(t) = U\,\frac{F\big(T_{s,j}(t)\big)}{F(T_{ref})},\qquad F(T) = 1 + \frac{r\left(T^4 - T_L^4\right)}{4\,(T - T_L)}
\tag{18}
$$

El parámetro $r$ = 2,56·10⁻⁷ K⁻³ se ajustó para que la sensibilidad del flujo a la temperatura de la cara caliente sea 1 %/K a 293 K, el valor reportado en [9] para perlita al vacío.

**Código:** `factor_no_lineal` y `TankSolar._actualizar_U`.


---

## Resumen del sistema de ecuaciones

| Ecuación | Tipo | Incógnita | Resolución numérica |
|:--|:--|:--|:--|
| (1)–(4) | EDO | $V_L(t)$ | BDF |
| (5)–(7), (9)–(10) | EDP parabólica con frontera móvil | $T_V(z,t)$ | Método de líneas: $\xi = z/l_V$, 100 nodos, diferencias finitas; Ec. (10) algebraica |
| (12)–(18) | 3 EDO | $T_{s,r}$, $T_{s,w}$, $T_{s,b}$ | BDF |
| (8) | Algebraica | $\dot B$, $T_{BOG}$ | Post-proceso |

El sistema completo es rígido, con un llenado del 97 % el vapor ocupa solo 12 cm y su escala difusiva está en un rango de fracciones de segundo, mientras que el problema evoluciona en escala de horas, ante esto, se utilizó una integración por método implícito BDF (`solve_ivp`, tolerancias 10⁻⁶) en lugar del RK45 explícito de CryoEvap.

## Nomenclatura

| Símbolo | Descripción | Unidad |
|:--|:--|:--|
| $A_T$, $A_r$ | Área transversal interna y área del techo | m² |
| $A_{wL}$, $A_{wV}$ | Área de pared mojada y seca | m² |
| $\dot B_L$, $\dot B$ | Tasa de evaporación y de boil-off | kg/s |
| $c_{p,V}$, $k_V$, $\rho_V$, $\alpha_V$ | Calor específico, conductividad, densidad y difusividad del vapor | SI |
| $d_i$, $d_o$, $l$ | Diámetro interno, externo y altura interna | m |
| $G_r$, $G_w$ | Irradiancia sobre el techo y la pared | W/m² |
| $h_o$ | Coeficiente de convección exterior | W/(m²·K) |
| $LF$ | Llenado, $V_L/V_T$ | – |
| $\dot Q_{in,wL}$, $\dot Q_{in,wV}$, $\dot Q_{in,r}$, $\dot Q_{bot}$ | Calor por pared mojada, pared seca, techo y fondo | W |
| $\dot Q_{w,int}$, $\dot Q_{VL}$ | Calor de pared seca a la interfase; calor vapor → líquido | W |
| $\dot q''_{in,j}$ | Flujo a través de la aislación de la zona $j$ | W/m² |
| $T_L$, $T_V$, $T_{BOG}$ | Temperatura del líquido, del vapor y del BOG | K |
| $T_{s,j}$ | Temperatura de la carcasa de la zona $j$ ($r$, $w$, $b$) | K |
| $T_{air}$, $T_{cielo}$, $T_{dp}$ | Temperatura del aire, del cielo y punto de rocío | K, °C |
| $U$, $U_j$ | Coeficiente global de la aislación | W/(m²·K) |
| $v$ | Velocidad del viento | m/s |
| $\bar v_z$, $v_{int}$ | Velocidad del vapor y de la interfase | m/s |
| $V_L$, $V_V$, $V_T$ | Volumen de líquido, de vapor y del tanque | m³ |
| $\alpha_s$, $\varepsilon$ | Absortividad solar y emisividad infrarroja de la carcasa | – |
| $\Delta h_{LV}$ | Calor latente de vaporización | J/kg |
| $\eta_w$ | Fracción del calor de pared seca que va a la interfase | – |
| $\rho_g$ | Albedo del suelo | – |
| $(\rho c\delta)_s$ | Capacidad térmica de la carcasa por unidad de área | J/(m²·K) |

---

## Referencias

[1] Huerta, F., Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX*, 30, 102099.

[2] Huerta, F., Vesovic, V. (2019). Analytical solutions for the isobaric evaporation of pure cryogens in storage tanks. *International Journal of Heat and Mass Transfer*, 143, 118536.

[3] Huerta, F., Vesovic, V. (2021). CFD modelling of the isobaric evaporation of cryogenic liquids in storage tanks. *International Journal of Heat and Mass Transfer*, 176, 121419.

[4] Bell, I.H., Wronski, J., Quoilin, S., Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. *Industrial & Engineering Chemistry Research*, 53(6), 2498–2508.

[5] Huerta, F., Vesovic, V. (2024). CFD modelling of the non-isobaric evaporation of cryogenic liquids in storage tanks. *Applied Energy*, 356, 122420.

[6] Huerta, F., Vesovic, V. (2019). A realistic vapour phase heat transfer model for the weathering of LNG stored in large tanks. *Energy*, 174, 280–291.

[7] Al Ghafri, S.Z.S., Swanger, A., Jusko, V., Siahvashi, A., Perez, F., Johns, M.L., May, E.F. (2022). Modelling of liquid hydrogen boil-off. *Energies*, 15(3), 1149.

[8] Petitpas, G. (2018). Simulation of boil-off losses during transfer at a LH2 based hydrogen refueling station. *International Journal of Hydrogen Energy*, 43, 21451–21463.

[9] Aasen, A., Blakseth, S.S., Massing, A., Nekså, P., Gjennestad, M.Aa. (2025). Thermal performance estimation for cryogenic storage tanks: Application to liquid hydrogen. *International Journal of Hydrogen Energy*, 144, 42–54.

[10] Wu, X., Tang, H., Chen, Q., Guo, C., Fan, F., Kong, D., Ding, R., Zhao, D. (2026). Performance evaluation of radiative cooling for reducing the evaporation rate of LNG tank. *International Communications in Heat and Mass Transfer*, 170, 110030.

[11] Berdahl, P., Martin, M. (1984). Emissivity of clear skies. *Solar Energy*, 32(5), 663–664.

[12] Yu, M.H., Tapia, I., Huerta, F., Vesovic, V. (2026). The effect of varying ambient temperature on the boil-off gas rates during the isobaric storage of liquid ammonia. Journal of Energy Storage, 170, 122706.

[13] Huerta Pérez, F., Ormazábal Latorre, S. (2026). Clase 3: Fundamentos de energía solar. IIQ3843, Pontificia Universidad Católica de Chile.

