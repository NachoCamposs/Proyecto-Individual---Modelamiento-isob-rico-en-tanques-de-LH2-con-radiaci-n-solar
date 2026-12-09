"""
modelo_lh2.py — Modelo del proyecto "Evaporación isobárica de LH2 bajo radiación solar"
==========================================================================================

Clases y funciones compartidas por los notebooks de los casos C2, C3 y C4.
Extienden CryoEvap 1.2.0 SIN modificar `cryoevap/storage_tanks/tank.py`.

Jerarquía de clases
-------------------
Tank (CryoEvap 1.2.0)
 └─ TankC1         Integrador seleccionable (BDF por defecto) y lado derecho como
 │                 función pura del estado.                         [C1, §4]
     └─ TankCorregido  Obs. 1 y 5 de la Sección 10.3 del modelo v2.1:
         │             v_z con rho_V medio (Ec. 13) y Q_VL con k_V(T_L) (Ec. 5). [C1, §7]
         └─ TankLH2    Techo con condición de Robin corregida (obs. 2) y
             │         partición del techo eta_r (obs. 4), Ec. (17).        [C2]
             │         T_sr puede ser un número o una función del tiempo.
             └─ TankEnvolvente  Carcasa externa con inercia en techo, pared y fondo
                 │              (Ec. 31) y forzamiento T_air(t), viento(t).   [C3]
                 └─ TankSolar   + radiación solar y de onda larga sobre cada carcasa
                                (Ecs. 26-29, simplificadas) y aislación lineal o
                                no lineal simplificada.                       [C4]

Funciones
---------
calibrar_U(...)              U lineal tal que el BOG de equilibrio = BOR de referencia (Ec. 38).
perfil_pseudoestacionario()  Solución analítica de las Ecs. 18-21 (forma corregida).
perfil_local()               Referencia con propiedades locales (Ec. 14), problema de contorno.
residuo_energia()            Cierre de energía del tanque (Ec. 44).
cargar_dias_tipo()           Lee los días tipo de Puerto Angamos (Explorador Solar) y los guarda en CSV.
funcion_periodica()          Interpolador periódico de 24 h para repetir un día tipo.
geometria_solar()            Altura solar (NOAA) para una fecha y hora local.
forzamiento_solar()          Irradiancia por zona y temperaturas de cielo/suelo de un día tipo.
simular_caso()               Corre un caso C3/C4 completo a partir de un diccionario (paralelizable).

Referencias: [HV19b] Huerta y Vesovic (2019), IJHMT 143, 118536; [CE25] Huerta y Vesovic (2025),
SoftwareX 30, 102099; [HV24] Huerta y Vesovic (2024), Appl. Energy 356, 122420.
"""
import numpy as np
import CoolProp.CoolProp as CP
from scipy.integrate import solve_ivp, solve_bvp, simpson

from cryoevap.storage_tanks import Tank
from cryoevap.cryogens import Cryogen


# ---------------------------------------------------------------------------
# Propiedades
# ---------------------------------------------------------------------------
def prop_V(nombre, T, P, fluido, T_sat):
    """Propiedad del vapor (CoolProp) a P y T, con T >= T_sat + 1 mK."""
    return CP.PropsSI(nombre, "P", P, "T", np.maximum(T, T_sat + 1e-3), fluido)


def calibrar_U(BOR, LF, V_T, d_i, d_o, T_air, P, fluido, incluir_techo=True):
    """U [W m-2 K-1] tal que el BOG de equilibrio sea BOR [%/día] al llenado LF (Ec. 38).

    Áreas: manto pi*d_o*l, fondo A_T = pi*d_i^2/4 (convención de CryoEvap) y,
    si incluir_techo, techo externo pi*d_o^2/4 (Ec. 41).
    """
    T_sat = CP.PropsSI("T", "P", P, "Q", 0, fluido)
    rho_L = CP.PropsSI("D", "P", P, "Q", 0, fluido)
    rho_V = CP.PropsSI("D", "P", P, "Q", 1, fluido)
    dh = CP.PropsSI("H", "P", P, "Q", 1, fluido) - CP.PropsSI("H", "P", P, "Q", 0, fluido)
    A_T = np.pi * d_i**2 / 4
    A = np.pi * d_o * V_T / A_T + A_T + (np.pi * d_o**2 / 4 if incluir_techo else 0.0)
    B = BOR / 100 * rho_L * V_T * LF / 86400
    return B * dh / (1 - rho_V / rho_L) / (A * (T_air - T_sat))


# ---------------------------------------------------------------------------
# Clases
# ---------------------------------------------------------------------------
class TankC1(Tank):
    """Tank con integrador seleccionable y lado derecho función pura del estado (C1, §4)."""
    metodo = "BDF"

    def sys_isobaric(self, t, y):
        self.LF = y[0] / self.V
        self.cryogen.T_V = y[1:]
        self.cryogen.update_k_V(self.z_grid, y[1:])
        return super().sys_isobaric(t, y)

    def evaporate(self, t_f):
        n = len(self.z_grid)
        IC = np.append(self.V * self.LF, np.full(n, self.cryogen.T_sat))   # Ec. (16)
        self.cryogen.T_V = IC[1:]
        t_eval = np.arange(0, t_f + 1, self.time_interval)
        self.sol = solve_ivp(self.sys_isobaric, (0, t_f), IC, t_eval=t_eval,
                             method=self.metodo, atol=1e-6, rtol=1e-6)
        self._reconstruct()


class TankCorregido(TankC1):
    """TankC1 con las observaciones 1 y 5 corregidas (C1, §7.2)."""

    def _B_L_extra(self):
        """Calor adicional al líquido que no está en CryoEvap (lo usa TankLH2)."""
        return 0.0

    @property
    def v_z(self):
        T_V = np.atleast_1d(self.cryogen.T_V)
        Q_VL = self.Q_VL(T_V) if T_V.size > 2 else 0.0
        Q = self.Q_L_in + self.Q_b + self.Q_wi + Q_VL + self._B_L_extra()
        B_L = Q / (self.cryogen.h_V - self.cryogen.h_L)
        return 4 * B_L / (self.cryogen.rho_V_avg * np.pi * self.d_i**2)      # Ec. (13)

    def Q_VL(self, T_V):
        dz = (self.z_grid[1] - self.z_grid[0]) * self.l_V
        return self.cryogen.k_V * self.A_T * (-3*T_V[0] + 4*T_V[1] - T_V[2]) / (2*dz)   # Ec. (5)

    def _reconstruct(self):
        super()._reconstruct()
        d = self.data
        l_L = self.sol.y[0] / self.A_T
        dz = (self.z_grid[1] - self.z_grid[0]) * (self.l - l_L)
        Tv = self.sol.y[1:]
        d["Q_VL"] = self.cryogen.k_V * self.A_T * (-3*Tv[0] + 4*Tv[1] - Tv[2]) / (2*dz)
        self._recalcular_balances()

    def _recalcular_balances(self):
        d = self.data
        d["Q_tot"] = d["Q_L"] + d["Q_Vw"] + d["Q_VL"] + self.Q_b + d.get("Q_rw", 0.0)
        d["B_L"] = self.evap_rate()
        d["BOG"] = d["B_L"] + d["rho_V_avg"] * d["dV_L"] - (self.V - d["V_L"]) * d["drho_V_avg"]

    def evap_rate(self):
        d = self.data
        Q = self.Q_b + d["Q_L"] + d["Q_VL"] + d["Q_Vw"] + d.get("Q_rw", 0.0)
        return Q / (self.cryogen.h_V - self.cryogen.h_L)


class TankLH2(TankCorregido):
    """Modelo base del proyecto: TankCorregido + techo de Robin corregido (Ec. 17).

    Condición en el techo (Ec. 17), con flujo referido al área interna:
        k_V(T_N) dT/dz|_lV = (1 - eta_r) (d_o/d_i)^2 U_roof (T_sr - T_N)
    Discretizada con diferencia hacia atrás de 2° orden y resuelta en forma ALGEBRAICA
    en cada evaluación del lado derecho (modelo v2.1, §10.2, punto 3):
        T_N = (4 T_{N-1} - T_{N-2} + g T_sr) / (3 + g),
        g   = 2 dz (1 - eta_r) U_roof (d_o/d_i)^2 / k_V(T_N)
    (k_V(T_N) local, como [HV19b, Ec. 30]; se resuelve con 3 iteraciones de punto fijo).

    La fracción eta_r del calor del techo va a la interfase (como eta_w en la pared seca).
    El nodo del techo sigue en el vector de estado, pero se relaja hacia T_N con una
    constante de tiempo de 1 s (BDF la maneja sin costo) y se reemplaza por T_N exacto
    al reconstruir los resultados.

    Atributos nuevos: U_roof, eta_r, T_sr (float o función t -> K), robin (bool).
    """
    tau_techo = 1.0

    def set_techo(self, U_roof, eta_r=0.0, T_sr=None, robin=True):
        self.U_roof = U_roof
        self.eta_r = eta_r
        self.T_sr = self.T_air if T_sr is None else T_sr
        self.robin = robin
        self.roof_BC = "Neumann"   # el nodo del techo lo maneja esta clase, no tank.py
        self._Q_r = 0.0

    # --- techo ------------------------------------------------------------
    @property
    def A_roof(self):
        return np.pi * self.d_o**2 / 4

    def T_sr_t(self, t):
        return self.T_sr(t) if callable(self.T_sr) else self.T_sr

    def U_roof_t(self, t):
        """U del techo en el instante t (constante salvo en TankSolar con aislación no lineal)."""
        return self.U_roof

    def T_techo(self, T1, T2, t, dz):
        """Temperatura del nodo del techo a partir de sus dos vecinos (T1 = N-1, T2 = N-2)."""
        T = (4 * T1 - T2) / 3
        U_r = self.U_roof_t(t)
        if not getattr(self, "robin", False) or np.all(U_r == 0):
            return T
        c = 2 * dz * (1 - self.eta_r) * U_r * (self.d_o / self.d_i)**2
        Tsr = self.T_sr_t(t)
        for _ in range(3):
            g = c / prop_V("L", T, self.cryogen.P, self.cryogen.name, self.cryogen.T_sat)
            T = (4 * T1 - T2 + g * Tsr) / (3 + g)
        return T

    def Q_roof_ext(self, T_N, t):
        """Calor externo total que entra por el techo [W] (forma lineal de la Ec. 17)."""
        if not getattr(self, "robin", False):
            return 0.0 * np.asarray(T_N)
        return self.U_roof_t(t) * self.A_roof * (self.T_sr_t(t) - T_N)

    def _B_L_extra(self):
        return self.eta_r * self._Q_r if getattr(self, "robin", False) else 0.0

    # --- sistema de EDO ---------------------------------------------------
    def sys_isobaric(self, t, y):
        y = np.array(y, dtype=float)
        LF = y[0] / self.V
        dz = (self.z_grid[1] - self.z_grid[0]) * self.l * (1 - LF)
        y_N = y[-1]
        T_N = self.T_techo(y[-2], y[-3], t, dz)
        y[-1] = T_N
        self._TN = T_N
        self._Q_r = float(self.Q_roof_ext(T_N, t))
        out = super().sys_isobaric(t, y)
        out[-1] = (T_N - y_N) / self.tau_techo
        return out

    def sys_liq_volume(self, t, y):
        dV = super().sys_liq_volume(t, y)
        if getattr(self, "robin", False) and self.eta_r:
            dV -= self.eta_r * self._Q_r / (self.cryogen.rho_L * (self.cryogen.h_V - self.cryogen.h_L))
        return dV

    def _reconstruct(self):
        # Nodo del techo exacto (algebraico) en cada instante de salida
        t = self.sol.t
        l_V = self.l - self.sol.y[0] / self.A_T
        dz = (self.z_grid[1] - self.z_grid[0]) * l_V
        Tsr = np.array([self.T_sr_t(ti) for ti in t])
        T_N = np.array([self.T_techo(self.sol.y[-2, i], self.sol.y[-3, i], t[i], dz[i])
                        for i in range(len(t))])
        self.sol.y[-1] = T_N
        self.data["Q_roof"] = np.zeros(len(t))
        self.data["Q_rw"] = np.zeros(len(t))
        super()._reconstruct()                       # usa Q_rw = 0 provisionalmente
        Q_r = self.Q_roof_ext(T_N, t) if getattr(self, "robin", False) else np.zeros(len(t))
        self.data["Q_roof"] = np.asarray(Q_r, dtype=float)
        self.data["Q_rw"] = self.eta_r * self.data["Q_roof"] if getattr(self, "robin", False) else np.zeros(len(t))
        self.data["T_sr"] = Tsr
        self._recalcular_balances()


def crear_tanque_lh2(d_i, d_o, V_T, LF, fluido, P, U_L, U_V, T_air, eta_w,
                     U_roof=None, eta_r=0.0, T_sr=None, robin=True,
                     n=100, dt_out=3600, metodo="BDF", clase=TankLH2):
    """Crea y configura un TankLH2 (o una clase compatible)."""
    tank = clase(d_i, d_o, V_T, LF)
    tank.z_grid = np.linspace(0, 1, n)
    tank.metodo = metodo
    tank.cryogen = Cryogen(name=fluido)
    tank.cryogen.set_coolprops(P)
    tank.set_HeatTransProps(U_L, U_V, T_air, q_b_fixed=None, Q_roof=0, eta_w=eta_w)
    tank.time_interval = dt_out
    if isinstance(tank, TankLH2):
        tank.set_techo(U_V if U_roof is None else U_roof, eta_r=eta_r, T_sr=T_sr, robin=robin)
    else:
        tank.U_roof = 0.0
    return tank


# ---------------------------------------------------------------------------
# Soluciones de referencia (pseudo-estacionarias)
# ---------------------------------------------------------------------------
def _datos(tank):
    c = tank.cryogen
    return dict(P=c.P, F=c.name, T_sat=c.T_sat, rho_L=c.rho_L, dh=c.h_V - c.h_L, k_sat=c.k_V,
                cp_sat=c.cp_V, rho_sat=c.rho_V)


def perfil_pseudoestacionario(tank, V_L, n=201, tol=1e-4, it_max=80):
    """Solución analítica de las Ecs. (18)-(21) con la forma corregida (obs. 1 y 5).

    Incluye eta_w (fuente S(1-eta_w) y Q_wi a la interfase), techo de Robin con
    gamma = (1-eta_r) U_roof (d_o/d_i)^2 / k_V(T_BOG) y fracción eta_r del techo a la interfase.
    T_sr se toma constante (tank.T_sr si es número; si es función, se evalúa en t = 0).
    """
    D = _datos(tank)
    prop = lambda nom, T: prop_V(nom, T, D["P"], D["F"], D["T_sat"])
    robin = getattr(tank, "robin", False)
    eta_r = getattr(tank, "eta_r", 0.0)
    T_sr = tank.T_sr_t(0.0) if robin else tank.T_air
    A_T, d_i, d_o = tank.A_T, tank.d_i, tank.d_o
    l = tank.l
    l_V = (tank.V - V_L) / A_T
    LF = V_L / tank.V
    xi = np.linspace(0, 1, n); z = xi * l_V
    dT = tank.T_air - D["T_sat"]
    Q_L = tank.U_L * np.pi * d_o * l * LF * dT
    Q_b = tank.Q_b
    S = 4 * tank.U_V * d_o / d_i**2 * (1 - tank.eta_w)
    T = np.full(n, D["T_sat"]); Q_VL = 0.0; Tm_ant = -1.0
    rho, k, cp = D["rho_sat"], D["k_sat"], D["cp_sat"]
    for it in range(it_max):
        if it > 0:
            rho, k, cp = (simpson(prop(p, T), x=xi) for p in ("D", "L", "C"))
        Tm = simpson(T, x=xi)
        Q_wi = tank.U_V * np.pi * d_o * l_V * tank.eta_w * (tank.T_air - Tm)
        Q_r = tank.U_roof * tank.A_roof * (T_sr - T[-1]) if robin else 0.0
        B_L = (Q_L + Q_b + Q_wi + Q_VL + eta_r * Q_r) / D["dh"]
        H = cp * 4 * B_L / (np.pi * d_i**2) * (1 - rho / D["rho_L"])
        r = np.sqrt(H**2 + 4 * k * S)
        x1, x2 = (H - r) / (2 * k), (H + r) / (2 * k)
        g = ((1 - eta_r) * tank.U_roof * (d_o / d_i)**2 / prop("L", T[-1])) if robin else 0.0
        e1, e2m = np.exp(x1 * l_V), np.exp(-x2 * l_V)
        # Techo: dT/dz|_lV = gamma (T_sr - T_N), con gamma evaluado con k_V local en el techo
        # (igual que la discretización de TankLH2.T_techo). c2' = c2 exp(x2 l_V).
        Amat = np.array([[1.0, e2m], [(x1 + g) * e1, x2 + g]])
        rhs = [D["T_sat"] - tank.T_air, g * (T_sr - tank.T_air)]
        c1, c2p = np.linalg.solve(Amat, rhs)
        T = c1 * np.exp(x1 * z) + c2p * np.exp(x2 * (z - l_V)) + tank.T_air
        Q_VL = A_T * D["k_sat"] * (c1 * x1 + c2p * x2 * e2m)
        if abs(Tm - Tm_ant) < tol and it > 2:
            break
        Tm_ant = Tm
    Tm = simpson(T, x=xi)
    Q_wi = tank.U_V * np.pi * d_o * l_V * tank.eta_w * (tank.T_air - Tm)
    Q_r = tank.U_roof * tank.A_roof * (T_sr - T[-1]) if robin else 0.0
    return dict(xi=xi, T=T, Tv_avg=Tm, T_BOG=T[-1], Q_VL=Q_VL, Q_wi=Q_wi, Q_roof=Q_r,
                B_L=(Q_L + Q_b + Q_wi + Q_VL + eta_r * Q_r) / D["dh"],
                rho_V_avg=simpson(prop("D", T), x=xi), it=it)


def perfil_local(tank, V_L, n=201, it_max=40):
    """Referencia pseudo-estacionaria con propiedades locales (Ec. 14), problema de contorno.

        d/dz(k dT/dz) - G (1 - rho_V/rho_L) c_p dT/dz + S (T_air - T) = 0
        T(0) = T_L ;  k dT/dz|_lV = (1-eta_r)(d_o/d_i)^2 U_roof (T_sr - T)  (o 0 si techo aislado)
    con G = B_L / A_T y B_L iterado (incluye Q_VL, Q_wi y eta_r Q_roof).
    """
    D = _datos(tank)
    prop = lambda nom, T: prop_V(nom, T, D["P"], D["F"], D["T_sat"])
    robin = getattr(tank, "robin", False)
    eta_r = getattr(tank, "eta_r", 0.0)
    T_sr = tank.T_sr_t(0.0) if robin else tank.T_air
    A_T, d_i, d_o = tank.A_T, tank.d_i, tank.d_o
    l_V = (tank.V - V_L) / A_T
    LF = V_L / tank.V
    z = np.linspace(0, l_V, n)
    dT = tank.T_air - D["T_sat"]
    Q_L = tank.U_L * np.pi * d_o * tank.l * LF * dT
    Q_b = tank.Q_b
    S = 4 * tank.U_V * d_o / d_i**2 * (1 - tank.eta_w)
    gR = (1 - eta_r) * tank.U_roof * (d_o / d_i)**2 if robin else 0.0
    T0, q0 = np.full(n, D["T_sat"] + 1.0), np.zeros(n)
    Q_VL = Q_wi = Q_r = 0.0
    for it in range(it_max):
        G = (Q_L + Q_b + Q_wi + Q_VL + eta_r * Q_r) / D["dh"] / A_T

        def f(zz, y):
            T, q = y
            kk = prop("L", T)
            return np.vstack([q / kk, G * (1 - prop("D", T) / D["rho_L"]) * prop("C", T) * q / kk
                              - S * (tank.T_air - T)])
        bc = lambda ya, yb: np.array([ya[0] - D["T_sat"], yb[1] - gR * (T_sr - yb[0])])
        sol = solve_bvp(f, bc, z, np.vstack([T0, q0]), tol=1e-6, max_nodes=50000)
        T0, q0 = sol.sol(z)
        Q_VL_n = A_T * q0[0]
        Q_wi = tank.U_V * np.pi * d_o * tank.eta_w * simpson(tank.T_air - T0, x=z)
        Q_r = tank.U_roof * tank.A_roof * (T_sr - T0[-1]) if robin else 0.0
        if abs(Q_VL_n - Q_VL) < 1e-7 and it > 1:
            Q_VL = Q_VL_n
            break
        Q_VL = Q_VL_n
    xi = z / l_V
    return dict(xi=xi, T=T0, Tv_avg=simpson(T0, x=xi), T_BOG=T0[-1], Q_VL=Q_VL, Q_wi=Q_wi,
                Q_roof=Q_r, B_L=(Q_L + Q_b + Q_wi + Q_VL + eta_r * Q_r) / D["dh"], ok=sol.success)


# ---------------------------------------------------------------------------
# Cierre de energía
# ---------------------------------------------------------------------------
def residuo_energia(tank):
    """Residuo de la Ec. (44) en cada instante de salida [W] y calor total que entra [W].

    d/dt[rho_L V_L h_L + A_T l_V int rho_V h_V dxi] = Q_L + Q_V,ext + Q_bot + Q_roof - B h_V(T_BOG)
    """
    D = _datos(tank)
    prop = lambda nom, T: prop_V(nom, T, D["P"], D["F"], D["T_sat"])
    d = tank.data
    t = tank.sol.t
    h_L = CP.PropsSI("H", "P", D["P"], "Q", 0, D["F"])
    l_V = (tank.V - d["V_L"]) / tank.A_T
    Hv = np.array([simpson(prop("D", tank.sol.y[1:, i]) * prop("H", tank.sol.y[1:, i]), x=tank.z_grid)
                   for i in range(len(t))])
    H = D["rho_L"] * d["V_L"] * h_L + tank.A_T * l_V * Hv
    Q_in = d["Q_L"] + d["Q_V"] + tank.Q_b + d.get("Q_roof", 0.0)
    r = np.gradient(H, t) - (Q_in - d["BOG"] * prop("H", d["T_BOG"]))
    return t, r, Q_in


# ---------------------------------------------------------------------------
# Forzamiento meteorológico (C3, C4)
# ---------------------------------------------------------------------------
DIAS_TIPO = {"verano": 0, "invierno": 9, "nublado": 18}   # columna inicial de cada bloque en la hoja


def cargar_dias_tipo(ruta_xlsx, ruta_csv=None):
    """Lee la hoja 'Días_tipo' del Excel del Explorador Solar (registros de 10 min, hora UTC-4).

    Devuelve un DataFrame con columnas: dia, fecha, t_s (s desde las 00:00), GHI, DNI, DHI [W/m2],
    T_air [K], HR [%], v [m/s], T_dew [K]. Si ruta_csv existe, la lee directamente (caché);
    si no, la crea.
    """
    import os
    import re
    import datetime
    import pandas as pd
    if ruta_csv and os.path.exists(ruta_csv):
        return pd.read_csv(ruta_csv)
    import openpyxl
    wb = openpyxl.load_workbook(ruta_xlsx, read_only=True, data_only=True)
    filas = list(wb["Días_tipo"].iter_rows(values_only=True))
    # Fila con el rótulo de cada día ("Día despejado de verano: AAAA-MM-DD ...") y, dos filas
    # más abajo, el inicio de los datos. Se busca por contenido para que sirva con libros
    # generados por distintas herramientas (Puerto Angamos, Crucero 2).
    i_rot = next(i for i, r in enumerate(filas) if isinstance(r[0], str) and re.search(r"\d{4}-\d{2}-\d{2}", r[0]))
    bloques = []
    for dia, c0 in DIAS_TIPO.items():
        fecha = re.search(r"(\d{4}-\d{2}-\d{2})", filas[i_rot][c0]).group(1)
        for r in filas[i_rot + 2:]:
            if len(r) <= c0 or r[c0] is None:
                continue
            h = r[c0]
            if isinstance(h, (int, float)):                 # hora como fracción de día
                h = (datetime.datetime(1900, 1, 1) + datetime.timedelta(days=float(h))).time()
            elif isinstance(h, datetime.datetime):
                h = h.time()
            bloques.append({"dia": dia, "fecha": fecha, "t_s": h.hour * 3600 + h.minute * 60,
                            "GHI": r[c0 + 1], "DNI": r[c0 + 2], "DHI": r[c0 + 3],
                            "T_air": r[c0 + 4] + 273.15, "HR": r[c0 + 5], "v": r[c0 + 6],
                            "T_dew": r[c0 + 7] + 273.15})
    df = pd.DataFrame(bloques)
    if ruta_csv:
        os.makedirs(os.path.dirname(ruta_csv), exist_ok=True)
        df.to_csv(ruta_csv, index=False)
    return df


def funcion_periodica(t_s, valores, periodo=86400.0):
    """Interpolador lineal periódico: f(t) = valor en (t mod periodo). Acepta escalares y arreglos."""
    t_s = np.asarray(t_s, dtype=float)
    v = np.asarray(valores, dtype=float)
    tt = np.concatenate([t_s, [t_s[0] + periodo]])
    vv = np.concatenate([v, [v[0]]])
    return lambda t: np.interp(np.mod(t, periodo), tt, vv)


def h_o_W26(v):
    """Coeficiente de convección externa h_o = 8,3 + 2,5 v [W m-2 K-1] ([W26, Ec. 16])."""
    return 8.3 + 2.5 * np.asarray(v)


# ---------------------------------------------------------------------------
# Envolvente con inercia (C3) — Ec. (31)
# ---------------------------------------------------------------------------
class TankEnvolvente(TankLH2):
    """TankLH2 con carcasa externa por zonas y forzamiento variable (Ecs. 31, 33 y 43).

    Zonas: techo (r), pared lateral (w; una sola carcasa para la zona mojada y la seca)
    y fondo (b). Para cada zona j:

        C_s dT_s,j/dt = h_o(t) (T_air(t) - T_s,j) + ganancia_externa(j, t, T_s,j) - q''_in,j

    con q''_in,j el flujo que atraviesa la aislación hacia el fluido (forma lineal, Ec. 33):
        techo:  U_roof (T_s,r - T_N)
        pared:  [U_L A_wL (T_s,w - T_L) + U_V A_wV (T_s,w - T_V,medio)] / (pi d_o l)
        fondo:  U_b (T_s,b - T_L)

    En C3 ganancia_externa = 0 (sin radiación). C4 la sobrescribe con alpha_s G_j + IR.

    Cómo se conecta con CryoEvap: dentro de Tank, `T_air` es la temperatura del lado caliente
    de la aislación de la pared (aparece en Q_L_in, Q_wi y S_wall). En esta clase `T_air` es
    una propiedad que devuelve T_s,w(t); la temperatura del aire exterior está en
    `self.T_air_ext(t)`. El techo usa T_s,r(t) y el fondo T_s,b(t).

    Vector de estado: [V_L, T_V(xi_0..xi_N), T_s,r, T_s,w, T_s,b].
    """
    C_s = 2.3e4          # (rho c delta)_s de la carcasa [J m-2 K-1] (acero 6 mm, Tabla 13.2)
    n_zonas = 3
    ZONAS = ("r", "w", "b")

    # --- T_air del fluido = carcasa de la pared -----------------------------
    @property
    def T_air(self):
        return self._T_sw

    @T_air.setter
    def T_air(self, valor):
        self._T_sw = valor

    def set_forzamiento(self, T_air_ext, v_viento=None, h_o=h_o_W26, C_s=None):
        """T_air_ext y v_viento: números o funciones t [s] -> K y m/s. h_o: función de v."""
        self.T_air_ext = T_air_ext if callable(T_air_ext) else (lambda t, c=T_air_ext: c)
        if v_viento is None:
            v_viento = 0.0
        self.v_viento = v_viento if callable(v_viento) else (lambda t, c=v_viento: c)
        self.h_o_fun = h_o
        if C_s is not None:
            self.C_s = C_s
        self._T_sr = self._T_sb = self._T_sw = float(self.T_air_ext(0.0))
        self._reconst = False

    def ganancia_externa(self, zona, t, T_s):
        """Ganancia externa adicional sobre la carcasa [W m-2] (radiación). Cero en C3."""
        return 0.0

    # --- techo y fondo con su propia carcasa ------------------------------------
    def T_sr_t(self, t):
        if getattr(self, "_reconst", False):
            return np.interp(t, self.sol.t, self._Ts_hist[0])
        return self._T_sr

    @property
    def Q_b(self):
        return self.U_b * self.A_T * (self._T_sb - self.cryogen.T_sat)

    # --- sistema de EDO -----------------------------------------------------------
    def sys_isobaric(self, t, y):
        ys = y[-self.n_zonas:]
        self._T_sr, self._T_sw, self._T_sb = (float(v) for v in ys)
        out_f = super().sys_isobaric(t, y[:-self.n_zonas])
        T_L = self.cryogen.T_sat
        q_r = self.U_roof_t(t) * (self._T_sr - self._TN) if getattr(self, "robin", False) else 0.0
        Q_V_ext = self.U_V * self.A_V * (self._T_sw - self.cryogen.Tv_avg)
        q_w = (self.Q_L_in + Q_V_ext) / (np.pi * self.d_o * self.l)
        q_b = self.U_b * (self._T_sb - T_L)
        Ta, h = float(self.T_air_ext(t)), float(self.h_o_fun(self.v_viento(t)))
        dTs = [(h * (Ta - Ts) + self.ganancia_externa(z, t, Ts) - q) / self.C_s
               for z, Ts, q in zip(self.ZONAS, (self._T_sr, self._T_sw, self._T_sb), (q_r, q_w, q_b))]
        return np.append(out_f, dTs)

    def evaporate(self, t_f, Ts0=None):
        n = len(self.z_grid)
        Ts0 = [float(self.T_air_ext(0.0))] * self.n_zonas if Ts0 is None else list(Ts0)
        IC = np.concatenate([[self.V * self.LF], np.full(n, self.cryogen.T_sat), Ts0])
        self.cryogen.T_V = IC[1:n + 1]
        t_eval = np.arange(0, t_f + 1, self.time_interval)
        self.sol = solve_ivp(self.sys_isobaric, (0, t_f), IC, t_eval=t_eval,
                             method=self.metodo, atol=1e-6, rtol=1e-6)
        self._reconstruct()

    def _reconstruct(self):
        self._Ts_hist = self.sol.y[-self.n_zonas:].copy()
        self.sol.y = self.sol.y[:-self.n_zonas]
        self._reconst = True
        self._T_sr, self._T_sw, self._T_sb = (np.array(v) for v in self._Ts_hist)
        super()._reconstruct()
        d = self.data
        t = self.sol.t
        d["T_air_ext"] = np.array([float(self.T_air_ext(ti)) for ti in t])
        d["v_viento"] = np.array([float(self.v_viento(ti)) for ti in t])
        d["T_s,r"], d["T_s,w"], d["T_s,b"] = self._Ts_hist


# ---------------------------------------------------------------------------
# C4 — Radiación solar y de onda larga (forma simplificada)
# ---------------------------------------------------------------------------
SIGMA = 5.670374e-8


def geometria_solar(fecha, t_s, lat, lon, utc_off=-4.0, desfase_s=-300.0):
    """Seno de la altura solar para la fecha (AAAA-MM-DD) y los segundos t_s desde las 00:00 locales.

    Ecuaciones de NOAA (equivalentes a las Ecs. 22-24 del modelo, con E_oT de Spencer).
    desfase_s = -300: los registros de 10 min se marcan al FINAL del promedio; se usa el centro.
    """
    import pandas as pd
    t = pd.Timestamp(fecha) + pd.to_timedelta(np.asarray(t_s) + desfase_s, unit="s")
    tu = t - pd.to_timedelta(utc_off, unit="h")
    doy = np.asarray(tu.dayofyear, dtype=float)
    hr = np.asarray(tu.hour + tu.minute / 60 + tu.second / 3600, dtype=float)
    g = 2 * np.pi / 365 * (doy - 1 + (hr - 12) / 24)
    eot = 229.18 * (0.000075 + 0.001868*np.cos(g) - 0.032077*np.sin(g) - 0.014615*np.cos(2*g) - 0.040849*np.sin(2*g))
    dec = (0.006918 - 0.399912*np.cos(g) + 0.070257*np.sin(g) - 0.006758*np.cos(2*g)
           + 0.000907*np.sin(2*g) - 0.002697*np.cos(3*g) + 0.00148*np.sin(3*g))
    ha = np.radians((hr * 60 + eot + 4 * lon) / 4 - 180)
    sen_h = np.sin(np.radians(lat))*np.sin(dec) + np.cos(np.radians(lat))*np.cos(dec)*np.cos(ha)
    return np.clip(sen_h, -1, 1)


def t_cielo_berdahl_martin(T_air, T_dew):
    """Temperatura de cielo [K] (Ec. 28, Berdahl y Martin): eps = 0,711 + 0,56 x + 0,73 x^2, x = T_dp[°C]/100."""
    x = (np.asarray(T_dew) - 273.15) / 100
    eps = 0.711 + 0.56 * x + 0.73 * x**2
    return np.clip(eps, 0.05, 1.0) ** 0.25 * np.asarray(T_air)


def forzamiento_solar(dia_df, lat, lon, albedo=0.25):
    """Arma las funciones periódicas de un día tipo para TankSolar.

    Irradiancia sobre cada zona (forma simplificada de las Ecs. 26-27):
        techo (horizontal):      G_r = GHI
        pared (cilindro, media azimutal):
                                 G_w = DNI cos(h)/pi + DHI/2 + albedo GHI/2
            (la sombra que proyecta el cilindro sobre un plano normal al sol es d*l*cos(h);
             repartida sobre el área lateral pi*d*l da el factor cos(h)/pi)
        fondo:                   G_b = 0 (apoyado o a la sombra del propio tanque)
    Onda larga (Ecs. 28-29): T_rad,r = T_cielo; T_rad,w^4 = (T_cielo^4 + T_suelo^4)/2; T_rad,b = T_suelo,
    con T_suelo = T_air (simplificación de [W26]).
    """
    d = dia_df.sort_values("t_s")
    fecha = d.fecha.iloc[0]
    sen_h = geometria_solar(fecha, d.t_s.values, lat, lon)
    cos_h = np.sqrt(np.clip(1 - sen_h**2, 0, 1))
    sol_arriba = sen_h > 0
    GHI, DNI, DHI = (d[c].fillna(0).clip(lower=0).values for c in ("GHI", "DNI", "DHI"))
    G_r = GHI
    G_w = np.where(sol_arriba, DNI * cos_h / np.pi, 0.0) + DHI / 2 + albedo * GHI / 2
    T_sky = t_cielo_berdahl_martin(d.T_air.values, d.T_dew.values)
    f = lambda v: funcion_periodica(d.t_s.values, v)
    return dict(T_air=f(d.T_air.values), v=f(d.v.values), G_r=f(G_r), G_w=f(G_w), G_b=f(np.zeros_like(G_r)),
                T_sky=f(T_sky), T_gnd=f(d.T_air.values), fecha=fecha,
                tabla=dict(t_s=d.t_s.values, G_r=G_r, G_w=G_w, T_sky=T_sky, sen_h=sen_h))


def factor_no_lineal(T_s, T_c, T_ref, r):
    """phi = U_efectivo / U para la ley k(T) = a (1 + r T^3), calibrada para que phi(T_ref) = 1.

    Flujo a través de la aislación: q = K(T_c, T_s)/delta, K = a[(T_s - T_c) + r (T_s^4 - T_c^4)/4].
    Se escribe como q = U phi (T_s - T_c), con phi(T_s) = [K(T_c,T_s)/(T_s-T_c)] / [K(T_c,T_ref)/(T_ref-T_c)].
    T_c se toma igual a T_L para las tres zonas: la sensibilidad a la cara fría es un orden de
    magnitud menor que a la caliente ([A25], Sec. 3).
    """
    F = lambda Tw: 1 + r * (Tw**4 - T_c**4) / (4 * (Tw - T_c))
    return F(np.asarray(T_s)) / F(T_ref)


def r_para_sensibilidad(S, T_w=293.15, T_c=20.86):
    """r tal que (1/Q) dQ/dT_w = k(T_w)/K = S [1/K] (Ec. 39). [A25]: perlita al vacío S ≈ 0,01 1/K."""
    from scipy.optimize import brentq
    f = lambda r: (1 + r * T_w**3) / ((T_w - T_c) + r * (T_w**4 - T_c**4) / 4) - S
    return brentq(f, 0.0, 1e-3)


class TankSolar(TankEnvolvente):
    """TankEnvolvente + radiación sobre la carcasa (Ec. 31 completa) y aislación no lineal opcional.

        C_s dT_s,j/dt = h_o (T_air - T_s,j) + alpha_s G_j + eps sigma (T_rad,j^4 - T_s,j^4) - q''_in,j

    Aislación: 'lineal' (Ec. 33) o 'no_lineal' (k = a(1 + r T^3), calibrada al mismo BOR a T_ref).
    Con la ley no lineal, U de cada zona se multiplica por factor_no_lineal(T_s,j).
    """
    alpha_s = 0.2
    eps = 0.9
    ley = "lineal"
    r_nl = 0.0
    T_ref_nl = 288.15

    def set_solar(self, forz, alpha_s=0.2, eps=0.9, ley="lineal", r_nl=0.0, T_ref=288.15):
        self.forz = forz
        self.alpha_s, self.eps, self.ley, self.r_nl, self.T_ref_nl = alpha_s, eps, ley, r_nl, T_ref
        self.U0 = self.U_V                      # U de referencia (lineal)
        self._phi = {"r": 1.0, "w": 1.0, "b": 1.0}

    def ganancia_externa(self, zona, t, T_s):
        G = float(self.forz["G_" + zona](t))
        Tsky, Tgnd = float(self.forz["T_sky"](t)), float(self.forz["T_gnd"](t))
        T_rad4 = {"r": Tsky**4, "w": 0.5 * (Tsky**4 + Tgnd**4), "b": Tgnd**4}[zona]
        return self.alpha_s * G + self.eps * SIGMA * (T_rad4 - T_s**4)

    # --- aislación no lineal: U de cada zona según la temperatura de su carcasa ---------
    def _actualizar_U(self, Ts_r, Ts_w, Ts_b):
        if self.ley == "lineal":
            return
        T_L = self.cryogen.T_sat
        phi = {z: factor_no_lineal(Ts, T_L, self.T_ref_nl, self.r_nl) for z, Ts in (("r", Ts_r), ("w", Ts_w), ("b", Ts_b))}
        self._phi = phi
        self.U_L = self.U_V = self.U0 * phi["w"]
        self.U_b = self.U0 * phi["b"]
        self.U_roof = self.U0 * phi["r"]

    def U_roof_t(self, t):
        if self.ley != "lineal" and getattr(self, "_reconst", False):
            return np.interp(t, self.sol.t, self._U_roof_hist)
        return self.U_roof

    def sys_isobaric(self, t, y):
        ys = y[-self.n_zonas:]
        self._actualizar_U(*ys)
        return super().sys_isobaric(t, y)

    def _reconstruct(self):
        Ts = self.sol.y[-self.n_zonas:]
        if self.ley != "lineal":
            T_L = self.cryogen.T_sat
            phi = [factor_no_lineal(Ts[i], T_L, self.T_ref_nl, self.r_nl) for i in range(3)]
            self._U_roof_hist = self.U0 * phi[0]
            self.U_L = self.U_V = self.U0 * phi[1]
            self.U_b = self.U0 * phi[2]
        super()._reconstruct()
        t = self.sol.t
        d = self.data
        for z in ("r", "w", "b"):
            d["G_" + z] = np.array([float(self.forz["G_" + z](ti)) for ti in t])
        d["T_sky"] = np.array([float(self.forz["T_sky"](ti)) for ti in t])


# ---------------------------------------------------------------------------
# Ejecución de un caso (función de módulo: se puede usar con procesos en paralelo)
# ---------------------------------------------------------------------------
def simular_caso(caso):
    """Corre un caso C3 o C4 y devuelve un DataFrame con la serie temporal.

    caso: dict con claves
        nombre, sitio_csv, dia, lat, lon, LF, solar (bool), alpha_s, eps, ley, r_nl,
        U, eta_w, eta_r, n_dias, dt_out, geometria (d_i, d_o, V_T), fluido, P, T_ref, C_s, albedo
    """
    import pandas as pd
    dias = pd.read_csv(caso["sitio_csv"])
    d = dias[dias.dia == caso["dia"]]
    forz = forzamiento_solar(d, caso["lat"], caso["lon"], caso.get("albedo", 0.25))
    d_i, d_o, V_T = caso["geometria"]
    clase = TankSolar if caso["solar"] else TankEnvolvente
    tk = crear_tanque_lh2(d_i, d_o, V_T, caso["LF"], caso["fluido"], caso["P"], caso["U"], caso["U"],
                          caso["T_ref"], caso["eta_w"], U_roof=caso["U"], eta_r=caso["eta_r"],
                          dt_out=caso["dt_out"], clase=clase)
    tk.set_forzamiento(forz["T_air"], forz["v"], h_o=h_o_W26, C_s=caso["C_s"])
    if caso["solar"]:
        tk.set_solar(forz, alpha_s=caso["alpha_s"], eps=caso["eps"], ley=caso["ley"], r_nl=caso["r_nl"],
                     T_ref=caso["T_ref"])
    elif caso.get("ley", "lineal") != "lineal":
        # C3 con ley no lineal: TankSolar sin radiación (alpha_s = eps = 0)
        tk = crear_tanque_lh2(d_i, d_o, V_T, caso["LF"], caso["fluido"], caso["P"], caso["U"], caso["U"],
                              caso["T_ref"], caso["eta_w"], U_roof=caso["U"], eta_r=caso["eta_r"],
                              dt_out=caso["dt_out"], clase=TankSolar)
        tk.set_forzamiento(forz["T_air"], forz["v"], h_o=h_o_W26, C_s=caso["C_s"])
        tk.set_solar(forz, alpha_s=0.0, eps=0.0, ley=caso["ley"], r_nl=caso["r_nl"], T_ref=caso["T_ref"])
    tk.evaporate(caso["n_dias"] * 86400)
    dd = tk.data
    n = len(tk.sol.t)
    out = pd.DataFrame({"t_h": tk.sol.t / 3600, "V_L": dd["V_L"], "Tv_avg": dd["Tv_avg"], "T_BOG": dd["T_BOG"],
                        "Q_L": dd["Q_L"], "Q_V": dd["Q_V"], "Q_Vw": dd["Q_Vw"], "Q_VL": dd["Q_VL"],
                        "Q_b": np.broadcast_to(tk.Q_b, (n,)), "Q_roof": dd["Q_roof"], "B_L": dd["B_L"],
                        "BOG": dd["BOG"], "T_air": dd["T_air_ext"], "v": dd["v_viento"],
                        "T_s,r": dd["T_s,r"], "T_s,w": dd["T_s,w"], "T_s,b": dd["T_s,b"]})
    if caso["solar"]:
        out["G_r"], out["G_w"], out["T_sky"] = dd["G_r"], dd["G_w"], dd["T_sky"]
    t, r, Q_in = residuo_energia(tk)
    out["residuo_E"] = r
    out["Q_in"] = Q_in
    for k in ("nombre", "dia", "LF", "solar", "alpha_s", "ley"):
        if k in caso:
            out[k] = caso[k]
    out["sitio"] = caso.get("sitio", "")
    return out
