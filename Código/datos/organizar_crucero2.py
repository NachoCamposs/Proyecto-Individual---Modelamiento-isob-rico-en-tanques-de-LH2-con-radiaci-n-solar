"""Organiza los datos de la estación Crucero 2 (Explorador Solar) igual que Puerto Angamos.

Entrada : archivo de texto CSV copiado desde el Explorador Solar (10 min).
Salida  : Explorador_Solar_Crucero2_organizado.xlsx  (hojas Léeme, Gráficos, Días_tipo,
          Perfil_horario, Diario, Mensual, Horario, Datos_10min)
          dias_tipo_crucero2.csv  (mismo formato que datos/dias_tipo_puerto_angamos.csv)
          figuras PNG para la hoja Gráficos.
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xlsxwriter

ENTRADA = sys.argv[1]
SALIDA_DIR = sys.argv[2]
PA_CSV = sys.argv[3] if len(sys.argv) > 3 else None   # días tipo de Puerto Angamos (comparación)
PA_XLSX_DIARIO = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(SALIDA_DIR, exist_ok=True)

LAT, LON = -22.2745, -69.5663     # UTM 19S 441659 E / 7536680 N (WGS 84) -> geográficas
UTC_OFF = -4

# ---------------------------------------------------------------------------
# 1. Lectura y revisión del traspaso
# ---------------------------------------------------------------------------
df = pd.read_csv(ENTRADA, dtype={0: str})
nombres_orig = list(df.columns)
df.columns = ["t", "GHI", "DNI", "DHI", "T", "HR", "v6", "v12", "dir12", "V"]
fecha_mala = df.t.str.contains(r"^2\d{4}-|\"", regex=True)
filas_fecha_mala = df.loc[fecha_mala, "t"].tolist()
df.loc[df.t.str.startswith("22021-08-17 06:50"), "t"] = "2021-08-17 06:50"
df["t"] = pd.to_datetime(df.t, format="%Y-%m-%d %H:%M")
assert df.t.is_monotonic_increasing and not df.t.duplicated().any()
N = len(df)

# Huecos
dt_min = df.t.diff().dt.total_seconds() / 60
huecos = [(df.t[i - 1], df.t[i], dt_min[i] / 1440) for i in df.index[dt_min > 60]]
huecos_largos = [h for h in huecos if h[2] > 1]

# ---------------------------------------------------------------------------
# 2. Control de calidad
# ---------------------------------------------------------------------------
obs = [[] for _ in range(N)]
def marca(mask, texto):
    for i in np.where(mask)[0]:
        obs[i].append(texto)

# Radiación
for c in ["GHI", "DNI", "DHI"]:
    m = (df[c] < -10) | (df[c] > 1400)
    marca(m.values, c); df.loc[m, c] = np.nan
    df.loc[(df[c] < 0) & (df[c] >= -10), c] = 0.0
m_dni_falta = df.DNI.isna().values & ~np.array([("DNI" in o) for o in obs])
# Temperatura y humedad
mT = ((df["T"] < -15) | (df["T"] > 45)).values
marca(mT, "T"); df.loc[mT, "T"] = np.nan
mHR_bajo = ((df.HR < 0) & (df.HR >= -1)).values
df.loc[mHR_bajo, "HR"] = 0.0
mHR = ((df.HR < -1) | (df.HR > 100)).values
marca(mHR, "HR"); df.loc[mHR, "HR"] = np.nan

# Posición solar (centro del intervalo: la marca de tiempo es el FIN del promedio de 10 min)
def cos_zenit(t_local):
    tu = t_local - pd.to_timedelta(UTC_OFF, unit="h")
    doy = tu.dt.dayofyear.values
    hr = (tu.dt.hour + tu.dt.minute / 60).values
    g = 2 * np.pi / 365 * (doy - 1 + (hr - 12) / 24)
    eot = 229.18 * (0.000075 + 0.001868*np.cos(g) - 0.032077*np.sin(g) - 0.014615*np.cos(2*g) - 0.040849*np.sin(2*g))
    dec = (0.006918 - 0.399912*np.cos(g) + 0.070257*np.sin(g) - 0.006758*np.cos(2*g)
           + 0.000907*np.sin(2*g) - 0.002697*np.cos(3*g) + 0.00148*np.sin(3*g))
    ha = np.radians((hr * 60 + eot + 4 * LON) / 4 - 180)
    return np.sin(np.radians(LAT))*np.sin(dec) + np.cos(np.radians(LAT))*np.cos(dec)*np.cos(ha)

cz = cos_zenit(df.t - pd.to_timedelta(5, unit="min"))
clausura = df.GHI - (df.DNI * np.clip(cz, 0, None) + df.DHI)
m_claus = ((df.GHI > 200) & (clausura.abs() > 150)).values
marca(m_claus, "clausura GHI≠DNI·cosθz+DHI (sospechoso, se conserva)")

# Desfase de hora: error medio de clausura para distintas zonas horarias
def err_clausura(off, shift):
    sub = df[(df.GHI > 50) & df.DNI.notna()].sample(60000, random_state=0)
    tu = sub.t + pd.to_timedelta(shift, unit="min")
    global UTC_OFF
    o = UTC_OFF; UTC_OFF = off
    c = cos_zenit(tu); UTC_OFF = o
    return float((sub.GHI - (sub.DNI * np.clip(c, 0, None) + sub.DHI)).abs().mean())
tabla_hora = {f"UTC{off:+d}": err_clausura(off, -5) for off in (-3, -4, -5)}

qc = []
for i, o in enumerate(obs):
    if not o:
        qc.append("OK" if not m_dni_falta[i] else "Faltante: DNI")
    else:
        inval = [x for x in o if not x.startswith("clausura")]
        txt = []
        if inval: txt.append("Inválido: " + ", ".join(inval))
        if len(inval) < len(o): txt.append("Sospechoso: clausura")
        if m_dni_falta[i]: txt.append("Faltante: DNI")
        qc.append("; ".join(txt))
df["QC"] = qc

# Temperatura de rocío (Magnus; HR acotada a >= 1 % por la resolución del sensor)
a, b = 17.62, 243.12
hr_c = df.HR.clip(lower=1.0)
gam = np.log(hr_c / 100) + a * df["T"] / (b + df["T"])
df["Tdp"] = b * gam / (a - gam)

# ---------------------------------------------------------------------------
# 3. Agregados
# ---------------------------------------------------------------------------
def t_cielo_bm(T, Tdp):
    eps = 0.711 + 0.56 * (Tdp / 100) + 0.73 * (Tdp / 100) ** 2
    return eps ** 0.25 * (T + 273.15) - 273.15
def t_cielo_sw(T):
    return 0.0552 * (T + 273.15) ** 1.5 - 273.15

df["hora"] = df.t.dt.floor("h")
hor = df.groupby("hora").agg(GHI=("GHI", "mean"), DNI=("DNI", "mean"), DHI=("DHI", "mean"),
                             T=("T", "mean"), HR=("HR", "mean"), Tdp=("Tdp", "mean"),
                             v6=("v6", "mean"), v12=("v12", "mean"), n=("t", "size")).reset_index()
hor["Tsky_BM"] = t_cielo_bm(hor["T"], hor.Tdp)
hor["Tsky_SW"] = t_cielo_sw(hor["T"])

df["fecha"] = df.t.dt.normalize()
valido_dia = df.QC.eq("OK")
dia = df.groupby("fecha").agg(n=("t", "size"), n_ok=("QC", lambda s: (s == "OK").sum()),
                              GHI=("GHI", "sum"), DNI=("DNI", "sum"), DHI=("DHI", "sum"),
                              GHImax=("GHI", "max"), DNImax=("DNI", "max"),
                              Tm=("T", "mean"), Tmin=("T", "min"), Tmax=("T", "max"),
                              HR=("HR", "mean"), Tdp=("Tdp", "mean"), v6=("v6", "mean")).reset_index()
dia["compl"] = dia.n / 144
for c in ["GHI", "DNI", "DHI"]:
    dia["H" + c] = np.where(dia.compl >= 0.9, dia[c] * 600 / 3.6e6, np.nan)
dia["amp"] = dia.Tmax - dia.Tmin
dia["anio"], dia["mes"] = dia.fecha.dt.year, dia.fecha.dt.month

# Días tipo: 100 % de registros válidos ("OK")
completos = dia[(dia.n == 144) & (dia.n_ok == 144)]
ver = completos[completos.mes.isin([12, 1, 2])].sort_values("HDNI", ascending=False).iloc[0]
inv = completos[completos.mes.isin([6, 7])].sort_values("HDNI", ascending=False).iloc[0]
nub = completos[completos.mes.isin([6, 7])].sort_values("HGHI").iloc[0]
DIAS = {"verano": ver, "invierno": inv, "nublado": nub}
ETIQ = {"verano": "Día despejado de verano", "invierno": "Día despejado de invierno", "nublado": "Día nublado de invierno"}

# CSV para los notebooks (mismo formato que dias_tipo_puerto_angamos.csv)
filas = []
for k, r in DIAS.items():
    d = df[df.fecha == r.fecha]
    for _, x in d.iterrows():
        filas.append({"dia": k, "fecha": r.fecha.strftime("%Y-%m-%d"),
                      "t_s": x.t.hour * 3600 + x.t.minute * 60, "GHI": x.GHI, "DNI": x.DNI, "DHI": x.DHI,
                      "T_air": x["T"] + 273.15, "HR": x.HR, "v": x.v6, "T_dew": x.Tdp + 273.15})
dt_csv = pd.DataFrame(filas)
dt_csv.to_csv(os.path.join(SALIDA_DIR, "dias_tipo_crucero2.csv"), index=False)

# Perfil horario medio por mes
hor["mes"], hor["h"] = hor.hora.dt.month, hor.hora.dt.hour
perfiles = [("Irradiancia global horizontal GHI [W/m²]", "GHI"),
            ("Irradiancia directa normal DNI [W/m²]", "DNI"),
            ("Irradiancia difusa horizontal DHI [W/m²]", "DHI"),
            ("Temperatura del aire [°C]", "T"),
            ("Temperatura de cielo estimada, Berdahl–Martin [°C]", "Tsky_BM"),
            ("Velocidad del viento a 6 m [m/s]", "v6"),
            ("Humedad relativa [%]", "HR")]
MESES = ["Ene", "Feb", "Mar", "Abr", "May", "Jun", "Jul", "Ago", "Sep", "Oct", "Nov", "Dic"]
piv = {c: hor.pivot_table(index="h", columns="mes", values=c, aggfunc="mean").reindex(range(24)) for _, c in perfiles}

# ---------------------------------------------------------------------------
# 4. Figuras
# ---------------------------------------------------------------------------
plt.rcParams.update({"axes.grid": True, "grid.alpha": .25, "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 9, "lines.linewidth": 1.8})
figs = []
mens = dia.groupby("mes").agg(HGHI=("HGHI", "mean"), HDNI=("HDNI", "mean"), HDHI=("HDHI", "mean"),
                              Tm=("Tm", "mean"), Tmin=("Tmin", "mean"), Tmax=("Tmax", "mean"),
                              HR=("HR", "mean"), v6=("v6", "mean"))
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
axs[0].plot(range(1, 13), mens.HGHI, "o-", color="#eb6834", label="GHI")
axs[0].plot(range(1, 13), mens.HDNI, "s-", color="#2a78d6", label="DNI")
axs[0].plot(range(1, 13), mens.HDHI, "^-", color="#6f6f6f", label="DHI")
axs[0].set(xticks=range(1, 13), xticklabels=MESES, ylabel="kWh m⁻² d⁻¹", title="(a) Insolación diaria media por mes")
axs[0].legend(frameon=False)
axs[1].fill_between(range(1, 13), mens.Tmin, mens.Tmax, color="#eb6834", alpha=.18, label="mín–máx medias")
axs[1].plot(range(1, 13), mens.Tm, "o-", color="#eb6834", label="media")
axs[1].set(xticks=range(1, 13), xticklabels=MESES, ylabel="°C", title="(b) Temperatura del aire")
axs[1].legend(frameon=False)
fig.suptitle("Crucero 2 · climatología mensual", y=1.02); fig.tight_layout()
p = os.path.join(SALIDA_DIR, "crucero2_mensual.png"); fig.savefig(p, dpi=150, bbox_inches="tight"); figs.append(p); plt.close(fig)

C_DIA = {"verano": "#eb6834", "invierno": "#2a78d6", "nublado": "#6f6f6f"}
fig, axs = plt.subplots(1, 3, figsize=(13, 3.4))
for k, r in DIAS.items():
    d = dt_csv[dt_csv.dia == k]; h = d.t_s / 3600
    lab = f"{k} ({r.fecha:%Y-%m-%d})"
    axs[0].plot(h, d.GHI, color=C_DIA[k], label=lab)
    axs[0].plot(h, d.DNI, color=C_DIA[k], ls=":", lw=1.2)
    axs[1].plot(h, d.T_air - 273.15, color=C_DIA[k])
    axs[1].plot(h, t_cielo_bm(d.T_air - 273.15, d.T_dew - 273.15), color=C_DIA[k], ls=":", lw=1.2)
    axs[2].plot(h, d.v, color=C_DIA[k], lw=1.2)
axs[0].set(xlabel="hora (UTC−4)", ylabel="W m⁻²", title="(a) GHI (—) y DNI (···)", xticks=range(0, 25, 6))
axs[1].set(xlabel="hora (UTC−4)", ylabel="°C", title="(b) T aire (—) y T cielo B–M (···)", xticks=range(0, 25, 6))
axs[2].set(xlabel="hora (UTC−4)", ylabel="m s⁻¹", title="(c) Viento a 6 m", xticks=range(0, 25, 6))
axs[0].legend(frameon=False, fontsize=8)
fig.suptitle("Crucero 2 · días tipo", y=1.02); fig.tight_layout()
p = os.path.join(SALIDA_DIR, "crucero2_dias_tipo.png"); fig.savefig(p, dpi=150, bbox_inches="tight"); figs.append(p); plt.close(fig)

comp = None
if PA_CSV and os.path.exists(PA_CSV):
    pa = pd.read_csv(PA_CSV)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
    for k, ls in [("verano", "-"), ("invierno", "--")]:
        a_ = pa[pa.dia == k]; c_ = dt_csv[dt_csv.dia == k]
        axs[0].plot(a_.t_s / 3600, a_.GHI, ls, color="#2a78d6", label=f"Puerto Angamos, {k}")
        axs[0].plot(c_.t_s / 3600, c_.GHI, ls, color="#eb6834", label=f"Crucero 2, {k}")
        axs[1].plot(a_.t_s / 3600, a_.T_air - 273.15, ls, color="#2a78d6")
        axs[1].plot(c_.t_s / 3600, c_.T_air - 273.15, ls, color="#eb6834")
    axs[0].set(xlabel="hora (UTC−4)", ylabel="GHI / W m⁻²", title="(a) Irradiancia global", xticks=range(0, 25, 6))
    axs[1].set(xlabel="hora (UTC−4)", ylabel="°C", title="(b) Temperatura del aire", xticks=range(0, 25, 6))
    axs[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Días tipo despejados: costa (Puerto Angamos) frente a interior (Crucero 2)", y=1.02); fig.tight_layout()
    p = os.path.join(SALIDA_DIR, "comparacion_PA_Crucero2.png"); fig.savefig(p, dpi=150, bbox_inches="tight"); figs.append(p); plt.close(fig)

# ---------------------------------------------------------------------------
# 5. Libro Excel
# ---------------------------------------------------------------------------
ruta_xlsx = os.path.join(SALIDA_DIR, "Explorador_Solar_Crucero2_organizado.xlsx")
wb = xlsxwriter.Workbook(ruta_xlsx, {"constant_memory": True, "nan_inf_to_errors": False})
F_tit = wb.add_format({"bold": True, "font_size": 13, "font_color": "#1F3864"})
F_sec = wb.add_format({"bold": True, "font_size": 11, "font_color": "#2E5597"})
F_h = wb.add_format({"bold": True, "bg_color": "#DCE6F2", "border": 1, "text_wrap": True, "valign": "top"})
F_txt = wb.add_format({"text_wrap": True, "valign": "top"})
F_b = wb.add_format({"bold": True, "text_wrap": True, "valign": "top"})
F_dt = wb.add_format({"num_format": "yyyy-mm-dd hh:mm"})
F_d = wb.add_format({"num_format": "yyyy-mm-dd"})
F_hm = wb.add_format({"num_format": "hh:mm"})
F_1 = wb.add_format({"num_format": "0.0"})
F_2 = wb.add_format({"num_format": "0.00"})
F_it = wb.add_format({"italic": True, "font_color": "#595959", "text_wrap": True})

def num(ws, r, c, v, fmt=None):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        ws.write_blank(r, c, None)
    else:
        ws.write_number(r, c, float(v), fmt) if fmt else ws.write_number(r, c, float(v))

n_ok = int((df.QC == "OK").sum())
n_obs = N - n_ok
ini, fin = df.t.iloc[0], df.t.iloc[-1]
txt_huecos = "; ".join(f"{a:%Y-%m-%d %H:%M} → {b:%Y-%m-%d %H:%M} ({d:.1f} días)" for a, b, d in huecos_largos)
n_cortos = len(huecos) - len(huecos_largos)
nDias = len(dia)

# --- Léeme -------------------------------------------------------------------
ws = wb.add_worksheet("Léeme")
ws.set_column(0, 0, 34); ws.set_column(1, 1, 95); ws.set_column(2, 2, 12); ws.set_column(3, 3, 16)
r = 0
ws.write(r, 0, "Explorador Solar · Estación Crucero 2 (Región de Antofagasta, cerca de Calama) · datos organizados", F_tit); r += 2
info = [
    ("Fuente", "Explorador Solar, Ministerio de Energía de Chile. Datos de estación de medición copiados por el usuario como texto (CSV) desde el sitio, porque la descarga en Excel no estaba disponible."),
    ("Ubicación", f"Estación Crucero 2. UTM huso 19 S, WGS 84: 441.659 E; 7.536.680 N → {LAT:.4f}°; {LON:.4f}° (conversión propia). Interior del desierto de Atacama, ≈ 70 km al oeste-noroeste de Calama. Altitud: confirmar en la ficha de la estación."),
    ("Período", f"{ini:%Y-%m-%d %H:%M} a {fin:%Y-%m-%d %H:%M} · registros cada 10 min (promedios) · {N:,} registros · {nDias:,} días con datos.".replace(",", ".")),
    ("Huecos en la serie", f"{len(huecos_largos)} huecos de más de un día: {txt_huecos}. Además, {n_cortos} huecos de entre 20 min y 1 día. No hay filas duplicadas ni fuera de orden."),
    ("Hora", "El archivo no indica zona horaria. Con la clausura GHI ≈ DNI·cos θz + DHI, el mejor ajuste es UTC−4 fijo todo el año (error absoluto medio: " +
     ", ".join(f"{k} {v:.0f} W/m²" for k, v in tabla_hora.items()) +
     "), igual que en Puerto Angamos. El ajuste es aún mejor si cada marca de tiempo se interpreta como el FIN del promedio de 10 min (centro 5 min antes). Se rotula como UTC−4; la hora h de la hoja Horario promedia los registros de h:00 a h:50, como en Puerto Angamos."),
    ("Archivo original", "Se mantiene sin cambios. Este libro es una versión organizada; los valores numéricos no se modificaron, salvo lo indicado en el control de calidad."),
]
for k, v in info:
    ws.write(r, 0, k, F_b); ws.write(r, 1, v, F_txt); ws.set_row(r, 45); r += 1
r += 1; ws.write(r, 0, "1. Revisión del traspaso", F_sec); r += 1
for j, h in enumerate(["Aspecto", "Resultado", "", "Estado"]): ws.write(r, j, h, F_h)
r += 1
rev = [
    ("Encabezados", "Tildes correctas (UTF-8). Se renombraron las columnas a nombres cortos con unidad.", "OK"),
    ("Formato numérico", "Todos los valores son numéricos; no hay celdas de texto en las columnas de datos.", "OK"),
    ("Fechas", f"1 fecha dañada en el traspaso: {filas_fecha_mala[0]!r} (año con un dígito extra y comilla) → 2021-08-17 06:50, entre 2021-08-16 23:40 y 2021-08-17 07:00. Resto: paso de 10 min regular, sin duplicados.", "Corregido"),
    ("Columnas desplazadas", "Sin evidencias: rangos físicos coherentes por columna fuera de los registros marcados.", "OK"),
    ("Coherencia de radiación", "Aquí la DNI es medida (no estimada como en Puerto Angamos). La clausura GHI ≈ DNI·cos θz + DHI se cumple con error absoluto medio ≈ 10 W/m² con UTC−4.", "OK"),
    ("Viento", "Dos alturas (6 m y 12 m) y dirección a 12 m. La dirección falta en buena parte de 2014–2015; no la usa el modelo.", "OK"),
]
for a_, b_, c_ in rev:
    ws.write(r, 0, a_, F_b); ws.write(r, 1, b_, F_txt); ws.write(r, 3, c_, F_txt); ws.set_row(r, 32); r += 1
r += 1; ws.write(r, 0, "2. Control de calidad aplicado", F_sec); r += 1
for j, h in enumerate(["Regla", "Tratamiento", "", "N° de registros"]): ws.write(r, j, h, F_h)
r += 1
last = N + 1
qc_rows = [
    ("T fuera de [−15; 45] °C", "T → vacío (valores imposibles como −270 °C o 7.999 °C)", f'=COUNTIF(Datos_10min!$L$2:$L${last},"*Inválido: T*")'),
    ("HR entre −1 y 0 %", "→ 0 (desfase del sensor con aire muy seco)", int(mHR_bajo.sum())),
    ("HR < −1 % o > 100 %", "HR → vacío", f'=COUNTIF(Datos_10min!$L$2:$L${last},"*HR*")'),
    ("Radiación < −10 o > 1.400 W/m²", "Variable → vacío (no hubo casos)", f'=COUNTIF(Datos_10min!$L$2:$L${last},"*Inválido: GHI*")+COUNTIF(Datos_10min!$L$2:$L${last},"*Inválido: DNI*")+COUNTIF(Datos_10min!$L$2:$L${last},"*Inválido: DHI*")'),
    ("DNI faltante en el archivo", "Se deja vacío", f'=COUNTIF(Datos_10min!$L$2:$L${last},"*Faltante: DNI*")'),
    ("|GHI − (DNI·cos θz + DHI)| > 150 W/m² con GHI > 200 W/m²", "Se conserva y se marca \"Sospechoso: clausura\" (seguidor desalineado o nube rápida). Excluye el día de la selección de días tipo.", f'=COUNTIF(Datos_10min!$L$2:$L${last},"*Sospechoso*")'),
    ("Registros totales", "", f"=COUNTA(Datos_10min!$A$2:$A${last})"),
    ("Registros sin observaciones (\"OK\")", "", f'=COUNTIF(Datos_10min!$L$2:$L${last},"OK")'),
]
for a_, b_, c_ in qc_rows:
    ws.write(r, 0, a_, F_b); ws.write(r, 1, b_, F_txt)
    if isinstance(c_, str): ws.write_formula(r, 3, c_)
    else: ws.write_number(r, 3, c_)
    ws.set_row(r, 30); r += 1
ws.write(r, 0, f'Columna "Control de calidad" de Datos_10min: "OK", "Inválido: <variables>", "Sospechoso: clausura" o "Faltante: DNI". Registros con alguna observación: {n_obs:,}.'.replace(",", "."), F_it); r += 2
ws.write(r, 0, "3. Variables y su uso en el modelo", F_sec); r += 1
for j, h in enumerate(["Variable (este libro)", "Nombre original / definición", "Unidad", "Uso en el modelo v2.1"]): ws.write(r, j, h, F_h)
ws.set_column(3, 3, 55)
r += 1
var = [
    ("GHI · global horizontal", nombres_orig[1], "W/m²", "Ec. (26)–(27): techo (horizontal) y reflexión del suelo."),
    ("DNI · directa normal (medida)", nombres_orig[2], "W/m²", "Ec. (26), (27a): componente directa sobre techo y pared."),
    ("DHI · difusa", nombres_orig[3], "W/m²", "Ec. (26)–(27): componente difusa sobre techo y pared."),
    ("T aire", nombres_orig[4], "°C", "Ec. (30)–(32): convección externa; casos C3 y C4."),
    ("HR", nombres_orig[5], "%", "Para calcular la temperatura de rocío."),
    ("T rocío (calculada)", "Magnus (a = 17,62; b = 243,12 °C) a partir de T y HR; HR acotada a ≥ 1 % (resolución del sensor)", "°C", "Ec. (28): temperatura de cielo de Berdahl–Martin."),
    ("Viento 6 m", nombres_orig[6], "m/s", "Ec. (30): ho = 8,3 + 2,5 v. Se usa 6 m (más cerca de la altura del tanque, ≈ 4 m)."),
    ("Viento 12 m", nombres_orig[7], "m/s", "Referencia; no se usa."),
    ("Dirección 12 m", nombres_orig[8], "°", "No se usa (modelo 1-D)."),
    ("Voltaje batería", nombres_orig[9], "V", "Solo diagnóstico de la estación."),
]
for row in var:
    for j, v in enumerate(row): ws.write(r, j, v, F_txt)
    ws.set_row(r, 30); r += 1
r += 1; ws.write(r, 0, "4. ¿Sirven para el proyecto?", F_sec); r += 1
hghi_an, hdni_an = mens.HGHI.mean(), mens.HDNI.mean()
sirve = [
    ("Sí: cubren el forzamiento principal", "GHI, DNI (medida), DHI, temperatura, humedad y viento cada 10 min durante ≈ 9,5 años: todo lo que piden las Ecs. (26)–(32), igual que en Puerto Angamos."),
    ("Faltan (hay que estimarlos)", "(i) Onda larga del cielo: se estima con T de rocío (Ec. 28; columnas T cielo en Horario). (ii) Temperatura del suelo: Tgnd = Tair como primera estimación (sensibilidad). (iii) Presión atmosférica: no es necesaria."),
    ("Sitio interior, contraste de Puerto Angamos", f"Aire muy seco (HR media {dia.HR.mean():.0f} %), sin nubosidad costera, gran amplitud térmica diaria (media {dia.amp.mean():.0f} K) e insolación global media anual de {hghi_an:.1f} kWh/m²·día (DNI {hdni_an:.1f}). Es el contraste de alta radiación que pide el proyecto (zona de Calama)."),
    ("Período y resolución", "Serie 2012–2022 con huecos cortos; suficiente para días tipo y climatología. La hoja Horario es la entrada recomendada para series largas; los días tipo se usan a 10 min."),
]
for k, v in sirve:
    ws.write(r, 0, k, F_b); ws.write(r, 1, v, F_txt); ws.set_row(r, 45); r += 1
r += 1; ws.write(r, 0, "5. Hojas de este libro", F_sec); r += 1
for k, v in [("Gráficos", "Gráficas de las variables de mayor relevancia para el modelo y comparación con Puerto Angamos."),
             ("Días_tipo", "Días despejados de verano e invierno y día nublado de invierno (10 min). Mismo formato que Puerto Angamos."),
             ("Perfil_horario", "Ciclo diario medio por mes de GHI, DNI, DHI, T aire, T cielo, viento y HR."),
             ("Mensual", "Climatología mensual con fórmulas sobre la hoja Diario."),
             ("Diario", "Insolación diaria, temperaturas extremas, humedad, viento y completitud."),
             ("Horario", "Promedios horarios con T de rocío y T de cielo estimadas."),
             ("Datos_10min", "Serie completa limpia, con columna de control de calidad.")]:
    ws.write(r, 0, k, F_b); ws.write(r, 1, v, F_txt); r += 1

# --- Gráficos ------------------------------------------------------------------
ws = wb.add_worksheet("Gráficos")
ws.write(0, 0, "Gráficas de las variables de mayor relevancia para el modelo (Crucero 2, 2012–2022)", F_tit)
ws.write(1, 0, "Fuentes: hojas Mensual, Días_tipo. Hora UTC−4. T cielo: estimación con Berdahl–Martin (Ec. 28 del modelo).", F_it)
fila = 3
for p in figs:
    ws.insert_image(fila, 0, p, {"x_scale": 0.62, "y_scale": 0.62}); fila += 24

# --- Días_tipo -------------------------------------------------------------------
ws = wb.add_worksheet("Días_tipo")
ws.write(0, 0, "Días tipo seleccionados (registros de 10 min, hora UTC−4)", F_tit)
ws.write(1, 0, "Criterio: entre los días con 100 % de registros válidos (sin observaciones de control de calidad), el de mayor insolación directa (DNI) de dic–feb (verano) y de jun–jul (invierno), y el de menor insolación global (GHI) de jun–jul (nublado). Sirven como forzamiento directo para los casos C3 y C4.", F_it)
cols = ["Hora", "GHI [W/m²]", "DNI [W/m²]", "DHI [W/m²]", "T aire [°C]", "HR [%]", "Viento 6 m [m/s]", "T rocío [°C]"]
# constant_memory: cada fila debe escribirse completa antes de pasar a la siguiente
for k, c0 in {"verano": 0, "invierno": 9, "nublado": 18}.items():
    rr = DIAS[k]
    ws.write(3, c0, f"{ETIQ[k]}: {rr.fecha:%Y-%m-%d}  (H_GHI = {rr.HGHI:.2f}; H_DNI = {rr.HDNI:.2f} kWh/m²·día)", F_b)
for k, c0 in {"verano": 0, "invierno": 9, "nublado": 18}.items():
    for j, h in enumerate(cols): ws.write(4, c0 + j, h, F_h)
data_bloques = {k: dt_csv[dt_csv.dia == k].reset_index(drop=True) for k in DIAS}
for i in range(144):
    for k, c0 in {"verano": 0, "invierno": 9, "nublado": 18}.items():
        x = data_bloques[k].iloc[i]
        ws.write_number(5 + i, c0, x.t_s / 86400, F_hm)   # hora como fracción de día, formato hh:mm
        for j, v in enumerate([x.GHI, x.DNI, x.DHI, x["T_air"] - 273.15, x.HR, x.v, x.T_dew - 273.15], 1):
            num(ws, 5 + i, c0 + j, v, F_1 if j < 4 else F_2)
ws.set_column(0, 26, 11)

# --- Perfil_horario -------------------------------------------------------------
ws = wb.add_worksheet("Perfil_horario")
ws.write(0, 0, "Ciclo diario medio por mes (promedio 2012–2022 de los valores horarios; hora UTC−4, la hora h promedia los registros de h:00 a h:50)", F_tit)
r = 2
for tit, c in perfiles:
    ws.write(r, 0, tit, F_sec); r += 1
    ws.write(r, 0, "Hora", F_h)
    for j, mname in enumerate(MESES): ws.write(r, j + 1, mname, F_h)
    r += 1
    for h in range(24):
        ws.write_number(r, 0, h)
        for j in range(12):
            num(ws, r, j + 1, piv[c].loc[h, j + 1] if (j + 1) in piv[c].columns else np.nan, F_1)
        r += 1
    r += 2

# --- Diario ---------------------------------------------------------------------
ws = wb.add_worksheet("Diario")
ws.write(0, 0, "Resumen diario (calculado a partir de Datos_10min; insolación solo para días con ≥ 90 % de registros)", F_tit)
hd = ["Fecha", "Año", "Mes", "Completitud [-]", "H GHI [kWh/m²·d]", "H DNI [kWh/m²·d]", "H DHI [kWh/m²·d]", "GHI máx [W/m²]",
      "DNI máx [W/m²]", "T media [°C]", "T mín [°C]", "T máx [°C]", "Amplitud T [K]", "HR media [%]", "T rocío media [°C]", "Viento 6 m medio [m/s]"]
for j, h in enumerate(hd): ws.write(2, j, h, F_h)
for i, x in dia.iterrows():
    rr = 3 + i
    ws.write_datetime(rr, 0, x.fecha.to_pydatetime(), F_d); ws.write_number(rr, 1, x.anio); ws.write_number(rr, 2, x.mes)
    for j, v in enumerate([x.compl, x.HGHI, x.HDNI, x.HDHI, x.GHImax, x.DNImax, x.Tm, x.Tmin, x.Tmax, x.amp, x.HR, x.Tdp, x.v6], 3):
        num(ws, rr, j, v, F_2)
ws.set_column(0, 0, 11); ws.set_column(1, 15, 12)
nd_last = 3 + len(dia)   # última fila (1-based) de datos en Diario

# --- Mensual ----------------------------------------------------------------------
ws = wb.add_worksheet("Mensual")
ws.write(0, 0, "Climatología mensual 2012–2022 (fórmulas PROMEDIO.SI.CONJUNTO sobre la hoja Diario)", F_tit)
hm = ["N°", "Mes", "H GHI [kWh/m²·d]", "H DNI [kWh/m²·d]", "H DHI [kWh/m²·d]", "T media [°C]", "T mín media [°C]", "T máx media [°C]",
      "Amplitud T [K]", "HR media [%]", "T rocío [°C]", "Viento 6 m medio [m/s]", "Días con datos"]
for j, h in enumerate(hm): ws.write(2, j, h, F_h)
col_diario = ["E", "F", "G", "J", "K", "L", "M", "N", "O", "P"]
val_mens = dia.groupby("mes")[["HGHI", "HDNI", "HDHI", "Tm", "Tmin", "Tmax", "amp", "HR", "Tdp", "v6"]].mean()
for mi in range(12):
    rr = 3 + mi
    ws.write_number(rr, 0, mi + 1); ws.write(rr, 1, MESES[mi])
    for j, (cl, vc) in enumerate(zip(col_diario, val_mens.columns), 2):
        ws.write_formula(rr, j, f"=AVERAGEIFS(Diario!${cl}$4:${cl}${nd_last},Diario!$C$4:$C${nd_last},$A{rr+1})", F_2,
                         float(val_mens.loc[mi + 1, vc]))
    ws.write_formula(rr, 12, f"=COUNTIFS(Diario!$C$4:$C${nd_last},$A{rr+1})", None, int((dia.mes == mi + 1).sum()))
ws.write(15, 1, "Anual", F_b)
for j in range(2, 12):
    cl = xlsxwriter.utility.xl_col_to_name(j)
    ws.write_formula(15, j, f"=AVERAGE({cl}4:{cl}15)", F_2, float(val_mens.iloc[:, j - 2].mean()))
ws.set_column(0, 12, 13)

# --- Horario ----------------------------------------------------------------------
ws = wb.add_worksheet("Horario")
ws.write(0, 0, "Promedios horarios (entrada recomendada para CryoEvap; T de cielo estimada con la Ec. (28) del modelo, coeficientes a verificar)", F_tit)
hh = ["Hora (inicio, UTC−4)", "GHI [W/m²]", "DNI [W/m²]", "DHI [W/m²]", "T aire [°C]", "HR [%]", "T rocío [°C]",
      "Viento 6 m [m/s]", "Viento 12 m [m/s]", "T cielo Berdahl–Martin [°C]", "T cielo Swinbank [°C]", "N° registros"]
for j, h in enumerate(hh): ws.write(2, j, h, F_h)
H = hor[["hora", "GHI", "DNI", "DHI", "T", "HR", "Tdp", "v6", "v12", "Tsky_BM", "Tsky_SW", "n"]].to_numpy()
for i, x in enumerate(H):
    rr = 3 + i
    ws.write_datetime(rr, 0, pd.Timestamp(x[0]).to_pydatetime(), F_dt)
    for j in range(1, 12):
        num(ws, rr, j, x[j], F_2 if j < 11 else None)
ws.set_column(0, 0, 17); ws.set_column(1, 11, 12)

# --- Datos_10min -----------------------------------------------------------------
ws = wb.add_worksheet("Datos_10min")
hdz = ["Fecha-hora (UTC−4)", "GHI: global horizontal [W/m²]", "DNI: directa normal (medida) [W/m²]", "DHI: difusa [W/m²]",
       "T aire [°C]", "HR [%]", "T rocío (calculada) [°C]", "Viento 6 m medio [m/s]", "Viento 12 m medio [m/s]",
       "Dirección viento 12 m [°]", "Voltaje batería [V]", "Control de calidad"]
for j, h in enumerate(hdz): ws.write(0, j, h, F_h)
Z = df[["t", "GHI", "DNI", "DHI", "T", "HR", "Tdp", "v6", "v12", "dir12", "V"]].to_numpy()
QC = df.QC.to_numpy()
for i in range(N):
    x = Z[i]; rr = i + 1
    ws.write_datetime(rr, 0, pd.Timestamp(x[0]).to_pydatetime(), F_dt)
    for j in range(1, 11):
        v = x[j]
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            continue
        ws.write_number(rr, j, float(v))
    ws.write_string(rr, 11, QC[i])
ws.set_column(0, 0, 17); ws.set_column(1, 10, 12); ws.set_column(11, 11, 28)
ws.freeze_panes(1, 1)
wb.close()

# Resumen en consola
print("registros", N, "OK", n_ok, "observados", n_obs)
print("huecos largos", huecos_largos)
print("hora", tabla_hora)
for k, rr in DIAS.items():
    d = dt_csv[dt_csv.dia == k]
    print(k, rr.fecha.date(), "HGHI %.2f HDNI %.2f" % (rr.HGHI, rr.HDNI), "T %.1f..%.1f media %.1f" % (d.T_air.min()-273.15, d.T_air.max()-273.15, d.T_air.mean()-273.15),
          "HR %.0f v %.2f" % (d.HR.mean(), d.v.mean()))
print(val_mens.round(2))
print("QC counts", pd.Series(df.QC).value_counts().head(10).to_dict())
