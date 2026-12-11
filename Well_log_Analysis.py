import lasio
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==========================================
# 1. READ LAS FILE & AUTO-DETECT CURVES
# ==========================================
las = lasio.read(r"C:\Users\Moumita Arya\Downloads\15-9-19_SR_COMP.LAS")
df = las.df().reset_index()

print("Available curves:", df.columns.tolist())

def find_curve(df_cols, candidates):
    """Return the first matching curve name from a list of common mnemonics."""
    for c in candidates:
        if c in df_cols:
            return c
    raise KeyError(f"None of {candidates} found in {df_cols}")

DEPTH_COL = df.columns[0]
GR_COL    = find_curve(df.columns, ['GR', 'GR_EDTC', 'SGR'])
RHOB_COL  = find_curve(df.columns, ['RHOB', 'DEN', 'RHOZ', 'ZDEN'])
NPHI_COL  = find_curve(df.columns, ['NPHI', 'NEU', 'TNPH', 'CNC'])
RT_COL    = find_curve(df.columns, ['RDEP', 'RT', 'ILD', 'AT90', 'RD', 'RMED'])

print(f"Using -> Depth: {DEPTH_COL}, GR: {GR_COL}, Density: {RHOB_COL}, Neutron: {NPHI_COL}, Resistivity: {RT_COL}")

# Keep required columns, drop NaNs, and remove non-physical resistivity values
df = df[[DEPTH_COL, GR_COL, RHOB_COL, NPHI_COL, RT_COL]].dropna().copy()
df = df[df[RT_COL] > 0].copy()

# Convert Neutron Porosity from % to v/v if needed
if df[NPHI_COL].median() > 1.0:
    df[NPHI_COL] = df[NPHI_COL] / 100.0

# Select a valid reservoir depth window
d_min, d_max = df[DEPTH_COL].min(), df[DEPTH_COL].max()
print(f"Valid data depth range: {d_min:.1f} m to {d_max:.1f} m")

if d_min <= 3750 and d_max >= 4050:
    top_depth, base_depth = 3750, 4050   # Main reservoir zone in 15-9-19 SR
else:
    top_depth = d_min
    base_depth = min(d_max, d_min + 250) # Fallback: first 250 m of valid data

df = df[(df[DEPTH_COL] >= top_depth) & (df[DEPTH_COL] <= base_depth)].copy()
print(f"Analyzing interval: {top_depth:.1f} m to {base_depth:.1f} m ({len(df)} samples)")

# ==========================================
# 2. CALCULATE SHALE VOLUME (Vsh)
# ==========================================
gr_min = np.percentile(df[GR_COL], 5)   # Clean sand baseline
gr_max = np.percentile(df[GR_COL], 95)  # Pure shale baseline

df['VSH'] = (df[GR_COL] - gr_min) / (gr_max - gr_min)
df['VSH'] = df['VSH'].clip(0, 1)

# ==========================================
# 3. CALCULATE DENSITY POROSITY (PHID)
# ==========================================
rho_matrix = 2.65  # g/cc (quartz sandstone)
rho_fluid  = 1.00  # g/cc (water/mud filtrate)

df['PHID'] = (rho_matrix - df[RHOB_COL]) / (rho_matrix - rho_fluid)
df['PHID'] = df['PHID'].clip(0.001, 0.5)

# ==========================================
# 4. PICKETT PLOT (CLEAN SANDSTONES)
# ==========================================
clean_sand = df[(df['VSH'] < 0.30) & (df['PHID'] > 0.05)].copy()

# Archie parameters (consolidated sandstone defaults)
a = 1.0
m = 2.0
n = 2.0
Rw = 0.05  # Formation water resistivity (ohm-m); adjust to fit the lower-left water line

plt.figure(figsize=(8, 6))
sc = plt.scatter(
    clean_sand[RT_COL], clean_sand['PHID'],
    c=clean_sand['VSH'], cmap='viridis', s=18, alpha=0.75
)
plt.colorbar(sc, label='Shale Volume (Vsh)')

# Iso-saturation lines (Sw = 100%, 50%, 25%)
phi_line = np.linspace(0.05, 0.45, 100)
for sw, style, lbl in [(1.0, 'b-', 'Sw = 100% (Water Line)'),
                       (0.5, 'g--', 'Sw = 50%'),
                       (0.25, 'r:', 'Sw = 25%')]:
    rt_line = (a * Rw) / ((phi_line ** m) * (sw ** n))
    plt.plot(rt_line, phi_line, style, linewidth=2, label=lbl)

plt.xscale('log')
plt.yscale('log')
plt.xlim(0.1, 1000)
plt.ylim(0.05, 0.5)
plt.xlabel('Deep Resistivity, Rt (ohm-m)')
plt.ylabel('Porosity, φ (v/v)')
plt.title('Pickett Plot (Clean Sandstone Intervals: Vsh < 0.30)')
plt.grid(True, which='both', linestyle='--', alpha=0.4)
plt.legend()
plt.tight_layout()
plt.savefig('pickett_plot.png', dpi=300)
plt.show()

# ==========================================
# 5. WATER & HYDROCARBON SATURATION
# ==========================================
df['SW'] = ((a * Rw) / ((df['PHID'] ** m) * df[RT_COL])) ** (1.0 / n)
df['SW'] = df['SW'].clip(0, 1)
df['SH'] = 1.0 - df['SW']

# ==========================================
# 6. MULTI-TRACK WELL LOG VISUALIZATION
# ==========================================
fig, axes = plt.subplots(1, 4, figsize=(14, 10), sharey=True)
depth = df[DEPTH_COL]

# Track 1: Gamma Ray & Sand/Shale Shading
axes[0].plot(df[GR_COL], depth, color='green', linewidth=1.2)
axes[0].fill_betweenx(depth, df[GR_COL], 75, where=(df[GR_COL] < 75), color='gold', alpha=0.5, label='Sand')
axes[0].fill_betweenx(depth, df[GR_COL], 75, where=(df[GR_COL] >= 75), color='gray', alpha=0.5, label='Shale')
axes[0].set_xlim(0, 150)
axes[0].set_xlabel('Gamma Ray (API)')
axes[0].set_ylabel('Depth (m)')
axes[0].set_title('Track 1: Lithology')
axes[0].legend(loc='lower right', fontsize=8)
axes[0].grid(True, alpha=0.4)

# Track 2: Deep Resistivity (Log Scale)
axes[1].semilogx(df[RT_COL], depth, color='red', linewidth=1.2)
axes[1].set_xlim(0.2, 2000)
axes[1].set_xlabel('Deep Resistivity (ohm-m)')
axes[1].set_title('Track 2: Resistivity')
axes[1].grid(True, which='both', alpha=0.4)

# Track 3: Porosity (Density vs. Neutron)
axes[2].plot(df['PHID'], depth, color='blue', linewidth=1.2, label='Density φ')
axes[2].plot(df[NPHI_COL], depth, color='black', linestyle='--', linewidth=1.0, label='Neutron φ')
axes[2].set_xlim(0.45, 0.0)  # Reversed porosity scale
axes[2].set_xlabel('Porosity (v/v)')
axes[2].set_title('Track 3: Porosity')
axes[2].legend(loc='lower left', fontsize=8)
axes[2].grid(True, alpha=0.4)

# Track 4: Water & Hydrocarbon Saturation
axes[3].plot(df['SW'], depth, color='navy', linewidth=1.2)
axes[3].fill_betweenx(depth, 0, df['SW'], color='deepskyblue', alpha=0.6, label='Water (Sw)')
axes[3].fill_betweenx(depth, df['SW'], 1, color='crimson', alpha=0.6, label='Hydrocarbon (1-Sw)')
axes[3].set_xlim(0, 1)
axes[3].set_xlabel('Saturation (v/v)')
axes[3].set_title('Track 4: Fluid Saturation')
axes[3].legend(loc='lower right', fontsize=8)
axes[3].grid(True, alpha=0.4)

axes[0].invert_yaxis()
plt.suptitle('Petrophysical Well Log Evaluation & Archie Water Saturation', fontsize=14, y=0.98)
plt.tight_layout()
plt.savefig('well_log_evaluation.png', dpi=300)
plt.show()