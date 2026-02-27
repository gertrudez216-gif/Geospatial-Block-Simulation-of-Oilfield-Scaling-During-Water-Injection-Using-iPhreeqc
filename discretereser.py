import numpy as np
print('script started')
# 1 Initialize iPHREEQC
import phreeqpy.iphreeqc.phreeqc_com as phreeqc_mod
phreeq1 = phreeqc_mod.IPhreeqc()
phreeq2 = phreeqc_mod.IPhreeqc()
phreeq1.load_database("C:/Program Files/USGS/IPhreeqcCOM 3.8.6-17100/database/phreeqc.dat")
phreeq2.load_database("C:/Program Files/USGS/IPhreeqcCOM 3.8.6-17100/database/phreeqc.dat")

molar_masses = {
    "Calcite_g": 100.09,
    "Gypsum_g": 172.17,
    "Barite_g": 233.39,
    "Celestite_g": 183.68,
    "Anhydrite_g": 136.14,
    "Dolomite_g": 184.40,
    "Strontianite_g": 147.63,
    "Magnesite_g": 84.31,
    "Halite_g": 58.44
}

# PHREEQC input string
phreeqc_input_template = """
SOLUTION 1 Formation_Brine
    temp      60
    pH        7
    pe        4
    redox     pe
    units     ppm
    Ba        10
    C(4)      350
    Ca        30000
    Cl        146385
    K         1970
    Mg        4260
    Na        52132
    S(6)      108
    Sr        1100
    -water    80000kg
    
{string1}

SOLUTION 2 Seawater
    temp      60
    pH        7
    pe        4
    redox     pe
    units     ppm
    Ca        429
    Cl        19310
    K         375
    Mg        1275
    Na        10800
    Sr        6.6
    S(6)      2750
    C(4)      160
    -water    80000kg

MIX 1 Mix_Active
    1 {f_form}
    2 {f_inj}
    
USE MIX 1
RATES
  Calcite
  -start
      10 SA = parm(1)
      20 rate = {pressure_scalant} * 1.55e-6 * SA * -SI("Calcite") * 2.303 * 0.666666
      30 moles = rate * time
      40 SAVE rate
  -end
  
  Gypsum
  -start
      10 SA = parm(1)
      11 pow2 = SI("Gypsum") 
      12 SRG = 10^pow2
      13 poww1 = 2/3
      20 rate = 3e-5 * SA* (1 - (SRG^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end
  
  Barite
  -start
      10 SA = parm(1)
      11 pow3 = SI("Barite")
      12 SRB = 10^pow3
      13 poww1 = 2/3
      20 rate = 1.26e-8 * SA* (1 - (SRB^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Celestite
  -start
      10 SA = parm(1)
      11 pow4 = SI("Celestite")
      12 SRCE = 10^pow4
      13 poww1 = 2/3
      20 rate = 1.62e-6 * SA* (1 - (SRCE^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Anhydrite
  -start
      10 SA = parm(1)
      11 pow5 = SI("Anhydrite")
      12 SRA = 10^pow5
      13 poww1 = 2/3
      20 rate = 6.46e-4 * SA* (1 - (SRA^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Dolomite
  -start
      10 SA = parm(1)
      11 pow7 = SI("Dolomite")
      12 SRD = 10^pow7
      13 poww1 = 2/3
      20 rate = {pressure_scalant} * 2.95e-8 * SA* (1 - (SRD^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Strontianite
  -start
      10 SA = parm(1)
      11 pow8 = SI("Strontianite")
      12 SRS = 10^pow8
      13 poww1 = 2/3
      20 rate = {pressure_scalant} * 1.6e-11 * SA* (1 - (SRS^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Halite
  -start
      10 SA = parm(1)
      11 pow9 = SI("Halite")
      12 SRH = 10^pow9
      13 poww1 = 2/3
      20 rate = 1e-4 * SA* (1 - (SRH^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

  Magnesite
  -start
      10 SA = parm(1)
      11 pow10 = SI("Magnesite")
      12 SRM = 10^pow10
      13 poww1 = 2/3
      20 rate = {pressure_scalant} * 1e-10 * SA* (1 - (SRM^poww1))
      30 moles = rate * time
      40 SAVE rate
  -end

USE MIX 1
KINETICS 1
	Calcite
        -formula CaCO3
		-m0 0
        -parm {SA}
        
	Gypsum
		-formula CaSO4:2H2O
		-m0 0
        -parm {SA}
        
	Barite
		-formula BaSO4
		-m0 0
        -parm {SA}

	Celestite
		-formula SrSO4
		-m0 0
        -parm {SA}
	
	Anhydrite 
		-formula CaSO4
		-m0 0
        -parm {SA}

	Dolomite 
		-formula CaMg(CO3)2
		-m0 0
        -parm {SA}

	Strontianite
		-formula SrCO3
		-m0 0
        -parm {SA}

	Magnesite
		-formula MgCO3
		-m0 0
        -parm {SA}

	Halite
		-formula NaCl
		-m0 0
        -parm {SA}

	-steps 3600 in 2

SELECTED_OUTPUT 1
    -kinetic_reactants true
    -time true
    -reset true
    
USER_PUNCH
    -headings Calcite_g Gypsum_g Barite_g Celestite_g Anhydrite_g Dolomite_g Strontianite_g Magnesite_g Halite_g
    20 PUNCH (KIN("Calcite") - m0) *100.09  # CaCO3
    30 PUNCH (KIN("Gypsum") - m0) *172.17   # mol * g/mol = grams (BaSO4)
    40 PUNCH (KIN("Barite") - m0) *233.39   # mol * g/mol = grams (BaSO4)
    50 PUNCH (KIN("Celestite") - m0) *183.68  # SrSO4
    60 PUNCH (KIN("Anhydrite") - m0) *136.14 # CaSO4
    80 PUNCH (KIN("Dolomite") - m0) *184.40  # CaMg(CO3)2
    90 PUNCH (KIN("Strontianite") - m0) *147.63  # MgCO3
    100 PUNCH (KIN("Magnesite") - m0) *84.31  # Mg3Ca(CO3)4
    110 PUNCH (KIN("Halite") - m0) *58.44 # K2Ca5(SO4)6.H2O

END
"""

string_input = """EQUILIBRIUM_PHASES 1
    Barite    0 0
    Celestite 0 0
    Anhydrite 0 0
    Gypsum    0 0
    
SAVE SOLUTION 1
END

USE SOLUTION 1"""
print('phreeq string read')
# 2?? Define simulation grid
nx, ny = 10, 10  # grid dimensions
dx, dy = 10, 10  # spacing in meters
total_time = 10 * 24 * 3600  # 10 days in seconds
time_step = 3600  # 1 hour in seconds
num_steps = int(total_time/time_step)

injector_pos = (5, 0)  # as per setup

# Define linear distances from injector
x_coords = np.arange(nx)
y_coords = np.arange(ny)

Flow = 0.09
phi = 0.2
height = 20

block_area = dx * dy  # block dimensions
Sw = 0.2          # water saturation
rho_w = 1000      # kg/m3

V_block = dx * dy * height
water_mass_block = phi * Sw * V_block * rho_w  # kg water
SA0 = 200


# 3 Initialize block dictionaries
scale_names = [
    "Calcite_g","Gypsum_g","Barite_g","Celestite_g","Anhydrite_g","Dolomite_g","Strontianite_g","Magnesite_g", "Halite_g"
]

blocks = {}
for x in x_coords:
	for y in y_coords:
		blocks[(x, y)] = {name: [] for name in scale_names}
		blocks[(x, y)]["Total_Scale"] = []
		blocks[(x, y)]["f_form"] = []
		blocks[(x, y)]["f_inj"] = []

# 4 Helper: compute mixing fraction (smooth radial)

def compute_mixing_fraction(x, y, injector_pos, r_penetration, smoothness=2):
	"""Returns (f_form, f_inj) fractions for the block"""
	dx_block = x - injector_pos[0]
	dy_block = y - injector_pos[1]
	r = np.sqrt((dx*dx_block)**2 + (dy*dy_block)**2)
	if r >= r_penetration:
		f_inj = 0.0
	else:
		f_inj = (1 - r / r_penetration)**smoothness
		
	f_form = 1 - f_inj
	return f_form, f_inj


def radial_penetration(Q, t, phi, h, dx, dy):
	"""Compute radial penetration radius r_pen(t) [m] using volume balance with Q, t, phi and h"""
	r_pen = np.sqrt(Q * t / (np.pi * h * phi))
	return r_pen

print('functions and equations defined, starting loop')
# 5 Loop over time and blocks
headings = None
heading_index = {}
phreeqc_cache = {}
pressure_aspect = 4e-3 #from Wang, Q., Al-Dawood, F., & Chen, T. (2019, March). New understanding on calcium carbonate scaling kinetics. In The NACE International Annual Conference (pp. 1-12). NACE International.
for step in range(num_steps):
    string1 = f"loop {step}"
    print(string1)
    current_time = (step + 1) * time_step
    r_penetra = radial_penetration(Flow, current_time, phi, height, dx, dy)
    for x in x_coords:
        for y in y_coords:
            f_form, f_inj = compute_mixing_fraction(x, y, injector_pos, r_penetra)
            if step == 0:
                insta_total = 0.0
            else:
                insta_total = sum(blocks[(x,y)][name][step-1] for name in scale_names)/1000
            SA_eff = SA0 * np.exp(-0.012 * insta_total)
            SA_eff = max(SA_eff, 0.05 * SA0)
            # Run PHREEQC and parse output
            key = (round(f_form, 4), round(SA_eff,2))
            if key in phreeqc_cache:
                row = phreeqc_cache[key]
            else:
                if f_inj == 0:
                    phreeqc_input = phreeqc_input_template.format(
                        f_form=f_form,
                        f_inj=f_inj,
                        SA = SA_eff,
                        string1 = string_input,
                        pressure_scalant = pressure_aspect
                    )
                    phreeq1.run_string(phreeqc_input)
                    kin_array = phreeq1.get_selected_output_array()
                else:
                    phreeqc_input = phreeqc_input_template.format(
                        f_form=f_form,
                        f_inj=f_inj,
                        SA = SA_eff,
                        string1 = "",
                        pressure_scalant = 1
                    )
                    phreeq2.run_string(phreeqc_input)
                    kin_array = phreeq2.get_selected_output_array()
                row = kin_array[-1]  # first (or only) time step for this run
                phreeqc_cache[key] = row

                # Get kinetic reactants amounts (moles) at this step
            try:
                if headings is None:
                    headings = kin_array[0]
                    heading_index = {h: i for i, h in enumerate(headings)}
                # Get values
                for i, name in enumerate(scale_names):
                    if name in headings:
                        gramskg = row[heading_index[name]]
                    else: gramskg = 0.0
					
                    grams = gramskg * water_mass_block # convert to size
                    if step == 0:
                        grams_p = 0
                    else:
                        grams_p = blocks[(x,y)][name][-1]
						
                    grams_t = grams + grams_p
                    blocks[(x, y)][name].append(grams_t)
                blocks[(x, y)]["f_form"].append(f_form)
                blocks[(x, y)]["f_inj"].append(f_inj)
                blocks[(x, y)]["Total_Scale"].append(0)
            except Exception as e:
                print(f"Error parsing PHREEQC output at block {(x, y)}, step {step}: {e}")
                for name in scale_names:
                    blocks[(x, y)][name].append(0.0)
                blocks[(x, y)]["f_form"].append(f_form)
                blocks[(x, y)]["f_inj"].append(f_inj)
                blocks[(x, y)]["Total_Scale"].append(0.0)
                print('loop done')
				

print('loop don finish')
print(kin_array)
print(row)
print(headings)   
# Loop over blocks and steps to compute total scale
for x in x_coords:
	for y in y_coords:
		for pos in range(num_steps):
			total = 0.0
			total = sum(blocks[(x, y)][name][pos] for name in scale_names)
			blocks[(x, y)]["Total_Scale"][pos] = total

print("Headings:", headings)
#6 Blocks dictionary ready for plotting / analysis
#Example: print time series for Barite at injector
print("Barite at block 1:", blocks[(0,0)]["Barite_g"])

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import mplcursors
def rgb_grid(step):
	"""Returns an (ny, nx, 3) RGB array for a given timestep"""
	grid = np.zeros((ny, nx, 3))
	for x in range(nx):
		for y in range(ny):
			f_form = blocks[(x, y)]["f_form"][step]
			f_inj  = blocks[(x, y)]["f_inj"][step]
			grid[y, x, 0] = f_form   # red
			grid[y, x, 2] = f_inj  # blue
	return grid


fig, ax = plt.subplots(figsize=(6, 6))

img = ax.imshow(
	rgb_grid(0),
	origin="lower",
	interpolation="nearest"
)

ax.set_xlabel("X block")
ax.set_ylabel("Y block")
ax.set_title("Formation / Injection Water Mixing")
ax.set_xticks(np.arange(-0.5, nx, 1), minor=True)
ax.set_yticks(np.arange(-0.5, ny, 1), minor=True)

# Draw grid lines on minor ticks
ax.grid(which="minor", color="k", linestyle="-", linewidth=0.5)

# Hide minor tick labels
ax.tick_params(which="minor", bottom=False, left=False)
text_objects = {}

for x in range(nx):
	for y in range(ny):
		txt = ax.text(
		x, y, "",
		ha="center",
		va="center",
		fontsize=8,
		color="white"
		)
		text_objects[(x, y)] = txt
		
import os
os.makedirs("frames", exist_ok=True)

def update(step):
    global current_step
    current_step = step
    img.set_data(rgb_grid(step))
    ax.set_title(f"Mixing State - Time step {step+1} Scale in kg")
    for x in range(nx):
        for y in range(ny):
            total = int(blocks[(x, y)]["Total_Scale"][step] / 1000)
            txt = text_objects[(x, y)]
            txt.set_text(total if total > 0 else "")
            
    plt.savefig(f"frames/frame_{step:03d}.png", dpi=300)
    return [img]

ani = animation.FuncAnimation(
    fig,
    update,
    frames=num_steps,
    interval=2000,   # 2 seconds
    blit=False
)

cursor = mplcursors.cursor(img, hover=True)

@cursor.connect("add")
def on_add(sel):
    x, y = int(sel.target[0]), int(sel.target[1])
    block = blocks[(x, y)]
    step = current_step
    lines = [
        f"Block ({x},{y})",
        f"Time step: {step+1}",
        f"Total scale: {block['Total_Scale'][step]:.3e} g"
    ]
    for name in scale_names:
        val = block[name][step]
        if val > 0:
            lines.append(f"{name}: {val:.3e} g")

    sel.annotation.set_text("\n".join(lines))

plt.show()

import csv
import os

output_dir = "outputs/time_series"
os.makedirs(output_dir, exist_ok=True)

time_hours = [(i + 1) * time_step / 3600 for i in range(num_steps)]

for (x, y), data in blocks.items():
    filename = f"block_x{x}_y{y}.csv"
    filepath = os.path.join(output_dir, filename)
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        # Header
        header = ["Time_hr"] + scale_names + ["Total_Scale_g"]
        writer.writerow(header)
        # Rows
        for t in range(len(time_hours)):
            row = [time_hours[t]]
            for name in scale_names:
                row.append(data[name][t])
            row.append(data["Total_Scale"][t])
            writer.writerow(row)
				
				
combined_file = "outputs/all_blocks_time_series.csv"

with open(combined_file, "w", newline="") as f:
    writer = csv.writer(f)
    header = ["x", "y", "Time_hr","f_inj"] + scale_names + ["Total_Scale_g"]
    writer.writerow(header)
    for (x, y), data in blocks.items():
        for t in range(len(time_hours)):
            row = [x, y, time_hours[t], data["f_inj"][t]]
            for name in scale_names:
                row.append(data[name][t])
            row.append(data["Total_Scale"][t])
            writer.writerow(row)


x0, y0 = injector_pos

print(f"\nTime series at block 3,3:")
for name in scale_names:
    print(f"{name}: {blocks[(3, 3)][name]}")

print("Total scale:", blocks[(3, 3)]["Total_Scale"])
