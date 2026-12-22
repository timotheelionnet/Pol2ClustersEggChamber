import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

# Set font to Helvetica
plt.rcParams['font.family'] = 'Helvetica'

# Read the CSV file
df = pd.read_csv('component_fractions.csv', index_col=0)

# Extract A0, A1, A2 values (ignore SEM columns)
data = df[['A0', 'A1', 'A2']]

# Create figure
fig, ax = plt.subplots(figsize=(16, 8))

# Define base colors
pol_ii_base = np.array([0, 51, 102]) / 255  # Dark navy base
spt5_base = np.array([204, 102, 0]) / 255   # Dark orange base
gray_base = np.array([0.5, 0.5, 0.5])      # Gray base for controls

# Function to create color shades
def create_color_shades(base_color):
    shades = [
        base_color + 0.4 * (1 - base_color),  # A0 (Fast) - lightest
        base_color + 0.2 * (1 - base_color),  # A1 (Intermediate) - medium  
        base_color * 0.7                       # A2 (Slow) - darkest
    ]
    return shades

# Organize data by protein and phase, then by treatment
organized_data = {
    'Pol II': {'G': {'DMSO': None, 'FP': None}, 'S': {'DMSO': None, 'FP': None}},
    'Spt5': {'G': {'DMSO': None, 'FP': None}, 'S': {'DMSO': None, 'FP': None}}
}

for idx, row in data.iterrows():
    values = [row['A0'], row['A1'], row['A2']]
    
    if 'Pol II' in idx:
        protein = 'Pol II'
    elif 'Spt5' in idx:
        protein = 'Spt5'
    
    if ' - G' in idx:
        phase = 'G'
    elif ' - S' in idx:
        phase = 'S'
    
    if 'DMSO' in idx:
        treatment = 'DMSO'
    elif 'FP' in idx:
        treatment = 'FP'
    
    organized_data[protein][phase][treatment] = values

# Function to add percentage labels
def add_percentage_labels(ax, x_pos, values, width):
    cumulative = 0
    for i, value in enumerate(values):
        y_pos = cumulative + value/2
        percentage = value * 100
        
        if value < 0.02:
            label_y = cumulative + value + 0.02
            ax.text(x_pos, label_y, f'{percentage:.1f}%', 
                   ha='center', va='bottom', fontsize=12,  # Increased from 9
                   fontfamily='Helvetica', fontweight='bold',
                   color='black')
        else:
            ax.text(x_pos, y_pos, f'{percentage:.1f}%', 
                   ha='center', va='center', fontsize=14,  # Increased from 10
                   fontfamily='Helvetica', fontweight='bold',
                   color='white' if i == 2 else 'black')
        
        cumulative += value

# Set up positions
width = 0.35
group_gap = 0.32  # Reduced by 20% from 0.4
treatment_gap = 0.096  # Reduced by 20% from 0.12
phase_gap = 0.512  # Reduced by 20% from 0.64

positions = []
labels = []
pos = 0

# Plot each condition
for protein in ['Pol II', 'Spt5']:
    for phase in ['G', 'S']:
        # DMSO (Control) - Gray
        dmso_data = organized_data[protein][phase]['DMSO']
        if dmso_data is not None:
            colors = create_color_shades(gray_base)  # Use gray for DMSO
            
            # A0, A1, A2 bars
            ax.bar(pos, dmso_data[0], width, color=colors[0], alpha=0.8, 
                   edgecolor='black', linewidth=0.5)
            ax.bar(pos, dmso_data[1], width, bottom=dmso_data[0], 
                   color=colors[1], alpha=0.8, edgecolor='black', linewidth=0.5)
            ax.bar(pos, dmso_data[2], width, 
                   bottom=dmso_data[0] + dmso_data[1], 
                   color=colors[2], alpha=0.8, edgecolor='black', linewidth=0.5)
            
            add_percentage_labels(ax, pos, dmso_data, width)
            positions.append(pos)
            labels.append(f'{protein} {phase} DMSO')
        
        pos += width + treatment_gap
        
        # FP - Phase-colored
        fp_data = organized_data[protein][phase]['FP']
        if fp_data is not None:
            if phase == 'G':
                colors = create_color_shades(np.array([1.0, 0.0, 1.0]))  # Magenta
            else:  # S phase
                colors = create_color_shades(np.array([0.0, 1.0, 0.498]))  # Spring green
            
            # A0, A1, A2 bars
            ax.bar(pos, fp_data[0], width, color=colors[0], alpha=0.8, 
                   edgecolor='black', linewidth=0.5)
            ax.bar(pos, fp_data[1], width, bottom=fp_data[0], 
                   color=colors[1], alpha=0.8, edgecolor='black', linewidth=0.5)
            ax.bar(pos, fp_data[2], width, 
                   bottom=fp_data[0] + fp_data[1], 
                   color=colors[2], alpha=0.8, edgecolor='black', linewidth=0.5)
            
            add_percentage_labels(ax, pos, fp_data, width)
            positions.append(pos)
            labels.append(f'{protein} {phase} FP')
        
        # Add smaller gap between phases within same protein
        if phase == 'G':
            pos += width + group_gap
        else:
            pos += width + phase_gap  # Larger gap before next protein

# Customize the plot
ax.set_xticks(positions)
ax.set_xticklabels(labels, rotation=45, ha='right', fontfamily='Helvetica', fontsize=16)  # Increased from 12

# Set y-axis label
ax.set_ylabel('Fraction', fontfamily='Helvetica', fontsize=20)  # Increased from 16

# Create custom legends
from matplotlib.patches import Patch

# Legend for A0/A1/A2 components only - reordered to match visual stacking
component_legend = [
    Patch(facecolor='dimgray', alpha=0.9, label='Long (> 100s)'),         # A2 - top layer (first in legend)
    Patch(facecolor='darkgray', alpha=0.9, label='Intermediate (10-100s)'), # A1 - middle layer
    Patch(facecolor='lightgray', alpha=0.9, label='Short (< 10s)')       # A0 - bottom layer (last in legend)
]

# Add legend without title
legend = ax.legend(handles=component_legend, loc='upper right', 
                  prop={'family': 'Helvetica', 'size': 16},
                  bbox_to_anchor=(1.0, 1.19))

# Add group separators and labels
current_pos = 0
for protein in ['Pol II', 'Spt5']:
    protein_start = current_pos
    # Account for G phase
    current_pos += 2*width + treatment_gap + group_gap
    # Account for S phase  
    current_pos += 2*width + treatment_gap + phase_gap
    
    # Add protein group label
    protein_center = protein_start + (current_pos - protein_start - phase_gap)/2
    ax.text(protein_center, -0.15, protein, ha='center', va='top', 
            fontfamily='Helvetica', fontsize=20, fontweight='bold',  # Increased from 16
            transform=ax.get_xaxis_transform())

# Remove top and right spines
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Set y-axis limits
ax.set_ylim(0, 1.1)

# Increase tick label font size
ax.tick_params(axis='both', labelsize=16)  # Increased from 12

plt.tight_layout()

# Save the plot
plt.savefig('component_fractions.png', 
            dpi=300, bbox_inches='tight', facecolor='white')

plt.show()

print(f"Plot saved as: component_fractions.png")