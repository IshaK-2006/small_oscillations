import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# -----------------------------
# 1. Load CSVs
# -----------------------------
eig_file = 'results/eigenvalues.csv'
ipr_file = 'results/ipr.csv'

eig = pd.read_csv(eig_file, header=None)
ipr = pd.read_csv(ipr_file, header=None)

# Convert to NumPy arrays for convenience
eig_values = eig.values
ipr_values = ipr.values

num_realizations, N = eig_values.shape

# -----------------------------
# 2. Compute mean and std
# -----------------------------
eig_mean = np.mean(eig_values, axis=0)
eig_std  = np.std(eig_values, axis=0)

ipr_mean = np.mean(ipr_values, axis=0)
ipr_std  = np.std(ipr_values, axis=0)

# -----------------------------
# 3. Plot 1: Histogram of eigenvalues
# -----------------------------
plt.figure(figsize=(8,5))
plt.hist(eig_values.flatten(), bins=30, color='skyblue', edgecolor='k')
plt.xlabel('Eigenvalue (ω²)')
plt.ylabel('Count')
plt.title('Histogram of Eigenvalues Across All Realizations')
plt.grid(True)
plt.tight_layout()
plt.show()

# -----------------------------
# 4. Plot 2: Mode index vs mean eigenvalue ± std
# -----------------------------
plt.figure(figsize=(8,5))
mode_idx = np.arange(1, N+1)
plt.errorbar(mode_idx, eig_mean, yerr=eig_std, fmt='o', color='purple', ecolor='lightgray', capsize=3)
plt.xlabel('Mode Index')
plt.ylabel('Mean Eigenvalue (ω²)')
plt.title('Mode Index vs Mean Eigenvalue ± Std')
plt.grid(True)
plt.tight_layout()
plt.show()

# -----------------------------
# 5. Plot 3: Mode index vs mean IPR ± std
# -----------------------------
plt.figure(figsize=(8,5))
plt.errorbar(mode_idx, ipr_mean, yerr=ipr_std, fmt='o', color='green', ecolor='lightgray', capsize=3)
plt.xlabel('Mode Index')
plt.ylabel('Mean IPR')
plt.title('Mode Index vs Mean IPR ± Std')
plt.grid(True)
plt.tight_layout()
plt.show()

# -----------------------------
# 6. Plot 4: IPR vs Eigenvalue (Frequency)
# -----------------------------
plt.figure(figsize=(8,5))
# Flatten both arrays to pair all eigenvalues with their corresponding IPR
plt.scatter(eig_values.flatten(), ipr_values.flatten(), alpha=0.5, s=10, color='red')
plt.xlabel('Eigenvalue (ω²)')
plt.ylabel('IPR')
plt.title('IPR vs Eigenvalue Across All Realizations')
plt.grid(True)
plt.tight_layout()
plt.show()

# -----------------------------
# 7. Optional: Sample mode profile (first mode of first realization)
# -----------------------------
plt.figure(figsize=(8,5))
plt.plot(np.arange(1, N+1), ipr_values[0,:], marker='o', color='blue')
plt.xlabel('Mode Index')
plt.ylabel('IPR')
plt.title('Sample IPR for First Realization')
plt.grid(True)
plt.tight_layout()
plt.show()

print("Plots generated successfully!")
