import matplotlib.pyplot as plt
import numpy as np

# Load simulation data
rmsd_history = np.load("rmsd_history.npy")
phi_info_history = np.load("phi_info_history.npy")

# Create time array
time_steps = np.arange(len(rmsd_history))

# Plot RMSD over time
plt.figure(figsize=(10, 5))
plt.plot(time_steps, rmsd_history)
plt.xlabel("Time Step")
plt.ylabel("RMSD (Angstroms)")
plt.title("RMSD over Simulation Time for Trp-cage Folding")
plt.grid(True)
plt.savefig("rmsd_over_time.png")
plt.close()

# Plot Phi_info over time
plt.figure(figsize=(10, 5))
plt.plot(time_steps, phi_info_history)
plt.xlabel("Time Step")
plt.ylabel("Phi_info (Arbitrary Units)")
plt.title("Information Potential (Phi_info) over Simulation Time for Trp-cage Folding")
plt.grid(True)
plt.savefig("phi_info_over_time.png")
plt.close()

print("Plots saved as rmsd_over_time.png and phi_info_over_time.png")
