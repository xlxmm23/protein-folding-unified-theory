import numpy as np
from Bio.PDB import PDBParser, Selection, NeighborSearch
from scipy.spatial.distance import pdist, squareform

# 1. Parse PDB file for Trp-cage (1L2Y)
def parse_pdb(pdb_file):
    parser = PDBParser()
    structure = parser.get_structure("TRP_CAGE", pdb_file)
    model = structure[0]
    chain = model["A"] # Assuming single chain for Trp-cage
    
    atoms = Selection.unfold_entities(chain, "A") # Get all atoms
    residues = Selection.unfold_entities(chain, "R") # Get all residues
    
    ca_coords = []
    ca_atoms = []
    for res in residues:
        if "CA" in res:
            ca_coords.append(res["CA"].get_coord())
            ca_atoms.append(res["CA"])
    
    return residues, np.array(ca_coords), ca_atoms

def get_native_info(ca_atoms, native_cutoff=8.0):
    # Identify native contacts and store native distances for all pairs
    ns = NeighborSearch(ca_atoms)
    native_contacts = set()
    native_distances = {}
    
    num_residues = len(ca_atoms)
    for i in range(num_residues):
        atom1 = ca_atoms[i]
        for j in range(i + 1, num_residues):
            atom2 = ca_atoms[j]
            dist = np.linalg.norm(atom1.get_coord() - atom2.get_coord())
            native_distances[(i, j)] = dist
            if dist < native_cutoff and abs(atom1.get_parent().get_id()[1] - atom2.get_parent().get_id()[1]) > 1:
                native_contacts.add(tuple(sorted((i, j))))
                
    return list(native_contacts), native_distances

# 2. Define the Information Potential (Phi_info) - Gō-like model
def calculate_phi_info(coords, native_contacts, native_distances, k_att=1.0, k_rep=1.0, sigma=3.0):
    phi_info = 0.0
    num_residues = coords.shape[0]
    
    # Native contacts (attractive harmonic potential)
    for i, j in native_contacts:
        dist = np.linalg.norm(coords[i] - coords[j])
        r0 = native_distances[(i, j)]
        phi_info += k_att * (dist - r0)**2 

    # Non-bonded interactions (Lennard-Jones for excluded volume and non-native repulsion)
    for i in range(num_residues):
        for j in range(i + 1, num_residues):
            # Exclude adjacent residues (bonded) and native contacts (already handled)
            if abs(ca_atoms[i].get_parent().get_id()[1] - ca_atoms[j].get_parent().get_id()[1]) <= 1 or tuple(sorted((i, j))) in native_contacts:
                continue
            
            dist = np.linalg.norm(coords[i] - coords[j])
            # Lennard-Jones potential for non-native interactions
            if dist < 2.5 * sigma: # Apply cutoff for efficiency
                phi_info += k_rep * ((sigma / dist)**12 - 2 * (sigma / dist)**6) # 12-6 LJ potential

    return phi_info

# Analytical gradient calculation for Phi_info
def calculate_phi_info_gradient_analytical(coords, native_contacts, native_distances, ca_atoms, k_att=1.0, k_rep=1.0, sigma=3.0):
    grad = np.zeros_like(coords)
    num_residues = coords.shape[0]

    # Gradient from native contacts (harmonic potential)
    for i, j in native_contacts:
        r_vec = coords[i] - coords[j]
        dist = np.linalg.norm(r_vec)
        r0 = native_distances[(i, j)]
        
        if dist > 1e-6: # Avoid division by zero
            force_magnitude = 2 * k_att * (dist - r0) / dist
            force_vec = force_magnitude * r_vec
            grad[i] += force_vec
            grad[j] -= force_vec

    # Gradient from non-bonded interactions (Lennard-Jones)
    for i in range(num_residues):
        for j in range(i + 1, num_residues):
            if abs(ca_atoms[i].get_parent().get_id()[1] - ca_atoms[j].get_parent().get_id()[1]) <= 1 or tuple(sorted((i, j))) in native_contacts:
                continue
            
            r_vec = coords[i] - coords[j]
            dist = np.linalg.norm(r_vec)

            if dist > 1e-6 and dist < 2.5 * sigma: # Apply cutoff and avoid division by zero
                s_over_r = sigma / dist
                s_over_r_6 = s_over_r**6
                s_over_r_12 = s_over_r_6**2
                
                # Derivative of LJ potential w.r.t. distance
                d_phi_d_dist = k_rep * ( -12 * s_over_r_12 / dist + 12 * s_over_r_6 / dist )
                
                force_vec = d_phi_d_dist * (r_vec / dist)
                grad[i] -= force_vec # Force is negative gradient
                grad[j] += force_vec
                
    return grad

# 3. Implement a simplified Fokker-Planck-Information Equation solver
def simulate_dynamics(initial_coords, num_steps, dt, temperature, gamma, native_contacts, native_distances, ca_atoms, k_att=1.0, k_rep=1.0, sigma=3.0, native_state_coords=None):
    
    coords_history = [initial_coords.copy()]
    rmsd_history = []
    phi_info_history = [calculate_phi_info(initial_coords, native_contacts, native_distances, k_att, k_rep, sigma)]

    current_coords = initial_coords.copy()
    
    if native_state_coords is not None:
        rmsd_history.append(calculate_rmsd(current_coords, native_state_coords))

    for step in range(num_steps):
        # Calculate force from Phi_info (negative gradient of Phi_info)
        forces = -calculate_phi_info_gradient_analytical(current_coords, native_contacts, native_distances, ca_atoms, k_att, k_rep, sigma)
        
        # Add random thermal noise (Brownian motion component)
        random_noise = np.random.normal(0, np.sqrt(2 * temperature * gamma * dt), current_coords.shape)
        
        # Update coordinates (Euler-Maruyama for Langevin-like dynamics)
        # dx = (F/gamma)dt + sqrt(2*kBT/gamma)dW
        current_coords += (forces / gamma) * dt + random_noise
        
        coords_history.append(current_coords.copy())
        phi_info_history.append(calculate_phi_info(current_coords, native_contacts, native_distances, k_att, k_rep, sigma))
        if native_state_coords is not None:
            rmsd_history.append(calculate_rmsd(current_coords, native_state_coords))
        
    return np.array(coords_history), np.array(rmsd_history), np.array(phi_info_history)

# Function to calculate RMSD
def calculate_rmsd(coords1, coords2):
    diff = coords1 - coords2
    return np.sqrt(np.sum(diff * diff) / coords1.shape[0])

if __name__ == '__main__':
    pdb_file = '1L2Y.pdb'
    
    # Parse PDB
    residues, initial_ca_coords, ca_atoms = parse_pdb(pdb_file)
    print(f"Number of residues: {len(residues)}")
    print(f"Initial CA coordinates shape: {initial_ca_coords.shape}")
    
    # Get native contacts and distances
    native_contacts, native_distances = get_native_info(ca_atoms)
    print(f"Number of native contacts: {len(native_contacts)}")
    
    # Calculate initial Phi_info
    initial_phi = calculate_phi_info(initial_ca_coords, native_contacts, native_distances)
    print(f"Initial Phi_info (Gō-like): {initial_phi}")
    
    # Simulation parameters
    num_steps = 10000 # Increased steps for better sampling
    dt = 0.001 # Smaller time step
    temperature = 0.05 # Lower temperature to favor folding
    gamma = 1.0 
    k_att = 100.0 # Stronger attractive force for native contacts
    k_rep = 1.0 # Repulsive force strength
    sigma = 3.8 # Lennard-Jones sigma, typical for CA-CA interactions
    
    print("Starting simulation...")
    simulation_trajectory, rmsd_history, phi_info_history = simulate_dynamics(initial_ca_coords, num_steps, dt, temperature, gamma, 
                                              native_contacts, native_distances, ca_atoms, k_att, k_rep, sigma, 
                                              native_state_coords=initial_ca_coords)
    print(f"Simulation complete. Trajectory shape: {simulation_trajectory.shape}")
    
    final_coords = simulation_trajectory[-1]
    rmsd_to_native = calculate_rmsd(final_coords, initial_ca_coords)
    print(f"RMSD of final conformation to native state: {rmsd_to_native:.3f} Angstroms")
    
    # Save results for plotting
    np.save('rmsd_history.npy', rmsd_history)
    np.save('phi_info_history.npy', phi_info_history)
    np.save('final_conformation.npy', final_coords)
    
    print("Simulation data saved to rmsd_history.npy, phi_info_history.npy, and final_conformation.npy")

    # Further steps: Plotting, ensemble averaging, more sophisticated analysis.
