"""
Phase Field Partial Differential Equations Simulation

This module implements numerical solvers for phase field PDEs including:
1. Allen-Cahn equation (non-conserved order parameter)
2. Cahn-Hilliard equation (conserved order parameter)

These equations model phase transitions and interface dynamics in materials.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from scipy.fft import fft2, ifft2, fftfreq
import time


class PhaseFieldSolver:
    """Base class for phase field PDE solvers"""
    
    def __init__(self, nx, ny, dx, dy, dt):
        """
        Initialize the solver
        
        Parameters:
        -----------
        nx, ny : int
            Grid dimensions
        dx, dy : float
            Spatial step sizes
        dt : float
            Time step
        """
        self.nx = nx
        self.ny = ny
        self.dx = dx
        self.dy = dy
        self.dt = dt
        
        # Initialize field
        self.phi = np.zeros((nx, ny))
        
        # Setup Fourier space wave vectors for spectral methods
        kx = fftfreq(nx, dx) * 2 * np.pi
        ky = fftfreq(ny, dy) * 2 * np.pi
        self.kx, self.ky = np.meshgrid(kx, ky, indexing='ij')
        self.k2 = self.kx**2 + self.ky**2
        
    def initialize_random(self, mean=0.0, amplitude=0.1):
        """Initialize with random perturbations"""
        self.phi = mean + amplitude * (2 * np.random.rand(self.nx, self.ny) - 1)
        
    def initialize_circles(self, num_circles=5, radius=0.1):
        """Initialize with random circular seeds"""
        x = np.linspace(0, 1, self.nx)
        y = np.linspace(0, 1, self.ny)
        X, Y = np.meshgrid(x, y, indexing='ij')
        
        self.phi = -np.ones((self.nx, self.ny))
        
        for _ in range(num_circles):
            cx, cy = np.random.rand(2)
            r = radius
            mask = (X - cx)**2 + (Y - cy)**2 < r**2
            self.phi[mask] = 1.0
            
    def initialize_spinodal(self, mean=0.0, amplitude=0.1):
        """Initialize for spinodal decomposition"""
        self.phi = mean + amplitude * (2 * np.random.rand(self.nx, self.ny) - 1)


class AllenCahnSolver(PhaseFieldSolver):
    """
    Solver for the Allen-Cahn equation:
    ∂φ/∂t = M(∇²φ - f'(φ))
    
    where f(φ) is the double-well potential: f(φ) = (φ² - 1)²/4
    Models non-conserved phase transitions (e.g., antiphase domain growth)
    """
    
    def __init__(self, nx, ny, Lx=1.0, Ly=1.0, dt=0.01, M=1.0, kappa=0.01):
        """
        Parameters:
        -----------
        M : float
            Mobility
        kappa : float
            Gradient energy coefficient
        """
        dx = Lx / nx
        dy = Ly / ny
        super().__init__(nx, ny, dx, dy, dt)
        
        self.M = M
        self.kappa = kappa
        
    def free_energy_derivative(self, phi):
        """Derivative of double-well potential: f'(φ) = φ³ - φ"""
        return phi**3 - phi
    
    def step_explicit(self):
        """Explicit finite difference step"""
        phi = self.phi
        
        # Laplacian using finite differences
        laplacian = (
            (np.roll(phi, 1, axis=0) - 2*phi + np.roll(phi, -1, axis=0)) / self.dx**2 +
            (np.roll(phi, 1, axis=1) - 2*phi + np.roll(phi, -1, axis=1)) / self.dy**2
        )
        
        # Allen-Cahn equation
        dphi_dt = self.M * (self.kappa * laplacian - self.free_energy_derivative(phi))
        
        self.phi = phi + self.dt * dphi_dt
        
    def step_semi_implicit(self):
        """Semi-implicit spectral method (more stable)"""
        # Transform to Fourier space
        phi_k = fft2(self.phi)
        
        # Nonlinear term in real space
        nonlinear = self.free_energy_derivative(self.phi)
        nonlinear_k = fft2(nonlinear)
        
        # Semi-implicit update
        # (1 + M*kappa*k²*dt)φ^{n+1} = φ^n - M*dt*f'(φ^n)
        denominator = 1.0 + self.M * self.kappa * self.k2 * self.dt
        phi_k_new = (phi_k - self.M * self.dt * nonlinear_k) / denominator
        
        self.phi = np.real(ifft2(phi_k_new))
        
    def step(self):
        """Default step method"""
        self.step_semi_implicit()
        
    def compute_free_energy(self):
        """Compute total free energy"""
        # Bulk energy
        bulk = np.sum((self.phi**2 - 1)**2 / 4)
        
        # Gradient energy
        grad_x = (np.roll(self.phi, -1, axis=0) - np.roll(self.phi, 1, axis=0)) / (2*self.dx)
        grad_y = (np.roll(self.phi, -1, axis=1) - np.roll(self.phi, 1, axis=1)) / (2*self.dy)
        gradient = np.sum(self.kappa / 2 * (grad_x**2 + grad_y**2))
        
        return (bulk + gradient) * self.dx * self.dy


class CahnHilliardSolver(PhaseFieldSolver):
    """
    Solver for the Cahn-Hilliard equation:
    ∂φ/∂t = ∇·(M∇μ)
    where μ = f'(φ) - κ∇²φ is the chemical potential
    
    Models conserved phase transitions (e.g., spinodal decomposition)
    """
    
    def __init__(self, nx, ny, Lx=1.0, Ly=1.0, dt=0.01, M=1.0, kappa=0.01):
        """
        Parameters:
        -----------
        M : float
            Mobility
        kappa : float
            Gradient energy coefficient
        """
        dx = Lx / nx
        dy = Ly / ny
        super().__init__(nx, ny, dx, dy, dt)
        
        self.M = M
        self.kappa = kappa
        
    def free_energy_derivative(self, phi):
        """Derivative of double-well potential"""
        return phi**3 - phi
    
    def step_spectral(self):
        """Semi-implicit spectral method for Cahn-Hilliard equation"""
        # Transform to Fourier space
        phi_k = fft2(self.phi)
        
        # Compute nonlinear term in real space
        nonlinear = self.free_energy_derivative(self.phi)
        nonlinear_k = fft2(nonlinear)
        
        # Semi-implicit update:
        # (1 + M*dt*k²*κ*k²)φ^{n+1} = φ^n - M*dt*k²*f'(φ^n)
        # This treats the linear (high-frequency) term implicitly for stability
        denominator = 1.0 + self.M * self.dt * self.k2 * self.kappa * self.k2
        phi_k_new = (phi_k - self.M * self.dt * self.k2 * nonlinear_k) / denominator
        
        self.phi = np.real(ifft2(phi_k_new))
        
    def step(self):
        """Default step method"""
        self.step_spectral()
        
    def compute_free_energy(self):
        """Compute total free energy"""
        # Bulk energy
        bulk = np.sum((self.phi**2 - 1)**2 / 4)
        
        # Gradient energy
        grad_x = (np.roll(self.phi, -1, axis=0) - np.roll(self.phi, 1, axis=0)) / (2*self.dx)
        grad_y = (np.roll(self.phi, -1, axis=1) - np.roll(self.phi, 1, axis=1)) / (2*self.dy)
        gradient = np.sum(self.kappa / 2 * (grad_x**2 + grad_y**2))
        
        return (bulk + gradient) * self.dx * self.dy


def simulate_allen_cahn(steps=1000, plot_interval=100):
    """Simulate Allen-Cahn equation (grain growth)"""
    print("=" * 60)
    print("Allen-Cahn Equation Simulation")
    print("Modeling grain growth (non-conserved order parameter)")
    print("=" * 60)
    
    # Setup
    nx, ny = 128, 128
    solver = AllenCahnSolver(nx, ny, Lx=1.0, Ly=1.0, dt=0.001, M=1.0, kappa=0.01)
    
    # Initialize with random circular grains
    solver.initialize_circles(num_circles=20, radius=0.05)
    
    # Storage for visualization
    snapshots = []
    times = []
    energies = []
    
    print(f"\nRunning {steps} time steps...")
    start_time = time.time()
    
    for i in range(steps):
        solver.step()
        
        if i % plot_interval == 0:
            snapshots.append(solver.phi.copy())
            times.append(i * solver.dt)
            energy = solver.compute_free_energy()
            energies.append(energy)
            print(f"Step {i:4d}/{steps}, Time = {i*solver.dt:.3f}, Energy = {energy:.6f}")
    
    elapsed = time.time() - start_time
    print(f"\nSimulation completed in {elapsed:.2f} seconds")
    
    # Visualization
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.suptitle('Allen-Cahn Equation: Grain Growth', fontsize=16, fontweight='bold')
    
    # Plot snapshots
    for idx, (ax, snapshot, t) in enumerate(zip(axes[0], snapshots[::len(snapshots)//3], 
                                                  times[::len(times)//3])):
        im = ax.imshow(snapshot.T, cmap='RdBu_r', origin='lower', vmin=-1, vmax=1)
        ax.set_title(f't = {t:.3f}')
        ax.set_xlabel('x')
        ax.set_ylabel('y')
        plt.colorbar(im, ax=ax, label='φ')
    
    # Plot final state
    axes[1, 0].imshow(solver.phi.T, cmap='RdBu_r', origin='lower', vmin=-1, vmax=1)
    axes[1, 0].set_title('Final State')
    axes[1, 0].set_xlabel('x')
    axes[1, 0].set_ylabel('y')
    
    # Plot energy evolution
    axes[1, 1].plot(times, energies, 'b-', linewidth=2)
    axes[1, 1].set_xlabel('Time')
    axes[1, 1].set_ylabel('Free Energy')
    axes[1, 1].set_title('Energy Decay')
    axes[1, 1].grid(True, alpha=0.3)
    
    # Plot histogram of order parameter
    axes[1, 2].hist(solver.phi.flatten(), bins=50, edgecolor='black', alpha=0.7)
    axes[1, 2].set_xlabel('φ')
    axes[1, 2].set_ylabel('Frequency')
    axes[1, 2].set_title('Final Distribution of φ')
    axes[1, 2].grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('allen_cahn_simulation.png', dpi=150, bbox_inches='tight')
    print("\nPlot saved to: allen_cahn_simulation.png")
    
    return solver, snapshots, times, energies


def simulate_cahn_hilliard(steps=2000, plot_interval=200):
    """Simulate Cahn-Hilliard equation (spinodal decomposition)"""
    print("\n" + "=" * 60)
    print("Cahn-Hilliard Equation Simulation")
    print("Modeling spinodal decomposition (conserved order parameter)")
    print("=" * 60)
    
    # Setup
    nx, ny = 128, 128
    solver = CahnHilliardSolver(nx, ny, Lx=1.0, Ly=1.0, dt=0.001, M=0.5, kappa=0.01)
    
    # Initialize with small random perturbations around zero
    solver.initialize_spinodal(mean=0.0, amplitude=0.1)
    initial_mean = np.mean(solver.phi)
    
    # Storage for visualization
    snapshots = []
    times = []
    energies = []
    means = []
    
    print(f"\nRunning {steps} time steps...")
    start_time = time.time()
    
    for i in range(steps):
        solver.step()
        
        if i % plot_interval == 0:
            snapshots.append(solver.phi.copy())
            times.append(i * solver.dt)
            energy = solver.compute_free_energy()
            energies.append(energy)
            mean = np.mean(solver.phi)
            means.append(mean)
            print(f"Step {i:4d}/{steps}, Time = {i*solver.dt:.2f}, Energy = {energy:.6f}, Mean = {mean:.6f}")
    
    elapsed = time.time() - start_time
    print(f"\nSimulation completed in {elapsed:.2f} seconds")
    print(f"Mass conservation check: Initial mean = {initial_mean:.6f}, Final mean = {means[-1]:.6f}")
    
    # Visualization
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.suptitle('Cahn-Hilliard Equation: Spinodal Decomposition', fontsize=16, fontweight='bold')
    
    # Plot snapshots
    for idx, (ax, snapshot, t) in enumerate(zip(axes[0], snapshots[::len(snapshots)//3], 
                                                  times[::len(times)//3])):
        im = ax.imshow(snapshot.T, cmap='RdBu_r', origin='lower', vmin=-1, vmax=1)
        ax.set_title(f't = {t:.2f}')
        ax.set_xlabel('x')
        ax.set_ylabel('y')
        plt.colorbar(im, ax=ax, label='φ')
    
    # Plot final state
    axes[1, 0].imshow(solver.phi.T, cmap='RdBu_r', origin='lower', vmin=-1, vmax=1)
    axes[1, 0].set_title('Final State')
    axes[1, 0].set_xlabel('x')
    axes[1, 0].set_ylabel('y')
    
    # Plot energy evolution
    axes[1, 1].plot(times, energies, 'b-', linewidth=2)
    axes[1, 1].set_xlabel('Time')
    axes[1, 1].set_ylabel('Free Energy')
    axes[1, 1].set_title('Energy Decay')
    axes[1, 1].grid(True, alpha=0.3)
    
    # Plot mass conservation
    axes[1, 2].plot(times, means, 'r-', linewidth=2)
    axes[1, 2].axhline(y=initial_mean, color='k', linestyle='--', label='Initial')
    axes[1, 2].set_xlabel('Time')
    axes[1, 2].set_ylabel('Mean(φ)')
    axes[1, 2].set_title('Mass Conservation')
    axes[1, 2].legend()
    axes[1, 2].grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('cahn_hilliard_simulation.png', dpi=150, bbox_inches='tight')
    print("\nPlot saved to: cahn_hilliard_simulation.png")
    
    return solver, snapshots, times, energies


def compare_methods():
    """Compare different numerical methods"""
    print("\n" + "=" * 60)
    print("Numerical Method Comparison")
    print("=" * 60)
    
    nx, ny = 64, 64
    steps = 500
    
    # Test Allen-Cahn with different methods
    print("\nTesting explicit vs semi-implicit methods...")
    
    # Explicit method
    solver_exp = AllenCahnSolver(nx, ny, dt=0.0001, M=1.0, kappa=0.01)
    solver_exp.initialize_circles(num_circles=10, radius=0.05)
    
    energies_exp = []
    start = time.time()
    for i in range(steps):
        solver_exp.step_explicit()
        if i % 50 == 0:
            energies_exp.append(solver_exp.compute_free_energy())
    time_exp = time.time() - start
    
    # Semi-implicit method
    solver_imp = AllenCahnSolver(nx, ny, dt=0.001, M=1.0, kappa=0.01)
    solver_imp.initialize_circles(num_circles=10, radius=0.05)
    
    energies_imp = []
    start = time.time()
    for i in range(steps):
        solver_imp.step_semi_implicit()
        if i % 50 == 0:
            energies_imp.append(solver_imp.compute_free_energy())
    time_imp = time.time() - start
    
    print(f"\nExplicit method (dt=0.0001): {time_exp:.3f} seconds")
    print(f"Semi-implicit method (dt=0.001): {time_imp:.3f} seconds")
    print(f"Speedup: {time_exp/time_imp:.2f}x")
    
    # Plot comparison
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    fig.suptitle('Numerical Method Comparison', fontsize=14, fontweight='bold')
    
    axes[0].imshow(solver_exp.phi.T, cmap='RdBu_r', origin='lower')
    axes[0].set_title('Explicit (dt=0.0001)')
    axes[0].set_xlabel('x')
    axes[0].set_ylabel('y')
    
    axes[1].imshow(solver_imp.phi.T, cmap='RdBu_r', origin='lower')
    axes[1].set_title('Semi-Implicit (dt=0.001)')
    axes[1].set_xlabel('x')
    axes[1].set_ylabel('y')
    
    axes[2].plot(energies_exp, 'r-', label='Explicit', linewidth=2)
    axes[2].plot(energies_imp, 'b-', label='Semi-implicit', linewidth=2)
    axes[2].set_xlabel('Step / 50')
    axes[2].set_ylabel('Free Energy')
    axes[2].set_title('Energy Evolution')
    axes[2].legend()
    axes[2].grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('method_comparison.png', dpi=150, bbox_inches='tight')
    print("\nComparison plot saved to: method_comparison.png")


if __name__ == "__main__":
    print("Phase Field PDE Simulation Suite")
    print("=" * 60)
    
    # Run Allen-Cahn simulation
    ac_solver, ac_snapshots, ac_times, ac_energies = simulate_allen_cahn(
        steps=1000, plot_interval=100
    )
    
    # Run Cahn-Hilliard simulation
    ch_solver, ch_snapshots, ch_times, ch_energies = simulate_cahn_hilliard(
        steps=2000, plot_interval=200
    )
    
    # Compare methods
    compare_methods()
    
    print("\n" + "=" * 60)
    print("All simulations completed successfully!")
    print("Generated plots:")
    print("  - allen_cahn_simulation.png")
    print("  - cahn_hilliard_simulation.png")
    print("  - method_comparison.png")
    print("=" * 60)
