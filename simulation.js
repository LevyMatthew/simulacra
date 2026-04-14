/**
 * Phase Field PDE Solvers - JavaScript Port
 * Implements Allen-Cahn and Cahn-Hilliard equations
 */

class PhaseFieldSolver {
    constructor(nx, ny, Lx = 1.0, Ly = 1.0, dt = 0.01) {
        this.nx = nx;
        this.ny = ny;
        this.Lx = Lx;
        this.Ly = Ly;
        this.dt = dt;

        this.dx = Lx / nx;
        this.dy = Ly / ny;

        // Initialize field
        this.phi = new Float32Array(nx * ny);
        this.phi.fill(0);

        // Boundary conditions
        this.boundaryCondition = 'periodic'; // 'periodic', 'dirichlet', 'neumann'
        this.boundaryValue = 0.0;

        // Damping factor (0 = no damping, 1 = highly damped)
        this.damping = 0.0;

        // Pre-compute Laplacian kernel for finite differences
        this.laplacian_kernel = this.computeLaplacianKernel();
    }

    computeLaplacianKernel() {
        const kernel = new Float32Array(9);
        kernel[0] = 0;    kernel[1] = 1;    kernel[2] = 0;
        kernel[3] = 1;    kernel[4] = -4;   kernel[5] = 1;
        kernel[6] = 0;    kernel[7] = 1;    kernel[8] = 0;
        
        const factor = 1.0 / (this.dx * this.dx);
        for (let i = 0; i < kernel.length; i++) {
            kernel[i] *= factor;
        }
        return kernel;
    }

    getIndex(i, j) {
        return ((i % this.nx) + this.nx) % this.nx * this.ny + ((j % this.ny) + this.ny) % this.ny;
    }

    computeLaplacian() {
        const laplacian = new Float32Array(this.nx * this.ny);
        const phi = this.phi;
        const nx = this.nx;
        const ny = this.ny;
        const factor = 1.0 / (this.dx * this.dx);

        for (let i = 0; i < nx; i++) {
            for (let j = 0; j < ny; j++) {
                const idx = i * ny + j;
                const center = phi[idx];
                
                let right, left, top, bottom;
                
                if (this.boundaryCondition === 'periodic') {
                    right = phi[this.getIndex(i + 1, j)];
                    left = phi[this.getIndex(i - 1, j)];
                    top = phi[this.getIndex(i, j + 1)];
                    bottom = phi[this.getIndex(i, j - 1)];
                } else if (this.boundaryCondition === 'dirichlet') {
                    right = (i + 1 >= nx) ? this.boundaryValue : phi[this.getIndex(i + 1, j)];
                    left = (i - 1 < 0) ? this.boundaryValue : phi[this.getIndex(i - 1, j)];
                    top = (j + 1 >= ny) ? this.boundaryValue : phi[this.getIndex(i, j + 1)];
                    bottom = (j - 1 < 0) ? this.boundaryValue : phi[this.getIndex(i, j - 1)];
                } else { // neumann
                    right = phi[this.getIndex(i + 1, j)];
                    left = phi[this.getIndex(i - 1, j)];
                    top = phi[this.getIndex(i, j + 1)];
                    bottom = phi[this.getIndex(i, j - 1)];
                }

                laplacian[idx] = (right + left + top + bottom - 4 * center) * factor;
            }
        }
        return laplacian;
    }

    initializeRandom(mean = 0.0, amplitude = 0.1) {
        for (let i = 0; i < this.nx * this.ny; i++) {
            this.phi[i] = mean + amplitude * (2 * Math.random() - 1);
        }
    }

    initializeCircles(numCircles = 5, radius = 0.1) {
        this.phi.fill(-1);

        for (let c = 0; c < numCircles; c++) {
            const cx = Math.random();
            const cy = Math.random();

            for (let i = 0; i < this.nx; i++) {
                for (let j = 0; j < this.ny; j++) {
                    const x = i / this.nx;
                    const y = j / this.ny;
                    const dist = Math.sqrt((x - cx) ** 2 + (y - cy) ** 2);
                    if (dist < radius) {
                        this.phi[i * this.ny + j] = 1;
                    }
                }
            }
        }
    }

    initializeSpinodal(mean = 0.0, amplitude = 0.1) {
        for (let i = 0; i < this.nx * this.ny; i++) {
            this.phi[i] = mean + amplitude * (2 * Math.random() - 1);
        }
    }

    initializeUniform(value = 0.0) {
        this.phi.fill(value);
    }

    injectNoise(amplitude = 0.1) {
        /**
         * Add random noise to the current field
         */
        for (let i = 0; i < this.nx * this.ny; i++) {
            this.phi[i] += amplitude * (2 * Math.random() - 1);
            this.phi[i] = Math.max(-1, Math.min(1, this.phi[i])); // Clamp to [-1, 1]
        }
    }

    applyDamping(dampingFactor) {
        /**
         * Apply damping to the field (moves towards equilibrium)
         */
        for (let i = 0; i < this.nx * this.ny; i++) {
            // Move towards the stable states ±1
            if (this.phi[i] > 0) {
                this.phi[i] += dampingFactor * (1 - this.phi[i]);
            } else {
                this.phi[i] += dampingFactor * (-1 - this.phi[i]);
            }
        }
    }

    setBoundaryCondition(type, value = 0.0) {
        this.boundaryCondition = type;
        this.boundaryValue = value;
    }

    setDamping(factor) {
        this.damping = Math.max(0, Math.min(1, factor));
    }

    computeFreeEnergy() {
        let bulk = 0;
        let gradient = 0;

        const nx = this.nx;
        const ny = this.ny;
        const phi = this.phi;
        const dx = this.dx;
        const dy = this.dy;
        const kappa = this.kappa || 0.01;

        for (let i = 0; i < nx; i++) {
            for (let j = 0; j < ny; j++) {
                const idx = i * ny + j;
                const p = phi[idx];
                
                // Bulk energy: (phi^2 - 1)^2 / 4
                bulk += Math.pow(p * p - 1, 2) / 4;

                // Gradient energy
                const right = phi[this.getIndex(i + 1, j)];
                const top = phi[this.getIndex(i, j + 1)];
                const grad_x = (right - phi[this.getIndex(i - 1, j)]) / (2 * dx);
                const grad_y = (top - phi[this.getIndex(i, j - 1)]) / (2 * dy);
                gradient += kappa / 2 * (grad_x * grad_x + grad_y * grad_y);
            }
        }

        return (bulk + gradient) * dx * dy;
    }

    getMean() {
        let sum = 0;
        for (let i = 0; i < this.phi.length; i++) {
            sum += this.phi[i];
        }
        return sum / this.phi.length;
    }

    getSnapshot() {
        return new Float32Array(this.phi);
    }

    stampCircle(centerI, centerJ, radius, value) {
        /**
         * Stamp a circular perturbation on the field
         * centerI, centerJ: grid coordinates (0 to nx/ny)
         * radius: radius in grid points
         * value: value to stamp (+1 or -1)
         */
        const radiusSq = radius * radius;
        for (let i = 0; i < this.nx; i++) {
            for (let j = 0; j < this.ny; j++) {
                const di = i - centerI;
                const dj = j - centerJ;
                const distSq = di * di + dj * dj;
                if (distSq < radiusSq) {
                    const idx = i * this.ny + j;
                    // Smooth falloff from center
                    const falloff = 1.0 - Math.sqrt(distSq) / radius;
                    this.phi[idx] = (1.0 - falloff * 0.8) * this.phi[idx] + falloff * 0.8 * value;
                }
            }
        }
    }
}

class AllenCahnSolver extends PhaseFieldSolver {
    constructor(nx, ny, Lx = 1.0, Ly = 1.0, dt = 0.001, M = 1.0, kappa = 0.01) {
        super(nx, ny, Lx, Ly, dt);
        this.M = M;
        this.kappa = kappa;
    }

    freeEnergyDerivative(phi) {
        // f'(phi) = phi^3 - phi
        return phi * phi * phi - phi;
    }

    step() {
        const laplacian = this.computeLaplacian();
        const phi = this.phi;
        const nx = this.nx;
        const ny = this.ny;

        const phi_new = new Float32Array(nx * ny);

        for (let i = 0; i < nx * ny; i++) {
            const dphi_dt = this.M * (this.kappa * laplacian[i] - this.freeEnergyDerivative(phi[i]));
            phi_new[i] = phi[i] + this.dt * dphi_dt;
        }

        this.phi = phi_new;

        // Apply damping if set
        if (this.damping > 0) {
            this.applyDamping(this.damping * 0.01); // Scale down for numerical stability
        }
    }
}

class CahnHilliardSolver extends PhaseFieldSolver {
    constructor(nx, ny, Lx = 1.0, Ly = 1.0, dt = 0.001, M = 0.5, kappa = 0.01) {
        super(nx, ny, Lx, Ly, dt);
        this.M = M;
        this.kappa = kappa;
    }

    freeEnergyDerivative(phi) {
        // f'(phi) = phi^3 - phi
        return phi * phi * phi - phi;
    }

    step() {
        const phi = this.phi;
        const nx = this.nx;
        const ny = this.ny;
        const M = this.M;
        const kappa = this.kappa;
        const dt = this.dt;
        const dx = this.dx;

        // Compute chemical potential: mu = f'(phi) - kappa * laplacian(phi)
        const laplacian = this.computeLaplacian();
        const mu = new Float32Array(nx * ny);

        for (let i = 0; i < nx * ny; i++) {
            mu[i] = this.freeEnergyDerivative(phi[i]) - kappa * laplacian[i];
        }

        // Compute laplacian of mu
        const mu_array = { 
            phi: mu, 
            nx: nx, 
            ny: ny, 
            dx: dx, 
            getIndex: (i, j) => this.getIndex(i, j)
        };

        const laplacian_mu = new Float32Array(nx * ny);
        for (let i = 0; i < nx; i++) {
            for (let j = 0; j < ny; j++) {
                const idx = i * ny + j;
                const center = mu[idx];
                
                let right, left, top, bottom;
                
                if (this.boundaryCondition === 'periodic') {
                    right = mu[this.getIndex(i + 1, j)];
                    left = mu[this.getIndex(i - 1, j)];
                    top = mu[this.getIndex(i, j + 1)];
                    bottom = mu[this.getIndex(i, j - 1)];
                } else if (this.boundaryCondition === 'dirichlet') {
                    right = (i + 1 >= nx) ? 0 : mu[this.getIndex(i + 1, j)];
                    left = (i - 1 < 0) ? 0 : mu[this.getIndex(i - 1, j)];
                    top = (j + 1 >= ny) ? 0 : mu[this.getIndex(i, j + 1)];
                    bottom = (j - 1 < 0) ? 0 : mu[this.getIndex(i, j - 1)];
                } else {
                    right = mu[this.getIndex(i + 1, j)];
                    left = mu[this.getIndex(i - 1, j)];
                    top = mu[this.getIndex(i, j + 1)];
                    bottom = mu[this.getIndex(i, j - 1)];
                }

                laplacian_mu[idx] = (right + left + top + bottom - 4 * center) / (dx * dx);
            }
        }

        // Update phi: dphi/dt = M * laplacian(mu)
        const phi_new = new Float32Array(nx * ny);
        for (let i = 0; i < nx * ny; i++) {
            phi_new[i] = phi[i] + M * dt * laplacian_mu[i];
        }

        this.phi = phi_new;

        // Apply damping if set
        if (this.damping > 0) {
            this.applyDamping(this.damping * 0.01); // Scale down for numerical stability
        }
    }
}

// Create a simulation worker for non-blocking computation
class SimulationWorker {
    constructor() {
        this.solver = null;
        this.isRunning = false;
        this.currentStep = 0;
        this.totalSteps = 0;
        this.stepsPerFrame = 1;
        this.infiniteMode = false;
        this.data = {
            step: 0,
            time: 0,
            energy: 0,
            mean: 0,
            phi: null,
            complete: false
        };
    }

    initialize(type, gridSize, totalSteps, dt = 0.001, infiniteMode = false) {
        const numCircles = gridSize < 128 ? 15 : gridSize < 256 ? 20 : 25;
        const radius = 0.05;

        if (type === 'allen-cahn') {
            this.solver = new AllenCahnSolver(gridSize, gridSize, 1.0, 1.0, dt, 1.0, 0.01);
            this.solver.initializeCircles(numCircles, radius);
        } else {
            this.solver = new CahnHilliardSolver(gridSize, gridSize, 1.0, 1.0, dt, 0.5, 0.01);
            this.solver.initializeSpinodal(0.0, 0.1);
        }

        this.currentStep = 0;
        this.totalSteps = totalSteps;
        this.type = type;
        this.infiniteMode = infiniteMode;
    }

    setStepsPerFrame(stepsPerFrame) {
        this.stepsPerFrame = stepsPerFrame;
    }

    stampCircle(gridX, gridY, radius, value) {
        /**
         * Stamp a circle on the field
         * gridX, gridY: normalized coordinates (0 to 1)
         * radius: radius in normalized coordinates
         * value: magnitude to stamp
         */
        const centerI = Math.floor(gridX * this.solver.nx);
        const centerJ = Math.floor(gridY * this.solver.ny);
        const radiusSteps = Math.max(5, Math.floor(radius * this.solver.nx));
        this.solver.stampCircle(centerI, centerJ, radiusSteps, value);
    }

    updateParameters(M, kappa, dt) {
        if (this.solver) {
            this.solver.M = M;
            this.solver.kappa = kappa;
            this.solver.dt = dt;
        }
    }

    setBoundaryCondition(type, value) {
        if (this.solver) {
            this.solver.setBoundaryCondition(type, value);
        }
    }

    setDamping(factor) {
        if (this.solver) {
            this.solver.setDamping(factor);
        }
    }

    reinitialize(condition) {
        if (!this.solver) return;

        const nx = this.solver.nx;
        const ny = this.solver.ny;

        switch (condition) {
            case 'random':
                this.solver.initializeRandom(0.0, 0.1);
                break;
            case 'circles':
                this.solver.initializeCircles(20, 0.05);
                break;
            case 'spinodal':
                this.solver.initializeSpinodal(0.0, 0.1);
                break;
            case 'uniform-plus':
                this.solver.initializeUniform(1.0);
                break;
            case 'uniform-minus':
                this.solver.initializeUniform(-1.0);
                break;
            case 'uniform-zero':
                this.solver.initializeUniform(0.0);
                break;
            default:
                // 'current' - do nothing
                break;
        }
    }

    injectNoise(amplitude) {
        if (this.solver) {
            this.solver.injectNoise(amplitude);
        }
    }

    getSnapshot() {
        return {
            step: this.currentStep,
            time: this.currentStep * this.solver.dt,
            energy: this.solver.computeFreeEnergy(),
            mean: this.solver.getMean(),
            phi: this.solver.getSnapshot(),
            complete: !this.infiniteMode && this.currentStep >= this.totalSteps,
            progress: this.infiniteMode ? 1.0 : this.currentStep / this.totalSteps
        };
    }

    step(count = 1) {
        for (let i = 0; i < count && (this.infiniteMode || this.currentStep < this.totalSteps); i++) {
            this.solver.step();
            this.currentStep++;
        }
        return this.getSnapshot();
    }

    reset() {
        if (this.solver) {
            this.currentStep = 0;
        }
    }
}
