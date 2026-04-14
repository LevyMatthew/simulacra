/**
 * Visualization and UI Control for Phase Field Simulation
 */

class PhaseFieldVisualizer {
    constructor() {
        this.canvas = document.getElementById('mainCanvas');
        this.ctx = this.canvas.getContext('2d', { willReadFrequently: true });
        this.width = this.canvas.clientWidth;
        this.height = this.canvas.clientHeight;
        this.canvas.width = this.width;
        this.canvas.height = this.height;

        this.worker = new SimulationWorker();
        this.isRunning = false;
        this.lastFrameTime = performance.now();
        this.frameCount = 0;
        this.fps = 60;

        // Data storage
        this.energyHistory = [];
        this.timeHistory = [];
        this.histogramData = [];

        // Initialize UI elements
        this.initializeControls();
        this.setupCharts();
        this.attachEventListeners();
    }

    initializeControls() {
        this.elements = {
            // Simulation tab
            equationType: document.getElementById('equationType'),
            gridSize: document.getElementById('gridSize'),
            totalSteps: document.getElementById('totalSteps'),
            infiniteMode: document.getElementById('infiniteMode'),
            speed: document.getElementById('speed'),
            stepsPerFrame: document.getElementById('stepsPerFrame'),
            startBtn: document.getElementById('startBtn'),
            pauseBtn: document.getElementById('pauseBtn'),
            resetBtn: document.getElementById('resetBtn'),

            // Parameters tab
            mobilityM: document.getElementById('mobilityM'),
            mobilityMValue: document.getElementById('mobilityMValue'),
            kappaK: document.getElementById('kappaK'),
            kappaKValue: document.getElementById('kappaKValue'),
            timeStepDt: document.getElementById('timeStepDt'),
            timeStepDtValue: document.getElementById('timeStepDtValue'),
            noiseAmount: document.getElementById('noiseAmount'),
            noiseAmountValue: document.getElementById('noiseAmountValue'),
            injectNoiseBtn: document.getElementById('injectNoiseBtn'),

            // Conditions tab
            boundaryType: document.getElementById('boundaryType'),
            boundaryValue: document.getElementById('boundaryValue'),
            boundaryValueDisplay: document.getElementById('boundaryValueDisplay'),
            initCondition: document.getElementById('initCondition'),
            reinitBtn: document.getElementById('reinitBtn'),
            damping: document.getElementById('damping'),
            dampingValue: document.getElementById('dampingValue'),

            // Stats and display
            stepCounter: document.getElementById('stepCounter'),
            timeCounter: document.getElementById('timeCounter'),
            energyCounter: document.getElementById('energyCounter'),
            fpsCounter: document.getElementById('fpsCounter'),
            progressFill: document.getElementById('progressFill'),
            statusDot: document.getElementById('statusDot'),
            statusText: document.getElementById('statusText'),
            timeDisplay: document.getElementById('timeDisplay'),
            phaseDisplay: document.getElementById('phaseDisplay'),
            infoSection: document.getElementById('infoSection'),
            conservationTitle: document.getElementById('conservationTitle')
        };
    }

    setupCharts() {
        this.energyChartCanvas = document.getElementById('energyChart');
        this.energyChartCtx = this.energyChartCanvas.getContext('2d');
        this.energyChartCanvas.width = this.energyChartCanvas.clientWidth;
        this.energyChartCanvas.height = this.energyChartCanvas.clientHeight;

        this.histogramCanvas = document.getElementById('histogramChart');
        this.histogramCtx = this.histogramCanvas.getContext('2d');
        this.histogramCanvas.width = this.histogramCanvas.clientWidth;
        this.histogramCanvas.height = this.histogramCanvas.clientHeight;
    }

    attachEventListeners() {
        this.elements.startBtn.addEventListener('click', () => this.start());
        this.elements.pauseBtn.addEventListener('click', () => this.pause());
        this.elements.resetBtn.addEventListener('click', () => this.reset());
        this.elements.speed.addEventListener('input', (e) => {
            this.updateSpeed(e.target.value);
        });
        this.elements.equationType.addEventListener('change', () => this.updateInfo());
        
        // Canvas click for stamping
        this.canvas.addEventListener('click', (e) => this.handleCanvasClick(e));
        this.canvas.addEventListener('contextmenu', (e) => {
            e.preventDefault();
            this.handleCanvasClick(e, true);
        });
        this.canvas.style.cursor = 'crosshair';

        // Tab switching
        document.querySelectorAll('.tab-btn').forEach(btn => {
            btn.addEventListener('click', (e) => this.switchTab(e.target.dataset.tab));
        });

        // Real-time parameter updates
        this.elements.mobilityM.addEventListener('input', (e) => {
            this.updateParameter('M', parseFloat(e.target.value));
        });
        this.elements.kappaK.addEventListener('input', (e) => {
            this.updateParameter('kappa', parseFloat(e.target.value));
        });
        this.elements.timeStepDt.addEventListener('input', (e) => {
            this.updateParameter('dt', parseFloat(e.target.value));
        });

        // Boundary conditions
        this.elements.boundaryType.addEventListener('change', () => this.updateBoundary());
        this.elements.boundaryValue.addEventListener('input', () => this.updateBoundary());

        // Noise injection
        this.elements.noiseAmount.addEventListener('input', (e) => {
            this.elements.noiseAmountValue.textContent = parseFloat(e.target.value).toFixed(2);
        });
        this.elements.injectNoiseBtn.addEventListener('click', () => this.injectNoise());

        // Reinitialization
        this.elements.reinitBtn.addEventListener('click', () => this.reinitialize());

        // Damping
        this.elements.damping.addEventListener('input', (e) => {
            const dampingVal = parseFloat(e.target.value);
            this.elements.dampingValue.textContent = dampingVal.toFixed(2);
            if (this.worker.solver) {
                this.worker.setDamping(dampingVal);
            }
        });
    }

    switchTab(tabName) {
        // Hide all tabs
        document.querySelectorAll('.tab-content').forEach(tab => {
            tab.classList.add('hidden');
        });

        // Remove active class from all buttons
        document.querySelectorAll('.tab-btn').forEach(btn => {
            btn.classList.remove('active');
        });

        // Show selected tab
        const tabId = `tab-${tabName}`;
        const tabElement = document.getElementById(tabId);
        if (tabElement) {
            tabElement.classList.remove('hidden');
        }

        // Mark button as active
        document.querySelector(`[data-tab="${tabName}"]`).classList.add('active');
    }

    updateParameter(paramName, value) {
        if (this.worker.solver) {
            const M = paramName === 'M' ? value : this.worker.solver.M;
            const kappa = paramName === 'kappa' ? value : this.worker.solver.kappa;
            const dt = paramName === 'dt' ? value : this.worker.solver.dt;

            this.worker.updateParameters(M, kappa, dt);

            // Update display
            if (paramName === 'M') {
                this.elements.mobilityMValue.textContent = M.toFixed(1);
            } else if (paramName === 'kappa') {
                this.elements.kappaKValue.textContent = kappa.toFixed(4);
            } else if (paramName === 'dt') {
                this.elements.timeStepDtValue.textContent = dt.toFixed(4);
            }
        }
    }

    updateBoundary() {
        const type = this.elements.boundaryType.value;
        const value = parseFloat(this.elements.boundaryValue.value);
        this.elements.boundaryValueDisplay.textContent = value.toFixed(1);

        if (this.worker.solver) {
            this.worker.setBoundaryCondition(type, value);
        }
    }

    injectNoise() {
        const amplitude = parseFloat(this.elements.noiseAmount.value);
        if (this.worker.solver) {
            this.worker.injectNoise(amplitude);
            
            // Force update the display
            const gridSize = parseInt(this.elements.gridSize.value);
            const data = this.worker.getSnapshot();
            this.renderField(data.phi, gridSize);
            this.updateMetrics(data, gridSize);
            this.drawCharts();
        }
    }

    reinitialize() {
        const condition = this.elements.initCondition.value;
        if (this.worker.solver) {
            this.worker.reinitialize(condition);
            if (condition !== 'current') {
                this.worker.currentStep = 0; // Reset step counter
            }
            
            // Force update the display
            const gridSize = parseInt(this.elements.gridSize.value);
            const data = this.worker.getSnapshot();
            this.renderField(data.phi, gridSize);
            this.updateMetrics(data, gridSize);
            this.drawCharts();
        }
    }

    updateSpeed(value) {
        const stepsPerFrame = Math.max(1, Math.floor(value));
        this.elements.stepsPerFrame.textContent = stepsPerFrame;
        this.worker.setStepsPerFrame(stepsPerFrame);
    }

    updateInfo() {
        const type = this.elements.equationType.value;
        if (type === 'allen-cahn') {
            this.elements.infoSection.innerHTML = `
                <strong>Allen-Cahn Equation</strong><br>
                ∂φ/∂t = M(∇²φ - f'(φ))<br>
                Simulates non-conserved phase transitions like grain growth.
            `;
            this.elements.conservationTitle.textContent = 'Order Parameter Distribution';
        } else {
            this.elements.infoSection.innerHTML = `
                <strong>Cahn-Hilliard Equation</strong><br>
                ∂φ/∂t = ∇·(M∇μ)<br>
                Simulates spinodal decomposition with mass conservation.
            `;
            this.elements.conservationTitle.textContent = 'Mass Conservation';
        }
    }

    handleCanvasClick(e, isRightClick = false) {
        if (!this.worker.solver) return;

        const rect = this.canvas.getBoundingClientRect();
        const x = (e.clientX - rect.left) / rect.width;
        const y = (e.clientY - rect.top) / rect.height;

        // Stamp a circle - right click is negative, left click is positive
        const value = isRightClick ? -1.0 : 1.0;
        const radius = 0.08; // Circle radius in normalized coords

        this.worker.stampCircle(x, y, radius, value);

        // Provide visual feedback
        const message = isRightClick ? '−1 stamped' : '+1 stamped';
        console.log(`Stamped ${message} at (${x.toFixed(2)}, ${y.toFixed(2)})`);
    }

    start() {
        if (this.isRunning) return;

        this.isRunning = true;
        this.elements.startBtn.disabled = true;
        this.elements.pauseBtn.disabled = false;
        this.elements.equationType.disabled = true;
        this.elements.gridSize.disabled = true;
        this.elements.infiniteMode.disabled = true;

        // Initialize simulation if not already done
        if (this.worker.solver === null) {
            const type = this.elements.equationType.value;
            const gridSize = parseInt(this.elements.gridSize.value);
            const infiniteMode = this.elements.infiniteMode.checked;
            const totalSteps = infiniteMode ? Infinity : parseInt(this.elements.totalSteps.value);
            const stepsPerFrame = Math.max(1, Math.floor(this.elements.speed.value));

            this.worker.initialize(type, gridSize, totalSteps, 0.001, infiniteMode);
            this.worker.setStepsPerFrame(stepsPerFrame);

            this.energyHistory = [];
            this.timeHistory = [];
        }

        this.updateStatus('running', 'Running...');
        this.animate();
    }

    pause() {
        this.isRunning = false;
        this.elements.startBtn.disabled = false;
        this.elements.pauseBtn.disabled = true;
        this.updateStatus('idle', 'Paused');
    }

    reset() {
        this.isRunning = false;
        this.worker.reset();
        this.energyHistory = [];
        this.timeHistory = [];

        this.elements.startBtn.disabled = false;
        this.elements.pauseBtn.disabled = true;
        this.elements.equationType.disabled = false;
        this.elements.gridSize.disabled = false;
        this.elements.infiniteMode.disabled = false;

        this.elements.stepCounter.textContent = '0';
        this.elements.timeCounter.textContent = '0.000';
        this.elements.energyCounter.textContent = '0.000';
        this.elements.progressFill.style.width = '0%';

        this.clearCanvas();
        this.drawCharts();
        this.updateStatus('idle', 'Ready');
        this.updateInfo();
    }

    colorize(value) {
        // Map value from -1 to 1 to RdBu_r colormap
        // -1: darkblue, 0: white, 1: darkred
        const normalized = (value + 1) / 2; // Map to 0-1

        let r, g, b;
        if (normalized < 0.5) {
            // Blue to white
            const t = normalized * 2; // 0 to 1
            r = Math.floor(t * 255);
            g = Math.floor(t * 255);
            b = 255;
        } else {
            // White to red
            const t = (normalized - 0.5) * 2; // 0 to 1
            r = 255;
            g = Math.floor((1 - t) * 255);
            b = Math.floor((1 - t) * 255);
        }

        return `rgb(${r},${g},${b})`;
    }

    renderField(phi, gridSize) {
        const pixelSize = this.width / gridSize;
        const imageData = this.ctx.createImageData(this.width, this.height);
        const data = imageData.data;

        for (let i = 0; i < gridSize; i++) {
            for (let j = 0; j < gridSize; j++) {
                const value = phi[i * gridSize + j];
                const color = this.colorize(value);

                // Parse RGB from color string
                const match = color.match(/\d+/g);
                const [r, g, b] = match.map(Number);

                // Fill pixel region
                for (let pi = 0; pi < pixelSize; pi++) {
                    for (let pj = 0; pj < pixelSize; pj++) {
                        const x = Math.floor(i * pixelSize + pi);
                        const y = Math.floor(j * pixelSize + pj);
                        if (x < this.width && y < this.height) {
                            const idx = (y * this.width + x) * 4;
                            data[idx] = r;
                            data[idx + 1] = g;
                            data[idx + 2] = b;
                            data[idx + 3] = 255;
                        }
                    }
                }
            }
        }

        this.ctx.putImageData(imageData, 0, 0);
    }

    clearCanvas() {
        this.ctx.fillStyle = '#f5f5f5';
        this.ctx.fillRect(0, 0, this.width, this.height);
    }

    drawCharts() {
        this.drawEnergyChart();
        this.drawHistogram();
    }

    drawEnergyChart() {
        const w = this.energyChartCanvas.width;
        const h = this.energyChartCanvas.height;
        const ctx = this.energyChartCtx;

        // Clear
        ctx.fillStyle = '#f9f9f9';
        ctx.fillRect(0, 0, w, h);

        if (this.energyHistory.length < 2) return;

        // Find min/max
        const minEnergy = Math.min(...this.energyHistory);
        const maxEnergy = Math.max(...this.energyHistory);
        const range = maxEnergy - minEnergy || 1;

        const padding = 40;
        const graphW = w - 2 * padding;
        const graphH = h - 2 * padding;

        // Draw axes
        ctx.strokeStyle = '#ddd';
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(padding, padding);
        ctx.lineTo(padding, h - padding);
        ctx.lineTo(w - padding, h - padding);
        ctx.stroke();

        // Draw line
        ctx.strokeStyle = '#667eea';
        ctx.lineWidth = 2;
        ctx.beginPath();

        for (let i = 0; i < this.energyHistory.length; i++) {
            const x = padding + (i / (this.energyHistory.length - 1)) * graphW;
            const normalized = (this.energyHistory[i] - minEnergy) / range;
            const y = h - padding - normalized * graphH;

            if (i === 0) ctx.moveTo(x, y);
            else ctx.lineTo(x, y);
        }
        ctx.stroke();

        // Labels
        ctx.fillStyle = '#666';
        ctx.font = '12px Arial';
        ctx.textAlign = 'center';
        ctx.fillText('Time', w / 2, h - 10);
        ctx.save();
        ctx.translate(10, h / 2);
        ctx.rotate(-Math.PI / 2);
        ctx.fillText('Energy', 0, 0);
        ctx.restore();
    }

    drawHistogram() {
        const w = this.histogramCanvas.width;
        const h = this.histogramCanvas.height;
        const ctx = this.histogramCtx;

        // Clear
        ctx.fillStyle = '#f9f9f9';
        ctx.fillRect(0, 0, w, h);

        if (!this.histogramData || this.histogramData.length === 0) return;

        const maxCount = Math.max(...this.histogramData);
        const bins = this.histogramData.length;
        const padding = 40;
        const graphW = w - 2 * padding;
        const graphH = h - 2 * padding;
        const barWidth = graphW / bins;

        // Draw axes
        ctx.strokeStyle = '#ddd';
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(padding, padding);
        ctx.lineTo(padding, h - padding);
        ctx.lineTo(w - padding, h - padding);
        ctx.stroke();

        // Draw bars
        ctx.fillStyle = '#667eea';
        for (let i = 0; i < bins; i++) {
            const x = padding + i * barWidth;
            const normalized = this.histogramData[i] / maxCount;
            const barHeight = normalized * graphH;
            const y = h - padding - barHeight;

            ctx.fillRect(x, y, barWidth - 1, barHeight);
        }

        // Labels
        ctx.fillStyle = '#666';
        ctx.font = '12px Arial';
        ctx.textAlign = 'center';
        ctx.fillText('φ', w / 2, h - 10);
    }

    computeHistogram(phi, gridSize) {
        const bins = 30;
        this.histogramData = new Array(bins).fill(0);

        for (let i = 0; i < phi.length; i++) {
            const value = phi[i];
            const binIndex = Math.floor((value + 1) / 2 * (bins - 1));
            const clampedBin = Math.max(0, Math.min(bins - 1, binIndex));
            this.histogramData[clampedBin]++;
        }
    }

    updateStatus(status, text) {
        this.elements.statusDot.className = 'status-dot ' + status;
        this.elements.statusText.textContent = text;
    }

    updateMetrics(data, gridSize) {
        this.elements.stepCounter.textContent = data.step;
        this.elements.timeCounter.textContent = data.time.toFixed(3);
        this.elements.energyCounter.textContent = data.energy.toFixed(6);
        this.elements.progressFill.style.width = (data.progress * 100) + '%';
        this.elements.timeDisplay.textContent = `t = ${data.time.toFixed(3)}`;

        // Update chart data
        this.energyHistory.push(data.energy);
        this.timeHistory.push(data.time);
        this.computeHistogram(data.phi, gridSize);
    }

    animate() {
        if (!this.isRunning) return;

        const stepsPerFrame = Math.max(1, Math.floor(this.elements.speed.value));
        const gridSize = parseInt(this.elements.gridSize.value);

        // Run multiple steps per frame
        const data = this.worker.step(stepsPerFrame);

        // Render
        this.renderField(data.phi, gridSize);
        this.updateMetrics(data, gridSize);
        this.drawCharts();

        // Update FPS
        const now = performance.now();
        const elapsed = now - this.lastFrameTime;
        this.fps = Math.round(1000 / elapsed);
        this.elements.fpsCounter.textContent = this.fps;
        this.lastFrameTime = now;

        if (data.complete && !this.worker.infiniteMode) {
            this.pause();
            this.updateStatus('complete', 'Complete!');
            this.elements.phaseDisplay.textContent = 'Simulation complete';
        } else {
            requestAnimationFrame(() => this.animate());
        }
    }
}

// Initialize on page load
window.addEventListener('load', () => {
    const visualizer = new PhaseFieldVisualizer();
    visualizer.updateInfo();
});
