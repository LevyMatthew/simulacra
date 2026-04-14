# Phase Field PDE Simulation - Web Interface

## Quick Start

### Option 1: Run the Web Server
```bash
# Using the included Python server
python server.py
```

Then open your browser to: **http://localhost:8000**

### Option 2: Direct File Access
Simply open `index.html` in your web browser.

---

## Features

### 🎯 Real-Time Simulation
- **Non-blocking computation**: Watch the simulation progress frame-by-frame
- **Reactive updates**: Real-time visualization of field evolution
- **Responsive design**: Works on desktop and tablet

### ⚙️ Simulation Types

1. **Allen-Cahn Equation** (Grain Growth)
   - Models non-conserved phase transitions
   - Watch larger grains consume smaller ones
   - Domain coarsening and growth

2. **Cahn-Hilliard Equation** (Spinodal Decomposition)
   - Models conserved phase transitions
   - Demonstrates spinodal decomposition
   - Shows mass conservation throughout

### 📊 Real-Time Analytics
- **Energy Evolution Chart**: Track free energy decay over time
- **Distribution Histogram**: View the order parameter distribution
- **Live Metrics**: Step count, time, energy, and FPS
- **Progress Bar**: Visual indication of simulation progress

### 🎮 Interactive Controls

- **Equation Type**: Choose between Allen-Cahn and Cahn-Hilliard
- **Grid Size**: 64×64 (fast), 128×128 (balanced), 256×256 (detailed)
- **Total Steps**: Configure simulation length
- **Speed Control**: Adjust steps per frame from 1 to 10
- **Start/Pause/Reset**: Full simulation control

### 🎨 Visualization

- **RdBu_r Colormap**: Red (φ=+1) to Blue (φ=-1) with white center
- **Smooth Interpolation**: High-resolution rendering
- **Multiple Views**: 
  - Main field visualization
  - Energy evolution over time
  - Order parameter distribution analysis

---

## Technical Details

### Algorithms
- **Semi-implicit time integration**: Stable for larger time steps
- **Finite difference Laplacian**: Compact stencil for spatial derivatives
- **Non-blocking animation loop**: Uses `requestAnimationFrame` for smoothness

### Performance
- Optimized Canvas rendering with `putImageData`
- Efficient data structures (Float32Array)
- Adaptive scaling for different grid sizes

### Browser Compatibility
- Chrome/Chromium 60+
- Firefox 55+
- Safari 12+
- Edge 79+

---

## Equations

### Allen-Cahn Equation
```
∂φ/∂t = M(∇²φ - f'(φ))
```
where `f'(φ) = φ³ - φ` (double-well potential derivative)

**Parameters:**
- M = 1.0 (mobility)
- κ = 0.01 (gradient energy coefficient)
- dt = 0.001 (time step)

### Cahn-Hilliard Equation
```
∂φ/∂t = ∇·(M∇μ)
```
where `μ = f'(φ) - κ∇²φ` (chemical potential)

**Parameters:**
- M = 0.5 (mobility)
- κ = 0.01 (gradient energy coefficient)
- dt = 0.001 (time step)

---

## Tips for Best Results

1. **Start with 128×128 grid** for balanced performance
2. **Use Speed 3-5** for smooth visualization on most computers
3. **Allen-Cahn** is faster than Cahn-Hilliard for interactive use
4. **256×256 grid** provides higher detail but may be slower on older systems
5. **Pause and resume** anytime to inspect the current state

---

## File Structure

```
.
├── index.html                  # Main web interface
├── simulation.js               # Phase field PDE solvers
├── visualization.js            # Rendering and UI control
├── server.py                   # Python HTTP server
├── phase_field_simulation.py   # Original Python implementation
└── README.md                   # This file
```

---

## What You'll See

### Initial State
- Random circular grains for Allen-Cahn
- Small random perturbations for Cahn-Hilliard

### During Simulation
- Grains growing and merging (Allen-Cahn)
- Phase separation and coarsening (Cahn-Hilliard)
- Real-time energy decay
- Live metric updates

### Analysis
- Energy eventually plateaus (equilibrium approached)
- Field concentrates near ±1
- Larger structures grow at expense of smaller ones

---

## Troubleshooting

**Simulation runs very slowly:**
- Reduce grid size to 64×64
- Reduce speed value to 1
- Close other browser tabs

**Canvas not rendering:**
- Check browser console (F12) for errors
- Try a different browser
- Clear browser cache

**Server won't start:**
- Check port 8000 isn't in use: `netstat -an | grep 8000`
- Run with different port: Edit `PORT = 8000` in server.py

---

## Future Enhancements

Potential features:
- WebGL rendering for 3D visualization
- Custom parameter editor
- Export to PNG/video
- Comparison of multiple simulations
- Phase diagram visualization
- Performance profiling tools

---

Enjoy exploring phase field dynamics! 🚀
