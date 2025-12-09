# MINN: Model-Integrated Neural Networks for Battery Modeling

[![DOI](https://img.shields.io/badge/DOI-10.1109%2FTPAMI.2024.3456475-blue)](https://doi.org/10.1109/TPAMI.2024.3456475)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A physics-based deep learning framework for learning the dynamics of differential-algebraic equations (DAEs), with application to lithium-ion battery modeling.

## Overview

MINN (Model-Integrated Neural Networks) is a novel machine learning architecture that integrates physics-based equations directly into the neural network structure. Unlike purely data-driven approaches, MINN:

- Learns system **dynamics** rather than solution trajectories
- Achieves **182× speedup** compared to traditional DAE solvers
- Requires only **measurable outputs** for training (voltage, SOC, plating potential)
- **Generalizes** to unseen operating conditions and initial states
- Preserves **physical interpretability** of internal battery states

## Key Features

| Feature | MINN | Traditional P2D | Pure Data-Driven |
|---------|------|-----------------|------------------|
| Computational speed | 182× faster | 1× (baseline) | Fast |
| Internal state prediction | ✓ | ✓ | ✗ |
| Generalization | ✓ | ✓ | Limited |
| Training data required | Measurements only | N/A | Internal states |
| Physical interpretability | ✓ | ✓ | ✗ |

## Installation

### Requirements

- Julia 1.6+
- Required packages:

```julia
using Pkg
Pkg.add(["Flux", "DifferentialEquations", "DiffEqSensitivity", 
         "BSON", "MAT", "Plots", "DataInterpolations", 
         "Symbolics", "LinearAlgebra", "ToeplitzMatrices", "LaTeXStrings"])
```

### Setup

1. Clone this repository:
```bash
git clone https://github.com/Drbattery/MINN.git
cd MINN
```

2. The repository contains pre-trained weights (`MINN.bson`) ready for use.

## Usage

### Running MINN

```julia
# Load and run the MINN model
include("MINN.jl")

# The script will:
# 1. Load the pre-trained neural network weights
# 2. Run simulation on UDDS driving cycle (800 seconds)
# 3. Plot terminal voltage and plating potential
```

### Running DD-ROM (Baseline)

```julia
# For comparison with data-driven reduced-order model
include("DDROM.jl")
```

### Customizing Initial Conditions

```julia
# Set initial state of charge (0.0 to 1.0)
SOC = 0.9
y0 = y0_init0_pet(SOC)
```

### Using Custom Current Profiles

```julia
# Load your own current profile
file = matopen("your_current_profile.mat")
control = read(file, "current_data")
close(file)

# Create interpolation
P_interp = CubicSpline(control, time_points)
Cur(t) = P_interp(t)
```

## Repository Structure

```
MINN/
├── MINN.jl              # Main MINN model script
├── DDROM.jl             # Data-driven ROM for comparison
├── MINN.bson            # Pre-trained MINN weights
├── DDROM.bson           # Pre-trained DD-ROM weights
├── para_M50.jl          # Battery parameters (LG M50 cell)
├── init_M50.jl          # Initialization functions
├── uti_cheb.jl          # Chebyshev spectral methods
├── build_myf_MINN.jl    # MINN dynamics builder
├── build_V_MINN.jl      # Voltage output function
├── build_plp_MINN.jl    # Plating potential function
├── build_cc_MINN.jl     # Current collector function
├── build_*_DDROM.jl     # Corresponding DD-ROM builders
├── UDDS.mat             # Test driving cycle data
└── README.md
```

## Model Outputs

MINN predicts the following battery states:

- **Terminal voltage** — Primary measurable output
- **State of Charge (SOC)** — Based on average solid concentration
- **Plating potential** — Critical for detecting lithium plating risk
- **Electrolyte concentration** — Spatially distributed internal state
- **Solid-phase surface concentration** — At particle surfaces

## Performance

Benchmarked against Newman's P2D model (144th order DAE system):

| Metric | MINN | DD-ROM | P2D (Reference) |
|--------|------|--------|-----------------|
| Model order | 82 | 130 | 144 |
| Solver | ODE (Rodas4) | ODE (Rodas4) | DAE (SUNDIALS) |
| Solution speedup | 182× | 91× | 1× |
| Voltage RMSE | 11.6 mV | 9.87 mV | — |
| SOC error | 0.059% | 0.635% | — |

## Citation

If you use this code in your research, please cite:

```bibtex
@article{huang2024minn,
  author={Huang, Yicun and Zou, Changfu and Li, Yang and Wik, Torsten},
  journal={IEEE Transactions on Pattern Analysis and Machine Intelligence}, 
  title={{MINN}: Learning the Dynamics of Differential-Algebraic Equations and Application to Battery Modeling}, 
  year={2024},
  volume={46},
  number={12},
  pages={11331-11344},
  doi={10.1109/TPAMI.2024.3456475}
}
```

## Acknowledgments

This work was supported by:
- Marie Skłodowska-Curie Actions Postdoctoral Fellowships under the Horizon Europe programme (Grant 101068764)
- TEAMING Project (Horizon Europe)

## Authors

- **Yicun Huang** — Chalmers University of Technology
- **Changfu Zou** — Chalmers University of Technology (Corresponding author)
- **Yang Li** — Chalmers University of Technology
- **Torsten Wik** — Chalmers University of Technology

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

For questions or issues, please contact:
- changfu.zou@chalmers.se
