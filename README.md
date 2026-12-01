# Tyre Waste Pyrolysis Rotary Kiln Models

MATLAB implementation of computational models for waste tyre pyrolysis in rotary kilns.

**Author:** Mohamad Abadi  
**Institution:** University College London, Department of Chemical Engineering  
**Thesis:** MSc Research Project, September 2025

## Overview

This repository contains MATLAB code for modeling tyre waste pyrolysis in rotary kilns, comparing:
- **Benchmark Model**: Conventional indirect wall heating
- **Susceptor Model**: Novel induction-heated stainless steel spheres as internal heat carriers

### The two heating approaches

```mermaid
flowchart TB
    subgraph B["Benchmark model: indirect wall heating"]
        direction LR
        B1["External wall held at 650 C"] --> B2["Heat conducts through the wall"] --> B3["Tyre material heated in the kiln"]
    end
    subgraph S["Susceptor model: induction-heated carriers"]
        direction LR
        S1["Induction heats<br/>steel spheres"] --> S2["Spheres enter at 1250 C"] --> S3["Direct contact heat transfer<br/>to the tyre material"]
    end
```

## Quick Start

### Requirements
- MATLAB R2024b or later
- No additional toolboxes required

### Running the Models

1. **Benchmark Model** (conventional wall heating):
```matlab
cd src
Benchmark
```

2. **Susceptor Model** (induction heating):
```matlab
cd src
SusceptorModel
```

3. **Parametric Analysis**:
```matlab
cd src
parametric_analysis
```

## Repository Contents

```
├── src/
│   ├── Benchmark.m
│   ├── SusceptorModel.m
│   ├── runSusceptorModel.m
│   └── parametric_analysis.m
├── examples/
│   └── run_example.m
├── LICENSE
└── README.md
```

## Key Results

| Metric | Benchmark | Susceptor |
|--------|-----------|-----------|
| Outlet Temperature | 649.8°C | 686.9°C |
| Final Conversion | 100% | 88.5% |
| Specific Energy | 1400 kJ/kg | 1270 kJ/kg |

![Benchmark and susceptor results compared](images/model_comparison.png)

The susceptor model reaches a higher outlet temperature with lower specific energy, at the cost of a lower final conversion in the simulated case.

## Models Description

### Benchmark Model
- External wall at 650°C (923 K)
- Kiln: 1.5 m × 0.4 m diameter
- Rotation: 1.2 rpm, 0.5° inclination
- Reproduces Proch et al. (2021) validation case

### Susceptor Model
- Induction-heated steel spheres (8 mm default)
- Inlet temperature: 1250°C
- Mass ratio: 5:1 steel-to-tyre
- Direct contact heat transfer

## Citation

```bibtex
@mastersthesis{Abadi2025,
  author = {Mohamad Abadi},
  title = {Modelling Studies of Tyre Waste Pyrolysis Using Induction Heating},
  school = {University College London},
  year = {2025},
  type = {MSc Thesis},
  department = {Department of Chemical Engineering}
}
```

## Reference

Proch, F., Bauerbach, K., & Grammenoudis, P. (2021). Development of an up-scalable rotary kiln design for the pyrolysis of waste tyres. *Chemical Engineering Science*, 238, 116573.

## License

MIT License - see LICENSE file for details.

## Contact

For questions about this code, please open an issue on GitHub.

---

*MSc Research Project, CENG0057, UCL 2025*
