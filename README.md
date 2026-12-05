# PAR² modifications
The original PAR² Lagrangian Random Walk Particle Tracking (RWPT) solute transport simulator is found [here](https://github.com/GerryR/par2). This repository includes source code for a modified version of PAR² with additional capabilities.

| Modification | Reason |
| :--- | :--- |
| **Resume**: Resumes a previous simulation by loading particle positions from a saved snapshot file and continuing particle tracking with the same velocity field. | Some research questions require simulating only until the first particle arrives at a control plane, while others require simulation until the last particle arrives. This function allows you to simulate the time between first and last arrival without re-running the steps before the first arrival. This is one example, but the 'resume' feature can prevent duplicate computation in a variety of scenarios, especially in the context of numerous Monte Carlo simulations.
| **First Arrival** | Explanation |
| **Multiple Source Locations** | Explanation |
| **Continuous Source** | Explanation |
| **Sorption Behaviors** | Explanation |
| **MODFLOW-6 Compatibility** | Explanation |

# Original
![Original](animations/original.gif)

# Resume
![Resume](animations/resume.gif)

# First Arrival
![First Arrival](animations/first_arrival.gif)

# Multiple Source Locations
![Multi-Source](animations/multisource.gif)

# Continuous Source
![Continuous](animations/continuous.gif)

# Sorption Behaviors
![Sorption](animations/sorption.gif)

# Combined modifications
![Combined](animations/combined.gif)

