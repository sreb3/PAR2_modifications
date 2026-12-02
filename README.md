# PAR² modifications
This repository includes the source code for a modified version of PAR², a Lagrangian Random Walk Particle Tracking (RWPT) solute transport simulator found [here](https://github.com/GerryR/par2).

| Modification | Reason |
| :--- | :--- |
| **Resume**: Resumes a previous simulation by loading particle positions from a saved snapshot file and continuing particle tracking with the same velocity field. | Some research questions require simulating only until the first particle arrives at a control plane, while others require simulation until the last particle arrives. This function allows you to simulate the time between first and last arrival without re-running the steps before the first arrival. This is one example, but the 'resume' feature can prevent duplicate computation in a variety of scenarios, especially in the context of numerous Monte Carlo simulations.
| **Multiple Source Locations** | Explanation |
| **First Arrival** | Explanation |
| **Continuous Source** | Explanation |
| **Sorption Behaviors** | Explanation |
| **MODFLOW-6 Compatibility** | Explanation |

![RWPT Animation](animations/resume.gif)
