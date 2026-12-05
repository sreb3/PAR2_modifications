# PAR² modifications
This repository includes source code for a modified version of PAR² with additional capabilities, created as a CSCI 596: Scientific Computing & Visualization project. The original PAR² Lagrangian Random Walk Particle Tracking (RWPT) solute transport simulator is found [here](https://github.com/GerryR/par2). 

# Original

The original PAR² simulates the transport of particles beginning at a single box source. 

![Original](animations/original.gif)

# Resume

This capability resumes a previous simulation by loading particle positions from a saved snapshot file and continuing particle tracking with the same velocity field.

Reason for implementation: Some research questions require simulating only until the first particle arrives at a control plane, while others require simulation until the last particle arrives. This function allows you to simulate the time between first and last arrival without re-running the steps before the first arrival. This is one example, but the 'resume' feature can prevent duplicate computation in a variety of scenarios, especially in the context of numerous Monte Carlo simulations.

![Resume](animations/resume.gif)

# First Arrival Mode
![First Arrival](animations/first_arrival.gif)

# Multiple Source Locations
![Multi-Source](animations/multisource.gif)

# Continuous Source
![Continuous](animations/continuous.gif)

# MODFLOW-6 Compatibility

# In Progress: Sorption Behaviors

I added an option to specify retardation factors for groups of particles. The advection-dispersion equation with added sorption/retardation becomes

$$ R\frac{\partial c}{\partial t}(x,t) = -v\frac{\partial c}{\partial x}(x,t) + D\frac{\partial^2 c}{\partial x^2}(x,t)$$

([Hansen 2018](https://pubmed.ncbi.nlm.nih.gov/28722824/)). To update particle positions at each time step, PAR² uses the equation

$$\mathbf{X}_i(t+\Delta t) = \mathbf{X}_i(t) + \mathbf{A}\left(\mathbf{X}_i(t)\right)\Delta t + \mathbf{B}\left(\mathbf{X}_i(t)\right) \cdot \boldsymbol{\xi}(t)\sqrt{\Delta t}$$

In the modified PAR², retardation is implemented by replacing $\Delta t$ with $\frac{\Delta t}{R}$ in each update, following the approach of [Perez-Illanes & Fernandez-Garcia](https://pubmed.ncbi.nlm.nih.gov/38279644/). However, I am not confident that the way I implemented it is entirely scientifically sound, especially for the application I am pursuing, so future updates may be necessary. Below is a visualization of my preliminary implementation.

Reason for implementation:  One of my research projects investigates the groundwater transport of per- and polyfluoroalkyl substances (PFAS), a class of "forever chemicals" which are used in manufacturing and are environmentally persistent. The term 'PFAS' includes a broad range of compounds with greatly diverse transport properties, including sorption behaviors. The ultimate goal is to use PAR² to model a variety compounds within a subclass of PFAS called PFAAs. 

![Sorption](animations/sorption.gif)

# Next Steps

- It would be useful to evaluate the impact of each modification on the runtime of PAR².
- The implementation of retardation factors is preliminary, and will be modified in the future to more accurately reflect the behavior of various PFAA compounds.
