# PAR² modifications
This repository includes source code for a modified version of PAR² with additional capabilities, created as a CSCI 596: Scientific Computing & Visualization project. The original PAR² Lagrangian Random Walk Particle Tracking (RWPT) solute transport simulator is found [here](https://github.com/GerryR/par2). The yaml files for the simulations below are found in the Examples folder.

# Build

To build the modified executable, run the following commands inside the PAR2_modifications folder.

```
module load gcc/13.3.0
module load cuda/12.6.3
module load cmake/3.29.4
module load yaml-cpp/0.8.0

cmake -S . -B Build  -DCMAKE_BUILD_TYPE=Release
cmake --build Build
```

The executable will be `PAR2_modifications/Build/par2`. Once you have MODFLOW output files, add their file paths to the input YAML file and run the executable like this:

`./Build/par2 Examples/combined.yaml`

# Original

The original PAR² simulates the transport of particles beginning at a single box source defined by two vertices. 

![Original](animations/original.gif)

# Resume

This capability resumes a previous simulation by loading particle positions from a saved snapshot file and continuing particle tracking with the same velocity field.

![Resume](animations/resume.gif)

_Reason for implementation_: This feature can prevent duplicate computation in a variety of scenarios, which is especially important in the context of numerous Monte Carlo simulations. For example, some research questions require simulating only until the first particle arrives at a control plane, while others require simulating until the last particle arrives. This function allows you to simulate the time between first and last arrival without re-running the steps before the first arrival.

_Usage_: Add a `restart` block under `simulation`. `restart.start` is the absolute timestep represented by the saved snapshot, while `simulation.steps` is the absolute final timestep of the continued simulation. The number of additional steps simulated will be `simulation.steps` minus `restart.start`. If `simulation.restart.file` is omitted, it will be constructed using 'output.snapshot.file' and 'restart.start'. Simulation settings must remain compatible with the original run. 

```yaml
simulation:
    steps: 2000                         # Simulation continues until absolute step 2000.
    restart:
        start: 1000                     # The saved snapshot represents step 1000.
        file: output/snap-1000.csv      # Filepath containing the saved positions 
```

# First Arrival Mode

When this mode is activated, an absorbing control plane is placed at a specified x-location. When particles pass the control plane they disappear and their positions are no longer updated for the rest of the simulation.

![First Arrival](animations/first_arrival.gif)

_Reason for implementation_: In highly heterogeneous media, the difference between the time it takes early vs. late arriving particles to reach the control plane is very large. This is because early arriving particles find highly conductive preferential flow paths, while late arrivals get trapped for long periods of time in low-conductivity zones. In scenarios where each particle's arrival time at a control plane is is the main quantity of interest, it is a waste of computation to continue simulating early arrivals past the control plane while late arrivals make their way towards the control plane. First arrival mode alleviates this computational burden which, again, is particularly relevant in the context of Monte Carlo simulations.

_Usage_: Add a `control plane` block under `simulation` and provide the absorbing plane's x-coordinate. The plane spans the entire y and z domain of the model. Also add an `arrivals.file` field to store each particle's arrival time (the first time step at which x >= `simulation.control plane.x`) and crossing position. Arrived particles are removed from later snapshots and movement calculations.

```yaml
simulation:
    control plane:
        first arrival: true
        x: 190.0
output:
    arrivals:
        file: output/arrivals.csv
```

# Multiple Source Locations

Rather than initializing particles within a single box region, the updated PAR² allows a user to specify multiple box regions.

![Multi-Source](animations/multisource.gif)

_Reason for implementation_: In real-life scenarios, contaminants may be released from multiple locations. For example, my current project examines the transport of per- and polyfluoroalkyl substances (PFAS) as a result of treated wastewater injection for aquifer recharge. In this scenario, wastewater is injected at many point sources throughout an area and should be modeled as such. This capability would also enable the investigation of the relationship between two sources, such as when they will merge. 

_Usage_: In the `simulation.particles` block, provide one `N` particle count and one `start` box for each source. Particle IDs are assigned in source-list order.
```yaml
simulation:
    particles:
        N: [1000, 1000, 500]        # Number of particles released at each corresponding source location
        start:                      # Source locations
            - p1: [8, 20, 0]
              p2: [12, 24, 1]
            - p1: [8, 48, 0]
              p2: [12, 52, 1]
            - p1: [8, 76, 0]
              p2: [12, 80, 1]
```

# Continuous Source

Rather than initializing particles at the beginning of the simulation, this capability releases a specified number of particles at every time step within a range of values, representing the continuous release of a pollutant.

![Continuous](animations/continuous.gif)

_Reason for implementation_: Realistically, most pollution sources do not immediately release particles and then cease contamination. Rather, they release a contaminant slowly over time. For example, this is the case for the wastewater injection described above, as well as for many contamination events at government agency sites (e.g. DOD installations, DOE laboratories) in recent U.S. history.

_Usage_: In the `simulation.particles` block, provide matching `rate`, `times`, and `start` lists for each source. (For a single source, each list will have length 1.) Each entry of `rate` represents the number of particles released by a source per time step. Each entry of `times` is itself a list containing one or more inclusive `[start, end]` intervals. 
```yaml
simulation:
    particles:
        rate: [10]                                         # Number of particles released per timestep
        times: [[[0, 999], [3000, 3999], [6000, 6999]]]    # List of time intervals during which particles are released
        start:
            - p1: [10, 25, 0]
              p2: [10, 75, 1]
```
This example above releases 10 particles per time step during steps 0-999, 3000-3999, and 6000-6999, and releases no particles between those intervals.

# MODFLOW-6 Compatibility

_Reason for implementation_: MODFLOW is a program that simulates groundwater flow. When given a hydraulic conductivity field representing an aquifer as well as boundary conditions, it generates a velocity field. PAR² uses this velocity field to simulate particle movements. The original PAR² is compatible with the output file generated by MODFLOW-2005, but a new version called [MODFLOW-6](https://www.usgs.gov/software/modflow-6-usgs-modular-hydrologic-model) was released with new functionalities. This repository contains a Python script which converts the output of an MODFLOW-6 simulations into the format of a MODFLOW-2005 simulation, allowing MODFLOW-6 and PAR² to be used together in a simulation pipeline. 

_Usage_:
`python par2_project/Utilities/mf6_to_par2.py --budget /path/to/mf6output/mf6_model.cbb --grid /path/to/mf6output/mf6_model.dis.grb --output /path/to/par2_input/par2_input.ftl`
Use `--overwrite` if an existing output file should be replaced.

# In Progress: Sorption Behaviors

I added an option to specify retardation factors for groups of particles, which represents the degree to which particles temporarily bind to the aquifer medium. The advection-dispersion equation with added sorption/retardation becomes

$$ R\frac{\partial c}{\partial t}(x,t) = -v\frac{\partial c}{\partial x}(x,t) + D\frac{\partial^2 c}{\partial x^2}(x,t)$$

([Hansen 2018](https://pubmed.ncbi.nlm.nih.gov/28722824/)). To update particle positions at each time step, PAR² uses the equation

$$\mathbf{X}_i(t+\Delta t) = \mathbf{X}_i(t) + \mathbf{A}\left(\mathbf{X}_i(t)\right)\Delta t + \mathbf{B}\left(\mathbf{X}_i(t)\right) \cdot \boldsymbol{\xi}(t)\sqrt{\Delta t}$$

In the modified PAR², retardation is implemented by replacing $\Delta t$ with $\frac{\Delta t}{R}$ in each update, following the approach of [Perez-Illanes & Fernandez-Garcia](https://pubmed.ncbi.nlm.nih.gov/38279644/). However, I am not confident that the way I implemented it is entirely scientifically sound, especially for the application I am pursuing, so future updates may be necessary. Below is a visualization of my preliminary implementation.

_Reason for implementation_:  One of my research projects investigates the groundwater transport of per- and polyfluoroalkyl substances (PFAS), a class of "forever chemicals" which are used in manufacturing and are environmentally persistent. The term 'PFAS' includes a broad range of compounds with greatly diverse transport properties, including sorption behaviors. The ultimate goal is to use PAR² to model a variety compounds within a subclass of PFAS called PFAAs.

_Usage_: Add one `retardation` field to `simulation.particles` with list of groups for every particle source. Group counts must sum exactly to the source's `rate` (for continuous sources) or `N` for non-continuous. Retardation factors must be finite values greater than or equal to one.
```yaml
simulation:
    particles:
        rate: [12]
        times: [[[0, 999]]]
        start:
            - p1: [10, 25, 0]
              p2: [10, 75, 1]
        retardation:
            - - {count: 4, factor: 1}    # This single source releases 12 particles total,
              - {count: 4, factor: 2}    # and each retardation group is assigned 4 particles
              - {count: 4, factor: 3}
```

![Sorption](animations/sorption.gif)

# Combining features

![Sorption](animations/combined.gif)

# Next Steps

- It would be useful to evaluate the impact of each modification on the runtime of PAR².
- The implementation of retardation factors is preliminary, and will be modified in the future to more accurately reflect the behavior of various PFAA compounds.
