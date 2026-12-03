# Speaker notes for the PhD defence

These notes follow the current presentation, including its unnumbered section dividers. The spoken script contains approximately 1,950 words: at 115–135 words per minute, allow about 14.5–17 minutes of speech, plus roughly 2 minutes for transitions and figures, for an estimated total of 17–19 minutes. Rehearse with the slides: technical explanations and pauses may extend the timing.

## Title

Good morning, and thank you for being here. I am Gerardo Cicalese, and today I will present my work on domain decomposition and differentiable physics for the viscoelastic wave equation. This research was supervised by Ilario Mazzieri, Gabriele Ciaramella, and Fabio Antonacci.

## Section 1 — Acoustics and applications

### Slide 1 — What is sound?

Sound is a mechanical disturbance that propagates through a medium. Microscopically, particles oscillate around their equilibrium positions, producing regions of compression and rarefaction. At the macroscopic scale, we describe the resulting pressure variations as a wave.

### Slide 2 — An acoustic problem

An acoustic problem involves a source, an environment and a receiver. The source generates the disturbance, the environment and its boundaries affect its propagation, and the receiver measures the resulting signal.

### Slide 3 — What is the sound field?

The sound field describes the acoustic pressure throughout space and time. Knowing the field tells us both how the pressure varies across a room and how it changes as sound propagates and reflects.

### Slide 4 — Direct, inverse, and optimization problems

In a direct problem, we know the source and environment and predict the field. In an inverse problem, we use measurements to infer unknown properties. In an optimization problem, we choose design parameters to achieve a desired acoustic response.

### Slide 5 — Solution of direct problems

An acoustic simulation takes a model of the geometry, boundary properties and source as input, and predicts the resulting sound field. Its usefulness depends on both the fidelity of the model and the cost of computing the solution.

### Slide 6 — Solution of inverse and optimization problems

Inverse and optimization problems often require repeated simulations. We start with an estimate, predict a response, compare it with measurements or a target, and update the unknowns. This makes the cost of the forward solver especially important.

### Slide 7 — Applications and requirements

These problems arise in acoustic design, acoustic virtual reality and sound field reconstruction. They require different outputs, but each benefits from simulations that are both accurate and computationally efficient.

### Slide 8 — Acoustic design

In acoustic design, we may want to improve speech intelligibility or the sound of a concert hall. Absorbers and diffusers can change the response, but choosing their properties and positions requires predicting their effect on the entire room.

### Slide 9 — Acoustic virtual reality

In acoustic virtual reality, the sound should change consistently with the listener and the environment. Interactive applications therefore place strict limits on computation time.

### Slide 10 — Sound field reconstruction

Sound field reconstruction aims to infer a field throughout a region from a limited number of microphone measurements. This is an inverse problem: many possible fields may be consistent with sparse observations, so the physical model provides useful information.

## Section 2 — Simulation approaches

### Slide 11 — Two approaches to acoustic simulation

We can study acoustics using physical scale models or computational models. Both allow us to investigate an environment before building or modifying the full-scale space.

### Slide 12 — Scale models

Scale models reproduce a room at reduced size. They offer a physical experiment, but constructing and changing a model requires time and resources, and appropriate scaling of frequency and material properties is important.

### Slide 13 — Wave-based and ray-based simulation

Wave-based methods solve a discretized wave equation and can represent interference and diffraction, but their cost increases substantially with frequency and domain size. Ray-based methods are often cheaper at high frequencies, where wavelengths are small relative to the geometry, but they approximate wave phenomena.

### Slide 14 — The challenge

The central challenge is to obtain a useful balance between accuracy and computational cost. This thesis focuses on wave-based models and on methods that make their solution, and their use in inverse problems, more practical.

## Section 3 — Choice of the mathematical model

### Slide 15 — Physical behaviour and desiderata

Sound is attenuated as it propagates through air. Atmospheric absorption depends on frequency: a simple low-frequency model should capture the approximately quadratic dependence while remaining suitable for numerical analysis and simulation. The full physical behaviour is more complex than this approximation.

### Slide 16 — Damped wave equation

We use a damped wave equation with two attenuation terms. The coefficient gamma controls the lower-frequency contribution, while the viscoelastic coefficient nu introduces a frequency-dependent contribution. This is a tractable model for the behaviour studied here, not a complete description of atmospheric absorption at all frequencies.

### Slide 17 — Model problem

For the analysis, we begin on a one-dimensional finite interval. We specify the initial pressure and velocity and impose homogeneous Neumann conditions at the boundaries. This setting gives us a clear basis for comparing solvers and studying domain decomposition.

## Section 4 — Numerical methods

### Slide 18 — FDTD overview

The finite-difference time-domain method represents the field on a spatial grid. Spatial and time derivatives are approximated by finite-difference stencils, producing a discrete evolution problem.

### Slide 19 — FDTD implicit scheme

For the damped equation, we use the displayed second-order difference approximations. The resulting scheme is implicit: each time step requires solving a linear system. The spatial and temporal discretizations both contribute to the numerical error.

### Slide 20 — PSTD overview

In the pseudo-spectral time-domain method, we expand the solution in cosine modes using the discrete cosine transform. The spatial operator is diagonal in this basis, so the field evolution separates into independent ordinary differential equations for the modes.

### Slide 21 — PSTD exact time integration

Each modal equation can be propagated analytically. Duhamel's formula also accounts for forcing: in the scheme shown, the force is represented as piecewise constant over a time step. Exact modal propagation removes time-stepping error for the homogeneous semi-discrete problem; spatial discretization error remains.

### Slide 22 — Spatial accuracy

For the chosen second-order finite differences, the spatial error decreases algebraically with the mesh size. For sufficiently smooth solutions, the spectral representation can converge much faster. Its advantage depends on the solution's regularity and the resolution.

### Slide 23 — Temporal accuracy

The FDTD scheme has a second-order temporal discretization error. The PSTD modal update is exact in time for the homogeneous semi-discrete equations, with the stated approximation of the forcing when present. This distinction does not eliminate spatial or modelling error.

### Slide 24 — Numerical results

The experiments compare errors for smooth and less regular solutions. The spectral method benefits strongly from smoothness; for a non-smooth profile its convergence is slower, even though its error is lower in the configurations shown. Damping changes the field and the errors, so the comparison should be read for the tested cases.

## Section 5 — Domain decomposition

### Slide 25 — Overview

Domain decomposition divides a large problem into smaller subproblems and couples their solutions. Depending on the method, this can enable parallel computation or allow different numerical treatments in different parts of the domain.

### Slide 26 — Optimized Schwarz waveform relaxation overview

Our first approach uses overlapping subdomains. Each subdomain solves a space-time problem, taking transmission data from the other subdomain. The solutions are updated iteratively until the interface data, and therefore the subdomain solutions, converge.

### Slide 27 — Transmission conditions

Transmission conditions determine which information passes between subdomains. Ideally, outgoing waves should leave without artificial reflection and incoming information should be transferred accurately. This motivates conditions inspired by transparent boundaries.

### Slide 28 — Robin-like transmission conditions

We use Robin-like operators involving a spatial derivative, a time derivative and a zeroth-order term. The parameters q and r control the transmission. We select them by analysing the convergence factor and optimizing it over the frequencies of interest.

### Slide 29 — Convergence factor

After a Laplace transform in time, each frequency component satisfies a spatial boundary-value problem. Solving the error equations gives a relation between errors at successive iterations and the convergence factor displayed here. The expression depends on the overlap, the physical parameters and the transmission parameters.

### Slide 30 — Parameter optimization

We optimize over a finite frequency interval determined by the simulation duration and the time step. The minimax criterion chooses q and r to reduce the largest convergence factor over that band. This gives a design for the chosen problem and frequency range rather than a universal optimum.

### Slide 31 — Schwarz numerical results

The figure compares convergence for different viscoelastic damping values and transmission parameters. The optimized conditions reduce the error faster in the examples shown. The effect depends on the damping and the selected parameters, so the curves should be interpreted as numerical comparisons for these configurations.

### Slide 32 — ARD overview

Our second approach is adaptive rectangular decomposition. The cosine-based PSTD solver naturally fits rectangular subdomains with homogeneous Neumann boundaries. ARD approximates a geometry by a collection of rectangles and couples them through localized interface corrections. Absorbing regions can be handled with perfectly matched layers.

### Slide 33 — Continuity restoration problem

Consider two adjacent subdomains. Independent local solvers impose homogeneous Neumann conditions at the artificial interface, so evolving each part separately does not reproduce the global propagation. We need a correction that couples the local fields across that interface.

### Slide 34 — Distributional Laplacian decomposition

For a piecewise smooth field, the distributional Laplacian contains the piecewise Laplacian and interface terms associated with jumps. With the local Neumann conditions, the normal-derivative jump term shown here vanishes. The field jump remains and produces a distributional correction; the damped equation also contains a corresponding velocity-jump term.

### Slide 35 — Continuity restoration strategy

The diagram illustrates the idea: the local fields are evolved on their separate rectangles, and a localized correction accounts for the missing coupling at their common interface. The correction contains both the field and velocity contributions when viscoelastic damping is present.

### Slide 36 — Time stepping loop

The update follows a kick-drift-kick sequence. A first half-kick applies the discrete interface correction, the drift evolves the subdomains independently using modal propagation, and a second half-kick applies the correction again. The drift is exact for each homogeneous local semi-discrete problem; the complete coupled update includes the numerical interface correction.

### Slide 37 — Three-dimensional benchmark

We now look at a lossless three-subdomain room, partitioned into three rectangular subdomains. The snapshots show propagation at three times. Wavefronts pass across the virtual interfaces without visible spurious reflections in these images; this is a qualitative observation for the displayed simulation.

### Slide 38 — Cross-solver frequency response

Here we compare receiver responses from coarse ARD-PSTD, fine FDTD and fine time-domain finite elements. Below 200 hertz, the modal peaks agree closely in this room. This comparison checks consistency among the solvers for the chosen setup.

### Slide 39 — Damping in the three-subdomain room

These snapshots use the same room and time while increasing nu from zero through the three displayed values. The reverberant field becomes progressively smoother as damping increases. The images illustrate the effect qualitatively; they do not by themselves establish a quantitative error or decay law.

## Section 6 — Differentiable physics neural networks

### Slide 40 — Architecture

We now turn to sound field reconstruction. A sinusoidal representation network describes the unknown initial field continuously. We sample it on the solver grid and propagate it with a differentiable physics solver. Gamma and nu are also trainable: exponentiating their unconstrained parameters and multiplying by reference values keeps both coefficients positive.

### Slide 41 — Data-fitting objective and differentiable solver

The objective is the mismatch between predicted and observed signals at the sensors and sampling times. Automatic differentiation carries gradients through the forward solver to update the initial-field network and the physical parameters. With the analytical PSTD modal solution, predictions at the observation times can be evaluated without sequentially stepping through every intermediate time. The accuracy still depends on the spatial discretization and the model.

### Slide 42 — Physical experiments

We consider a one-dimensional domain two metres long and three initial pressure profiles. The first is a sum of five standing-wave modes. The other two are a smooth Gaussian and a non-smooth triangular pulse, both centred in the domain. For each experiment, we generate recordings at ten sensors over two seconds, with 41 sampling instants. We add Gaussian noise at a signal-to-noise ratio of 30 decibels. The sound speed and attenuation parameters are common to the three experiments.

### Slide 43 — Compared methods

We compare three inverse methods. Both differentiable physics networks use a SIREN to represent the initial field, with three hidden layers of 32 units and 2,211 trainable parameters including the two attenuation parameters. One uses the PSTD modal propagator with 40 spatial nodes; the other uses second-order FDTD with 41 nodes. The PINN represents the full space-time field with four hidden layers of 128 units, giving 50,051 trainable parameters including the physical parameters. Its equation residual is evaluated at 300 collocation points per epoch. Each method is trained for 350 Adam epochs on CPU.

### Slide 44 — Quantitative comparison

The table reports full-field error and time per training epoch. For standing waves, the tested PINN has the lowest field error, but its network represents the entire space-time field and has substantially more parameters. In that case its measured epoch takes 95.1 milliseconds, compared with 12.5 for PSTD-DPNN. For the Gaussian and triangular profiles, PSTD-DPNN has the lowest error in this comparison. These timings and rankings apply to the tested configurations.

### Slide 45 — Parameter recovery

Field reconstruction and parameter identification are different objectives. In these tests the localized profiles give small errors for both attenuation parameters, while gamma is much harder to identify for standing waves. Modal damping depends on the combination gamma plus nu times the squared wavenumber. Limited or unevenly observed modes can make the contributions difficult to separate. This is a plausible explanation for the standing-wave result, rather than a cause established by the experiment alone.

### Slide 46 — Multimodal standing waves

On the left, the initial-profile reconstructions are compared with the reference and the sensor positions. On the right, the first panel is the reference field and the remaining panels show the absolute errors of the three methods. In this example the PINN has the lowest field error, 2.80 percent; PSTD-DPNN gives 6.21 percent with a shorter measured epoch time.

### Slide 47 — Smooth Gaussian pulse

For the Gaussian profile, the left plot compares the initial reconstructions and the right panels show the reference field and errors. PSTD-DPNN gives a field error of 1.68 percent, and the reported gamma and nu errors are 3.5 and 2.0 percent. The tested PINN gives 5.73 percent field error.

### Slide 48 — Non-smooth triangular pulse

Finally, the triangular profile tests a less regular initial condition. In this experiment PSTD-DPNN gives a 3.09 percent field error; FDTD-DPNN and the PINN give 14.67 and 28.20 percent. The results demonstrate differences for this particular benchmark, rather than a general ranking for every non-smooth problem.

## Ending

This concludes my presentation. Thank you for your attention.
