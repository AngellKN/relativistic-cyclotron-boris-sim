# Relativistic Cyclotron Beam Dynamics Simulation (`Boris Pusher` + `Weak Focusing`)

3D relativistic Monte Carlo simulation of a proton beam ($`N_0 = 50\,000`$) in a compact university tabletop cyclotron ($`\varnothing\,35\text{ cm}`$, $`1.5\text{ MeV}`$ nominal extraction energy). Implemented in **C++** with **OpenMP** multithreading for high-performance particle tracking and **Python** for data analysis and visualization.

Developed within the **Asociación de Física Nuclear, de Partículas y Aplicaciones (AFINPA)** — Faculty of Sciences, Universidad Nacional de Ingeniería (UNI), Lima, Peru.

---

## Key Physics & Numerical Features

* **Relativistic Kinematics:** Each proton (rest mass $`m_p`$ and charge $`q = +e`$) is described by its position four-vector $`X^\mu = (t, \vec{r})`$ and momentum four-vector $`P^\mu = (E/c, \vec{p})`$ in SI units, satisfying the relativistic energy-momentum invariant:

```math
E^2 = \lvert\vec{p}\rvert^2 c^2 + (m_p c^2)^2
```

  From the relativistic momentum $`\vec{p} = \gamma m_p \vec{v}`$, the Lorentz factor $`\gamma`$ and instantaneous velocity $`\vec{v}`$ are computed without numerical singularities as:

```math
\gamma = \sqrt{1 + \frac{\lvert\vec{p}\rvert^2}{(m_p c)^2}}, \qquad \vec{v} = \frac{\vec{p}c^2}{E}
```

* **Relativistic Lorentz Equation of Motion:** The temporal evolution of the spatial momentum under the electric field $`\vec{E}(\vec{r}, t)`$ and magnetic field $`\vec{B}(\vec{r})`$ is governed by:

```math
\frac{d\vec{p}}{dt} = q \left( \vec{E}(\vec{r}, t) + \vec{v} \times \vec{B}(\vec{r}) \right)
```

* **Electrostatic Shielding & Accelerating RF Field:** The interior of each semicircular electrode ("Dee" of outer radius $`r_{\max}`$ and internal half-height $`h_{\text{des}}`$) acts as a Faraday cage ($`\vec{E} = \vec{0}`$). Acceleration occurs exclusively across the central gap of width $`d_{\text{gap}}`$ ($`x = 0`$) driven by an alternating potential of peak amplitude $`V_0`$ and angular frequency $`\omega_{\text{RF}}`$:

```math
\vec{E}(\vec{r}, t) = \begin{cases} \dfrac{V_0}{d_{\text{gap}}} \cos(\omega_{\text{RF}} t)\,\hat{i} & \text{if } \lvert x \rvert < \dfrac{d_{\text{gap}}}{2} \;\wedge\; r \leq r_{\max} \\ \vec{0} & \text{otherwise} \end{cases}
```

* **Weak Magnetic Focusing:** Replaces the uniform magnetic field with a radially decreasing axial profile governed by the field index $`n = 0.003`$ ($`r = \sqrt{x^2 + y^2} \leq r_{\max}`$) and paraxial horizontal restoring components derived from $`\nabla \times \vec{B} = \vec{0}`$:

```math
B_z(r) = B_0 \left(1 - n \frac{r^2}{r_{\max}^2}\right), \qquad B_{x,y}(x,y,z) = -\frac{2 n B_0 z}{r_{\max}^2} (x, y)
```

* **Average-Field RF Synchronization:** Tunes the accelerating radiofrequency oscillator to the spatial average magnetic field $`\langle B \rangle = B_0(1 - n/2) \approx 1.0095\text{ T}`$ ($`f_{\text{RF}} \approx 15.39\text{ MHz}`$) to balance relativistic and radial phase slip across the chamber.

* **Relativistic Boris Integrator:** Decouples the electric half-impulses from the pure magnetic rotation (orthogonal Cayley transform), preserving phase-space volume and avoiding artificial energy drift over hundreds of orbital turns.

* **Stochastic Beam Injection:** Samples initial spatial positions ($`\sigma_r = 1.5\text{ mm}`$), thermal velocities ($`\sigma_v = 5000\text{ m/s}`$), and RF injection phases $`t_0 \sim \mathcal{U}(0, T_{\text{RF}})`$ using Mersenne Twister (`std::mt19937`).

* **Parallel Execution:** Distributes particle trajectories dynamically across CPU threads using `#pragma omp parallel for schedule(dynamic)`.

---

## Simulation Parameters

| Parameter | Symbol | Value |
| :--- | :---: | :--- |
| Central magnetic field | $`B_0`$ | $`1.011\text{ T}`$ |
| Radial field index | $`n`$ | $`0.003`$ |
| RF frequency | $`f_{\text{RF}}`$ | $`15.39\text{ MHz}`$ ($`\omega_{\text{RF}} = 9.670 \times 10^7\text{ rad/s}`$) |
| Peak Dee voltage | $`V_0`$ | $`10.0\text{ kV}`$ |
| Accelerating gap width | $`d_{\text{gap}}`$ | $`12.0\text{ mm}`$ |
| Extraction radius | $`r_{\max}`$ | $`175.0\text{ mm}`$ ($`17.5\text{ cm}`$) |
| Dee internal half-height | $`h_{\text{des}}`$ | $`15.0\text{ mm}`$ ($`1.5\text{ cm}`$) |
| Time step & max time | $`\Delta t,\, t_{\max}`$ | $`0.1\text{ ns}`$ ($`10^{-10}\text{ s}`$), $`20\,\mu\text{s}`$ |
| Simulated protons | $`N_0`$ | $`50\,000`$ |

---

## Results

Introducing weak magnetic focusing ($`n = 0.003`$) suppresses vertical drift losses against the Dee plates ($`\lvert z \rvert \ge h_{\text{des}}`$), raising beam transmission from **46.56%** (uniform field baseline) to **99.992%** while maintaining axial confinement within $`\lvert z \rvert \lesssim 0.7\text{ cm}`$:

* **Extraction Efficiency:** $`99.992\%`$ ($`\approx 49\,996 / 50\,000`$ protons reaching $`r \ge r_{\max}`$)
* **Mean Extracted Kinetic Energy:** $`1.407\text{ MeV}`$ (nominal cutoff $`K_{\text{ext}} \approx 1.50\text{ MeV}`$)
* **Extracted Beam Height:** $`\approx 1.4\text{ cm}`$

![Cyclotron Simulation Results](img/resultados_ciclotron_nouniforme.png)

---

## Repository Structure

```text
├── src/
│   └── ciclotron_simulation.cpp            # Relativistic Boris pusher & OpenMP Monte Carlo simulation
├── scripts/
│   └── graficar.py                         # Data processing and plotting script (NumPy, Pandas, Matplotlib)
├── csv/
│   ├── trayectoria.csv                     # 3D trajectory (t, x, y, z) of the witness proton (id = 0)
│   └── haz_salida.csv                      # Final extraction status, radius, axial position, and energy (MeV)
├── img/
│   └── resultados_ciclotron_nouniforme.png # Spiral trajectory, energy spectrum, and final (r, z) distribution
└── README.md
```

---

## Build & Run

### 1. Compile and run the C++ simulation
Requires a C++17 (or newer) compiler with OpenMP support (`g++` or `clang++`):

```bash
g++ -O3 -fopenmp -march=native src/ciclotron_simulation.cpp -o cyclotron_sim
./cyclotron_sim
```
*(Note: The executable outputs `trayectoria.csv` and `haz_salida.csv` in the working directory. Move them into `csv/` before running the visualization script if needed).*

### 2. Generate plots with Python
Requires `numpy`, `pandas`, and `matplotlib`:

```bash
python scripts/graficar.py
```

---

## References

1. J. P. Boris, *"Relativistic plasma simulation—optimization of a hybrid code,"* Proc. Fourth Conf. Numerical Simulation of Plasmas, Naval Research Laboratory, pp. 3–67 (1970).
2. H. Qin et al., *"Why is Boris algorithm so good?,"* Physics of Plasmas **20**, 084503 (2013).
3. D. W. Kerst and R. Serber, *"Electronic orbits in the induction accelerator,"* Physical Review **60**, 53–58 (1941).
4. W. Kleeven and S. Zaremba, *"Cyclotrons: Magnetic design and beam dynamics,"* CERN Yellow Reports: School Proceedings **1/2017**, 177 (2017).
