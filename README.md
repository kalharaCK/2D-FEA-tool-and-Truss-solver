# Professional 2D Finite Element Analysis (FEA) Solver for MATLAB

![MATLAB](https://img.shields.io/badge/MATLAB-R2020b%2B-blue.svg)
![Type](https://img.shields.io/badge/Structural-Finite%20Element%20Analysis-orange.svg)
![Version](https://img.shields.io/badge/Version-2.0-green.svg)

A comprehensive, unified Finite Element Analysis (FEA) application built in MATLAB for the simulation and visualization of 2D structures. This tool supports Truss, Frame, and Plane Stress Mesh elements within a single interactive GUI.

## 🎬 Demo

<p align="center">
  <img src="./Screen%20Recording%202026-07-01%20004347.gif" alt="2D FEA Tool and Truss Solver Demo" width="800">
</p>

---

## 🚀 Key Features

*   **Unified Analysis Engine**:
    *   **Truss Analysis**: Model pin-jointed structures with axial load members.
    *   **Frame Analysis**: Model rigid-jointed structures (beams/cantilevers) including bending moments and rotations.
    *   **Mesh Analysis**: 2D Plane Stress analysis using Constant Strain Triangle (CST) elements for continuum mechanics.
*   **Interactive GUI**: Built using MATLAB App Designer for a seamless user experience.
*   **Real-Time Visualization**:
    *   Deformed vs. Undeformed shape overlay.
    *   Bending moment and Axial force diagrams (via internal recovery).
    *   Interactive heatmaps for stress distribution (Blue-Gray-Red for axial, Yellow-Red for mesh).
    *   Reaction force vectors and center of gravity (CoG/CoM) markers.
*   **Stability Detection**: Automatic singularity checks to identify unstable mechanisms or insufficient supports.
*   **Self-Weight Calculation**: Integrated mass and gravity load distribution for every element type.

---

## 🛠 Installation & Usage

### Prerequisites
*   MATLAB R2020b or later.
*   Optimization Toolbox (recommended for sparse matrix operations).

### Running the App
1.  Clone the repository or download the source files.
2.  Open MATLAB and navigate to the project folder.
3.  Run the application by typing in the Command Window:
    ```matlab
    TrussSolver2D_App
    ```
4.  Alternatively, right-click `TrussSolver2D_App.m` and select **Run**.

---

## 📖 How to Use

1.  **Loading Examples**: Use the `LOAD MESH EXAMPLE` or `LOAD TRUSS EXAMPLE` buttons to instantly load pre-configured structural models.
2.  **Defining Geometry**:
    *   **Nodes**: Add nodal coordinates (scaled in mm).
    *   **Elements**: Connect nodes and provide material properties (Young's Modulus, Area, Inertia).
3.  **Applying Loads**: Define point forces ($F_x$, $F_y$) or moments ($M_z$) at specific nodes.
4.  **Boundary Conditions**: Toggle constraints for each node (Fix X, Fix Y, Fix Rot).
5.  **Configuration**: Adjust gravity ($g$) or toggle "Rigid Joints" to switch between Truss and Frame behavior.
6.  **Results**: Click `RUN SOLVER` to see nodal results, element stresses, and visualization.

---

## 🔬 Mathematical Implementation

The solver follows a displacement-based Finite Element formulation:
$$ [K] \{u\} = \{F\} $$

*   **Global Assembly**: Sparse matrix assembly handling arbitrary node indexing.
*   **Stress Recovery**: Von Mises equivalent stress calculation for 2D meshes.
*   **Transformation**: Global/Local coordinate transformations using trigonometric projection.
*   **Stability**: Threshold-based condition number analysis ($\kappa > 10^{15}$) for singularity detection.

---

## 📂 Documentation

Full technical documentation is available in the `docs` folder:
*   [FEA_Documentation.tex](./FEA_Documentation.tex): A professional LaTeX document containing full mathematical derivations, algorithm pseudo-code, and validation benchmarks.

---

## 🤝 Contribution

Contributions are welcome! If you find a bug or have a feature request, please open an issue or submit a pull request.

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.

---
*Developed for Structural Engineering Simulations.*
