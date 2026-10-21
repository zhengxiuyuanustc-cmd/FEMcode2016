# FEMcode2016

**English** | [简体中文](README.zh-CN.md)

A MATLAB-based two-dimensional finite element solver for plane stress and plane strain problems in linear elasticity. It imports meshes exported from COMSOL, assembles the global stiffness matrix, applies loads and displacement constraints, and produces displacement, stress, and visualization results.

## 0. Background

The computational mechanics practical examination typically consists of three tasks:

1. **Programming:** Write a program to solve a two-dimensional solid mechanics problem. Import a COMSOL mesh in `.mphtxt` format, configure boundary conditions such as distributed loads, fixed supports, prescribed displacements, and concentrated forces, and calculate quantities such as stress and strain components, von Mises stress, and displacement. Determine the maximum and minimum values of selected quantities within the domain.
2. **COMSOL simulation:** Simulate a solid mechanics problem, potentially involving coupled physics. This requires geometry modeling, material definitions, boundary/domain/point conditions, line plots, contour plots, and point evaluations.
3. **COMSOL multiphysics:** Solve a problem involving several physics interfaces, such as solid mechanics, heat transfer, electrostatics, or Darcy's law for flow through porous materials. The examination usually provides the necessary guidance, and this task is generally manageable.

Past examination papers are included in this repository for reference. This project mainly addresses compatibility issues that students may encounter in the programming task. The solver is intended to run on the laboratory's Windows 7 computers with MATLAB R2015b and solve simple solid mechanics problems. In 2026, the author could not find a freely available MATLAB 2015 installation online and therefore used the laboratory computers to check compatibility.

Starting in the year the author took the examination, students were required to use the laboratory desktops instead of personal laptops. This limits debugging opportunities: a successful run on a personal computer does not guarantee that the code will work in the examination environment. The project aims to offer guidance and reduce this burden for future students.

## 1. Overview

The solver supports:

- Plane stress and plane strain analysis.
- COMSOL `.mphtxt` mesh import and material assignment by domain.
- Global stiffness matrix assembly with thickness support.
- Distributed normal and tangential tractions, concentrated forces, and prescribed displacement constraints.
- Element stresses, von Mises stress, principal stresses, and displacement results.
- Load/constraint visualization, field plots, section data, boundary averages, and global extrema.

The included configuration serves as an example for the 2024 examination problem and can be run without changing the model setup.

### Running the example

1. Open MATLAB and set the current folder to the repository's `src` directory.
2. Run `main.m`:

   ```matlab
   main
   ```

The script adds its subdirectories to the MATLAB path, reads `mesh_mphtxt/mesh.mphtxt`, and writes results to `results/` under the current folder. Running from `src` ensures that these relative paths resolve correctly.

To solve a different problem, update the mesh path, analysis type, materials, boundary filters, loads, constraints, and evaluation locations in `src/main.m`.

## 2. Repository structure

```text
FEMcode2016/
├── README.md                         # English documentation (default)
├── README.zh-CN.md                   # Chinese documentation
├── 往年题/                           # Past examination papers
├── 上机考试要求汇总.pdf               # Practical examination requirements (Chinese)
├── comsol介绍与操作简介.pptx          # COMSOL introduction and operations (Chinese)
└── src/
    ├── main.m                        # Main script; primary configuration entry point
    ├── plot_from_file.m              # Plot previously saved data
    ├── mesh_mphtxt/                   # Example mesh files
    ├── mesh_io/
    │   └── read_comsol_mphtxt.m       # Read COMSOL .mphtxt meshes
    ├── boundary/
    │   ├── find_boundary_edges.m      # Extract free boundary edges
    │   ├── edges_from_filter.m        # Select and order boundary edges
    │   ├── chain_boundary_edges.m     # Connect unordered edges into chains
    │   └── nodes_from_filter.m        # Select nodes using a coordinate filter
    ├── loads/
    │   ├── apply_distributed_pressure.m # Apply normal traction (tension/compression)
    │   ├── apply_boundary_traction.m  # Apply traction in an arbitrary direction
    │   ├── apply_shear_traction.m     # Apply tangential traction
    │   ├── apply_point_load.m         # Apply concentrated forces
    │   ├── apply_bc_reduced_general.m # Solve with prescribed displacements (recommended)
    │   ├── compute_edge_normals.m     # Compute outward boundary normals
    │   └── ...                       # Other boundary-condition helpers
    ├── assembly/
    │   ├── assemble_stiffness.m       # Assemble global stiffness, including thickness
    │   ├── material_matrix.m          # Plane stress / plane strain elasticity matrix
    │   ├── gauss_quad.m               # Gaussian quadrature points and weights
    │   └── shape_func.m               # Triangular element shape functions
    ├── post/
    │   ├── compute_element_stresses.m # Compute element stresses
    │   ├── compute_von_mises.m        # Compute von Mises stress
    │   ├── compute_principal_stresses.m # Compute principal stresses
    │   ├── extract_section_data.m     # Extract quantities along a line segment
    │   ├── plot_section_data.m        # Plot and save section data
    │   ├── visualize_loads.m          # Visualize loads and constraints
    │   ├── global_extremes.m          # Report global extrema
    │   ├── find_element_for_point.m   # Find the element containing a point
    │   ├── compute_boundary_average.m # Compute length-weighted boundary averages
    │   └── extract_results.m          # Extract and export results
    ├── utils/
    │   ├── find_closest_node.m        # Find the nearest node to a given point
    │   └── print_avg.m                # Format average-value output
    ├── result/                       # Additional saved example plots and data
    └── results/                      # Output directory (created if needed)
```

## 3. Workflow in `main.m`

### 1. Initialize

Set `analysis_type` to `'plane_strain'` or `'plane_stress'`. The script automatically adds its subdirectories to the MATLAB path.

### 2. Read the mesh

`read_comsol_mphtxt` parses the COMSOL mesh and returns node coordinates (`nodes`), element connectivity (`elems`), and domain IDs (`dom`).

A model may contain multiple materials, so the exported mesh includes domain information. Match each domain ID to the appropriate material properties; inspecting `dom` while stepping through the script can help identify the regions.

**COMSOL compatibility:** The mesh reader targets the older COMSOL version installed in the laboratory. Its mesh export format differs from COMSOL 6.3. If you export a mesh from a newer version, inspect the file and adapt the reader as needed.

### 3. Define materials

Define Young's modulus `E` and Poisson's ratio `nu` for each domain. Set `thickness` to the actual thickness for plane stress; use `1.0` for plane strain.

### 4. Assemble the stiffness matrix

`assemble_stiffness` builds the global stiffness matrix `K` using the analysis type, domain materials, and thickness.

### 5. Extract free boundary edges

`find_boundary_edges` identifies edges shared by only one element and treats them as boundary edges.

### 6. Define boundary filters

Use anonymous functions of the form `@(x,y) ...` to describe coordinate-based boundary selections. For example, after defining the model extents and tolerance:

```matlab
left_filter   = @(x,y) abs(x - x_min) < tol;  % Left boundary
right_filter  = @(x,y) abs(x - x_max) < tol;  % Right boundary
bottom_filter = @(x,y) abs(y - y_min) < tol;  % Bottom boundary
up_filter     = @(x,y) abs(y - y_max) < tol;  % Top boundary
```

These filters are also used to find nodes when applying boundary conditions.

### 7. Select ordered boundary edges

`edges_from_filter` selects the free boundary edges that satisfy a filter and connects them into ordered chains. This provides consistent edge ordering when applying distributed loads.

### 8. Apply loads

For distributed normal traction, call `apply_distributed_pressure` with the ordered boundary edges, a stress function, a reference point on the boundary, an outward unit normal, and the thickness. The sign convention is **positive for tension and negative for compression**. The function assembles the equivalent nodal forces into the global load vector `F`.

```matlab
F = apply_distributed_pressure(F, ...  % Global load vector to update
    nodes, ...                        % Mesh node coordinates
    up_edges, ...                     % Selected top boundary edges
    stress_func, ...                  % Normal stress distribution @(x,y)
    ref_pt_up, ...                    % Reference point on the boundary
    ref_normal_out_up, ...            % Outward unit normal
    thickness);                       % Thickness (use 1.0 for unit thickness)
```

For a concentrated force, use `apply_point_load`. It finds the node closest to the specified coordinates and adds the force components to the corresponding degrees of freedom.

Use `apply_boundary_traction` for a traction with an arbitrary direction, or `apply_shear_traction` for a tangential traction.

### 9. Apply displacement constraints and solve

The recommended solver is `apply_bc_reduced_general`, which uses a reduced system with prescribed degrees of freedom (DOFs) and their displacement values. It is intended to provide good compatibility and numerical stability.

Odd DOF indices correspond to x displacement; even indices correspond to y displacement. Provide one prescribed value for each constrained DOF. The following example fixes both displacement components on the bottom boundary and the x displacement on the left boundary:

```matlab
fixed_nodes = nodes_from_filter(nodes, bottom_filter);
if isempty(fixed_nodes)
    error('Cannot find bottom boundary nodes.');
end

% Fix ux = 0 and uy = 0 on the bottom boundary.
fixed_dofs = reshape([2*fixed_nodes(:)-1, 2*fixed_nodes(:)].', [], 1);
fixed_vals = zeros(size(fixed_dofs));

% Fix ux = 0 on the left boundary.
left_nodes = nodes_from_filter(nodes, left_filter);
if isempty(left_nodes)
    error('Cannot find left boundary nodes.');
end
fixed_dofs = [fixed_dofs; 2*left_nodes(:)-1];
fixed_vals = [fixed_vals; zeros(numel(left_nodes), 1)];

% Merge the overlapping zero-displacement constraints.
[fixed_dofs, ia] = unique(fixed_dofs);
fixed_vals = fixed_vals(ia);

U = apply_bc_reduced_general(K, F, fixed_dofs, fixed_vals);
```

### 10. Post-process and export results

- Call `compute_element_stresses` to calculate element stress components, then compute von Mises and principal stresses.
- Report displacement and stress values at specified points.
- Plot displacement magnitude, stress components, and von Mises stress fields.
- Extract quantities along selected sections or boundaries, plot their distributions, and save the data.
- Report global extrema and length-weighted boundary averages.
