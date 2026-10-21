[English](README.md) | **简体中文**

# 0、写在最前面
计算力学上机考试往往由三道大题组成：

1、 自编程题。你需要自己编写程序来求解某一二维固体力学问题。通过COMSOL输入网格文件（.mphtxt格式），然后自己动手修改边界条件（分布载荷、固定约束、位移约束、集中力的施加），然后解得一系列的物理量（应力、应变分量、von mises应力、位移），求域内的某一物理量的最大最小值

2、软件使用。使用COMSOL完成一固体力学问题的仿真（有可能包含多场耦合），需要掌握几何建模、材料定义、边界、域内、点条件的施加、线图的绘制、云图的绘制、点计算

3、软件使用。使用COMSOL完成某一问题的求解，往往需要添加多种物理场，包括但不限于固体力学、热传导、静电场、达西定律（多孔材料的渗流问题），题目往往会提供必要的指导，不会特别难。

往年试卷会随同此开源仓库一同上传至GitHub，供同学们参考。这个项目主要解决大家在计算力学上机考试自编程题可能会遇到的不兼容性的问题，开源了一套能够在win7系统的MATLAB2015b版本上直接能够运行（笔者于2026年无法在互联网上找到免费的2015版本，因此，只有选择去机房测试该代码是否能够运行）的二维有限元求解器，能够解决简单的固体力学问题。

笔者参与考试的这一年开始，老师不允许使用个人的笔记本电脑，强制使用学校机房的台式机（系统配置见上文），因此，同学们的debug会出现一定的条件限制，不能够通过在自己的电脑上进行调试来确保考试的时候代码不出现问题。因此，笔者希望本项目能够为后人的编程提供一些指导减轻一些负担。

# 1、概述
这是一个基于 MATLAB 的二维有限元求解器，适用于弹性力学平面应力/平面应变问题。

程序读取 COMSOL 导出的网格文件（mphtxt 格式），自动组装刚度矩阵，支持多种载荷与位移约束，并可输出应力、位移及可视化结果。已有的程序可以直接运行完成24年的题目，作为示例，无需修改。

# 2、文件结构

```text
project/
├── main.m                          # 主控脚本                      <--重要
├── mesh_io/
│   └── read_comsol_mphtxt.m        # 读取 COMSOL 的 mphtxt 网格
├── boundary/
│   ├── find_boundary_edges.m       # 提取所有自由边界边
│   ├── edges_from_filter.m         # 按区域函数筛选并排序边界边
│   ├── chain_boundary_edges.m      # 将无序边连接成连续链（辅助）
│   └── nodes_from_filter.m         # 按区域函数筛选节点
├── loads/
│   ├── apply_distributed_pressure.m # 施加法向应力（压力/拉力）
│   ├── apply_boundary_traction.m   # 施加任意方向面力              <--重要
│   ├── apply_shear_traction.m      # 施加切向面力
│   ├── apply_point_load.m          # 施加集中力
│   ├── apply_bc_reduced_general.m  # 通用位移约束求解（推荐）      <--重要
│   ├── compute_edge_normals.m      # 计算边界边的外法向
│   └── ...                         # 其它兼容函数
├── assembly/
│   ├── assemble_stiffness.m        # 组装总体刚度矩阵（支持厚度）  <--重要
│   ├── material_matrix.m           # 生成弹性矩阵（平面应力/应变）
│   ├── gauss_quad.m                # 高斯积分点与权重
│   └── shape_func.m                # 形函数（三角形）
├── post/
│   ├── compute_element_stresses.m  # 计算单元应力
│   ├── compute_von_mises.m         # 计算 Mises 应力
│   ├── compute_principal_stresses.m # 计算主应力及方向
│   ├── extract_section_data.m      # 沿线段提取物理量
│   ├── plot_section_data.m         # 绘制截面数据图（自动保存）
│   ├── visualize_loads.m           # 可视化载荷与约束
│   ├── global_extremes.m           # 输出全局极值信息
│   ├── find_element_for_point.m    # 查找包含某点的单元
│   └── compute_boundary_average.m  # 边界物理量长度加权平均
├── utils/
│   ├── find_closest_node.m         # 查找离给定坐标最近的节点
│   └── print_avg.m                 # 格式化输出平均值（辅助）
└── results/                        # 输出目录（自动创建）
```

## 主程序 `main.m` 流程简介

1. **初始化**  
   设置分析类型 `analysis_type`（`'plane_strain'` 或 `'plane_stress'`），自动将子目录加入路径。

2. **读取网格**  
   调用 `read_comsol_mphtxt` 解析 COMSOL 导出的网格文件，获得节点 `nodes`、单元 `elems`、域号 `dom`。

   待求解几何有可能会出现多种材料的情况，因此，导出的网格文件会包含域`dom`的信息。后续设置材料参数时需要留意各个域所对应的材料参数，可以通过逐步调试的方法查看各区域的域号。

   注意，机房的COMSOL版本较低，输出的网格文件的格式不同于COMSOL6.3版本，如果使用高版本输出网格文件，需要自己参照网格文件进行一定的修改。此处直接适配了机房的版本，可以直接使用。

3. **定义材料**  
   按域号定义 `E`（杨氏模量）、`nu`（泊松比）和 `thickness`（厚度，平面应变时填 1.0 即可）。

4. **组装刚度矩阵**  
   `assemble_stiffness` 根据分析类型和厚度生成总体刚度矩阵 `K`。

5. **提取自由边界**  
   `find_boundary_edges` 找出所有只被一个单元使用的边，作为外部边界。

6. **定义边界筛选函数**  
   用 `@(x,y) ...` 形式的匿名函数描述边界范围。例如：
   ```matlab
   left_filter  = @(x,y) abs(x - x_min) < tol;  %左边界
   right_filter = @(x,y) abs(x - x_max) < tol;  %右边界
   bottom_filter = @(x,y) abs(y - y_min) < tol; %下边界
   up_filte = @(x,y) abs(y - y_max) > tol;      %上边界
    ```

    后续会用于边界条件设置中，边界节点的查找功能。

7. **筛选有序边界边**
    调用 `edges_from_filter` 从全部自由边中筛选出满足筛选函数的边，并自动连接成连续有序的边界边链，保证分布载荷施加时方向与顺序一致。

8. **施加载荷**
    分布法向压力：调用 `apply_distributed_pressure`，传入有序边界边、应力函数（拉力为正、压力为负）、参考点与单位外法向量，自动组装到总体载荷向量 F。

    集中力：调用 apply_point_load，自动匹配指定坐标最近的节点，将集中力分量叠加到对应自由度。

    例如：
    ``` matlab
    F = apply_distributed_pressure(F,...               %传入全局力向量（包括各个节点的受力），用于更新
                                    nodes,...          %传入之前读取的所有网格节点
                                    up_edges, ...      %传入上边界（此处需要根据个人需要修改）
                                    stress_func, ...   %传入应力函数（说明分布载荷时怎么分布的）
                                    ref_pt_up, ...     %传入边界上任意一点作为参考点，用于定位边界
                                    ref_normal_out_up, ...%传入参考单位法向量（向域外）
                                    thickness);        %传入厚度（默认1）
    ```

    点载荷同理。

9. **施加位移约束并求解**

    推荐使用通用缩减法 `apply_bc_reduced_general`，通过约束自由度编号与对应位移值求解，兼容性好且数值稳定。示例如下：

    ``` matlab
    fixed_dofs = [];    %固定的自由度的编号（奇数为x方向，偶数为y方向）
    fixed_vals = [];    %固定自由度的值大小

    % 将下边界固定约束
    fixed_nodes = nodes_from_filter(nodes,bottom_filter);   %提取出所有下边界点
    fixed_vals = zeros(length(fixed_nodes), 2);   % ux=0, uy=0 

    if isempty(fixed_nodes)
        error('cannot find bottom');
    end
    for i = 1:length(fixed_nodes)
        nid = fixed_nodes(i);
        fixed_dofs = [fixed_dofs; 2*nid - 1; 2*nid];    %得到这些固定自由度的编号
        fixed_vals = [fixed_vals; 0,0];                 %将这些自由度的值设置为0
    end


    % 将左边界的x方向位移固定为0（ux=0）
    left_nodes = nodes_from_filter(nodes, left_filter);
    if ~isempty(left_nodes)
        fixed_dofs = [fixed_dofs; 2*left_nodes - 1];
        fixed_vals = [fixed_vals; zeros(length(left_nodes), 2)];
    else
        error('left point is not found');
    end


    [fixed_dofs, ia] = unique(fixed_dofs);  % 整合两种边界约束
    fixed_vals = fixed_vals(ia);

    % Use reduced method to solve directly
    U = apply_bc_reduced_general(K, F, fixed_dofs, fixed_vals); %求解
    ```

10、 **后处理与结果输出**

调用 compute_element_stresses 计算各单元应力分量，进一步计算 von Mises 应力与主应力。

输出指定关键点的位移、应力数值。

绘制位移幅值云图、应力分量云图、von Mises 应力云图。

沿指定截线或边界提取物理量，绘制分布曲线并保存数据。


