function [N, dN_dxi] = shape_func(xi, eta)
% 4 节点双线性四边形单元形函数（此处仅备不时之需，三角形刚度用3节点形函数）
% 我们实际组装三角形单元，因此需要单独的三角形形函数。

% 但为了不混淆，这里给出三角形的形函数（将在 assemble_stiffness 中直接使用）
% 该文件留空或迁移。建议单独建立 shape_func_tri.m。
end