function D = material_matrix(E, nu, type)
% 返回弹性矩阵
% 输入：E - 杨氏模量，nu - 泊松比，type - 可选，'plane_strain'（默认）
% 输出：D - 3×3 矩阵

    if nargin < 3
        type = 'plane_strain';
    end

    switch lower(type)
        case 'plane_strain'
            fac = E / ((1 + nu) * (1 - 2*nu));
            D = fac * [1-nu,   nu,   0;
                        nu,  1-nu,   0;
                         0,    0,  (1-2*nu)/2];
        case 'plane_stress'
            fac = E / (1 - nu^2);
            D = fac * [1,  nu,  0;
                      nu,  1,  0;
                       0,  0, (1-nu)/2];
        otherwise
            error('不支持的材料类型');
    end
end