function D = material_matrix(E, nu, analysis_type)
% Return the elastic matrix for plane strain or plane stress
% Input: E - Young's modulus, nu - Poisson's ratio, analysis_type - 'plane_strain' (default) or 'plane_stress'
% Output: D - 3x3 matrix

    if nargin < 3
        analysis_type = 'plane_strain';
    end

    switch lower(analysis_type)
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
            error('Unsupported analysis type.');
    end
end